#!/usr/bin/env python3
"""Add the queries of a finished run to a sub-clade registry, or to a temporary copy.

Run this *after* you have looked at the lineage results of a run and decided that
its queries should become references. It does not rebuild anything: step 2 of the
pipeline already built a tree of the sub-clade's references plus the queries, so
this only copies those artefacts into a registry folder and extends meta_data.tsv.

Two modes:

  --mode temp       create <registry-dir>/<CLADE>-tmp/ (the default suffix), leaving
                    the canonical <CLADE>/ untouched. Use this for IDs that are not
                    GenBank accessions, or when you want to try a designation first.

  --mode existing   update <registry-dir>/<CLADE>/ in place. Every file it replaces
                    is backed up next to it first, with a timestamp.

Nothing is written unless you pass --apply; by default it prints what it would do.

A registry folder holds exactly three things, named after the folder:
  <DIR>/<DIR>.fasta     aligned references
  <DIR>/<DIR>.contree   their tree
  <DIR>/meta_data.tsv   ID, Lineage, Parent

Example
  python -m maddog.scripts.UpdateRegistry --run-dir tmp/PHL_2026_new_set_run3 \\
      --clade SEA4 --mode temp --apply
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))

from maddog.scripts.Phylogeny import find_clade_directory, safe_name  # noqa: E402

REGISTRY_COLUMNS = ["ID", "Lineage", "Parent"]
UNASSIGNED = {"", "unassigned", "null", "na", "none", "nan"}


def read_tsv(path):
    csv.field_size_limit(sys.maxsize)
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames or [], list(reader)


def write_tsv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fasta_ids(path):
    ids = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def find_reduced(run_clade_dir):
    """The run's reduced tip assignments; its prefix is the run name."""
    hits = sorted(run_clade_dir.glob("*.reduced.tip_lineage_assignments.tsv"))
    if not hits:
        raise SystemExit(f"No *.reduced.tip_lineage_assignments.tsv in {run_clade_dir}. "
                         "Has step 6 of the run finished?")
    if len(hits) > 1:
        raise SystemExit("More than one reduced assignment file; pass --name to choose:\n  "
                         + "\n  ".join(p.name for p in hits))
    return hits[0]


def backup(path, stamp):
    """Copy path next to itself with a timestamp; return the backup path."""
    target = path.with_name(f"{path.name}.bak-{stamp}")
    shutil.copy2(path, target)
    return target


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run-dir", required=True, type=Path,
                   help="Finished run directory (the one holding clades/).")
    p.add_argument("--clade", required=True, help="Sub-clade to update, e.g. SEA4.")
    p.add_argument("--mode", choices=("temp", "existing"), default="temp",
                   help="temp: new <CLADE>-tmp folder (default). existing: update <CLADE> in place.")
    p.add_argument("--registry-dir", type=Path, default=REPO / "extract_sub_tree/subclades",
                   help="Folder of sub-clade registries.")
    p.add_argument("--suffix", default="tmp",
                   help="Suffix for the temporary folder name. Default: tmp")
    p.add_argument("--name", default=None,
                   help="Run name, if the clade folder holds more than one reduced assignment file.")
    p.add_argument("--include-unassigned", action="store_true",
                   help="Also add queries whose lineage is Unassigned. Default: skip them.")
    p.add_argument("--apply", action="store_true",
                   help="Actually write. Without it, only report what would change.")
    args = p.parse_args()

    run_clade_dir = args.run_dir / "clades" / safe_name(args.clade)
    if not run_clade_dir.is_dir():
        raise SystemExit(f"No such clade in the run: {run_clade_dir}")

    source_dir = find_clade_directory(args.clade, args.registry_dir, aliases={}, strict=False)
    C = safe_name(args.clade)
    tree_dir = run_clade_dir / "tree" / C
    merged_aln = tree_dir / f"{C}.merged.aligned.fa"
    merged_tree = tree_dir / f"{C}.iqtree.contree"
    if not merged_tree.exists():
        merged_tree = tree_dir / f"{C}.iqtree.treefile"
    for path, label in ((merged_aln, "merged alignment"), (merged_tree, "merged tree")):
        if not path.exists():
            raise SystemExit(f"Run is missing its {label}: {path}")

    # queries of this clade, and the lineage each was given
    _, annotation = read_tsv(run_clade_dir / "clade_annotation.tsv")
    query_ids = [(r.get("sequence_id") or "").strip() for r in annotation]
    query_ids = [q for q in query_ids if q]
    reduced_path = (run_clade_dir / f"{args.name}.reduced.tip_lineage_assignments.tsv"
                    if args.name else find_reduced(run_clade_dir))
    if not reduced_path.exists():
        raise SystemExit(f"No such assignment file: {reduced_path}")
    _, reduced = read_tsv(reduced_path)
    # "original_lineage" is the designated lineage, and is what lineages.tsv reports.
    # The "lineage" column is the *reduced* value from the MRCA reduction step, which
    # collapses lineages into an ancestor -- it disagrees with the existing registry for
    # 723 of SEA4's own 1314 backbone tips, so it must not be written back to a registry.
    # Fall back to "lineage" only for an older run that has no original_lineage column.
    def designated(row):
        return ((row.get("original_lineage") or row.get("lineage") or "").strip(),
                (row.get("lineage_parent") or "").strip())

    lineage_of = {(r.get("sequence_id") or "").strip(): designated(r) for r in reduced}

    # existing registry
    reg_path = source_dir / "meta_data.tsv"
    if not reg_path.exists():
        raise SystemExit(f"Source registry has no meta_data.tsv: {source_dir}")
    reg_fields, reg_rows = read_tsv(reg_path)
    known = {(r.get("ID") or "").strip() for r in reg_rows}

    aln_ids = set(fasta_ids(merged_aln))
    tree_text = merged_tree.read_text()

    new_rows, skipped = [], {"already in registry": [], "unassigned": [],
                             "not in merged alignment": [], "no lineage row": []}
    for q in query_ids:
        if q in known:
            skipped["already in registry"].append(q)
            continue
        if q not in aln_ids:
            skipped["not in merged alignment"].append(q)
            continue
        if q not in lineage_of:
            skipped["no lineage row"].append(q)
            continue
        lineage, parent = lineage_of[q]
        if lineage.lower() in UNASSIGNED and not args.include_unassigned:
            skipped["unassigned"].append(q)
            continue
        new_rows.append({"ID": q, "Lineage": lineage, "Parent": parent})

    missing_from_tree = [r["ID"] for r in new_rows if r["ID"] not in tree_text]

    if args.mode == "temp":
        target_dir = args.registry_dir / f"{source_dir.name}-{args.suffix}"
    else:
        target_dir = source_dir

    print(f"clade            {args.clade}")
    print(f"source registry  {source_dir}  ({len(reg_rows)} sequences)")
    print(f"run              {run_clade_dir}  ({len(query_ids)} queries)")
    print(f"target           {target_dir}  [{args.mode}]")
    print(f"\nqueries to add:  {len(new_rows)}")
    for reason, ids in skipped.items():
        if ids:
            preview = ", ".join(ids[:5]) + (" ..." if len(ids) > 5 else "")
            print(f"  skipped, {reason}: {len(ids)}  ({preview})")
    if missing_from_tree:
        print(f"\nWARNING: {len(missing_from_tree)} of them are not tips of {merged_tree.name}: "
              + ", ".join(missing_from_tree[:5]))
    lineages = sorted({r["Lineage"] for r in new_rows})
    fresh = [x for x in lineages if x not in {(r.get("Lineage") or "").strip() for r in reg_rows}]
    print(f"\nlineages among the added queries: {len(lineages)}"
          + (f"; {len(fresh)} not yet in the registry: {', '.join(fresh)}" if fresh else ""))
    print(f"new registry size: {len(reg_rows)} + {len(new_rows)} = {len(reg_rows) + len(new_rows)}")

    if not args.apply:
        print("\n(dry run - nothing written; pass --apply to write)")
        return 0
    if not new_rows:
        print("\nNothing to add; not writing.")
        return 0

    stamp = time.strftime("%Y%m%d-%H%M%S")
    target_dir.mkdir(parents=True, exist_ok=True)
    out_fasta = target_dir / f"{target_dir.name}.fasta"
    out_tree = target_dir / f"{target_dir.name}.contree"
    out_meta = target_dir / "meta_data.tsv"

    if args.mode == "existing":
        for path in (out_fasta, out_tree, out_meta):
            if path.exists():
                print(f"backed up {path.name} -> {backup(path, stamp).name}")
        # the canonical folder may hold differently named fasta/tree files; a
        # registry folder must contain exactly one of each, so move the old ones aside
        for path in list(target_dir.glob("*.fasta")) + list(target_dir.glob("*.contree")):
            if path not in (out_fasta, out_tree):
                moved = path.with_name(f"{path.name}.replaced-{stamp}")
                path.rename(moved)
                print(f"moved aside {path.name} -> {moved.name}")

    shutil.copy2(merged_aln, out_fasta)
    shutil.copy2(merged_tree, out_tree)
    fields = reg_fields if set(REGISTRY_COLUMNS) <= set(reg_fields) else REGISTRY_COLUMNS
    write_tsv(out_meta, fields, reg_rows + new_rows)

    print(f"\nwrote {out_fasta}  ({len(aln_ids)} sequences)")
    print(f"wrote {out_tree}")
    print(f"wrote {out_meta}  ({len(reg_rows) + len(new_rows)} rows)")
    if args.mode == "temp":
        print(f"\nTo run against it, point the clade at the new folder:\n"
              f"  python run_maddog.py --query <new.fa> "
              f"--clades {args.clade} --registry-dir {args.registry_dir}\n"
              f"  (the folder is {target_dir.name}; pass it explicitly rather than relying on "
              f"name matching, which can confuse {source_dir.name} and {target_dir.name})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
