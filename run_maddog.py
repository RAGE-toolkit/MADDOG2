#!/usr/bin/env python3
"""Run the whole MADDOG-V2 query pipeline for any sample.

  1. Clade assignment (MAFFT + EPA-ng + GAPPA), once for all queries.
  Then, for every clade the queries were assigned to (EPA_minor_clade) that
  has a reference registry (extract_sub_tree/subclades/<CLADE>/meta_data.tsv):
  2. Clade tree with the queries added (IQ-TREE + TreeTime)
  3. Re-root
  4. Node designation, keeping the registry lineage names
  5. Tip lineage assignment
  6. Reduce lineages
  7. Query summary (summary/lineages.tsv, summary/new_lineages.tsv)
  8. Lineage tree PDF/PNG and interactive HTML
  9. Emerging lineages

Output layout (RUN = --outdir):
  RUN/CladeAssignment/              step 1
  RUN/clades/<CLADE>/               steps 2-9, one folder per clade
  RUN/clades/<CLADE>/logs/          one log per step
  RUN/run_summary.tsv               status of every clade
  RUN/lineages.tsv                  summary/lineages.tsv of all clades
  RUN/emerging_lineages.tsv         emerging lineages of all clades

Steps whose outputs already exist are skipped, so a rerun continues where it
stopped; once a step runs, every later step of that clade runs again.
Use --redo to run everything again.

Example
  python run_maddog.py --query test_data/PHL_2026/PHL.fa \\
      --query-metadata test_data/PHL_2026/PHL_metadata.tsv --outdir tmp/PHL_2026_run
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parent
# Canonical reference data: 651-sequence reference set, its EPA tree and the
# major/minor clade taxon files (which label the three non-RABV outgroup refs).
DATASETS = REPO / "Datasets"
SRC = REPO / "src"
sys.path.insert(0, str(SRC))

from maddog.scripts.Phylogeny import find_clade_directory, safe_name  # noqa: E402

ID_COLUMNS = ["ID", "sequence_id", "accession", "primary_accession"]
NO_CLADE = {"", "NULL", "NA", "NONE", "UNASSIGNED"}
# EPA_major_clade value of the non-RABV references (EBLV-1, EBLV-2, LBV in
# Datasets/clades/ref_minor_clades.tsv). A query placed here is not RABV.
OUTGROUP_CLADE = "outgroup"


def log(message):
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def module(name, *args):
    """Command for a maddog step, run as `python -m maddog.scripts.<name>`."""
    return [sys.executable, "-m", f"maddog.scripts.{name}", *map(str, args)]


def run_step(name, command, outputs, log_dir, state, redo, stamps=None):
    """Run one step unless its outputs exist. state['ran'] forces later steps."""
    outputs = [Path(p) for p in outputs]
    if not redo and not state["ran"] and outputs and all(p.exists() for p in outputs):
        log(f"  {state['label']}: {name} - done earlier, skipped")
        return
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / f"{name}.log"
    log(f"  {state['label']}: {name}")
    start = time.time()
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        filter(None, [str(SRC), os.environ.get("PYTHONPATH", "")])))
    with log_path.open("w") as handle:
        handle.write(" ".join(command) + "\n\n")
        handle.flush()
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, cwd=REPO, env=env)
    if result.returncode != 0:
        raise RuntimeError(f"{name} failed (exit {result.returncode}); see {log_path}")
    for path, text in (stamps or {}).items():
        Path(path).write_text(text)
    missing = [str(p) for p in outputs if not p.exists()]
    if missing:
        raise RuntimeError(f"{name} finished but did not write {', '.join(missing)}; see {log_path}")
    state["ran"] = True
    log(f"  {state['label']}: {name} - {time.time() - start:.0f}s")


# ------------------------------------------------------------
# Tables
# ------------------------------------------------------------

def read_tsv(path):
    csv.field_size_limit(sys.maxsize)
    delimiter = "," if Path(path).suffix.lower() == ".csv" else "\t"
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return reader.fieldnames or [], list(reader)


def write_tsv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def find_column(fields, name):
    """Exact (any case) name, else a prefixed one: year -> collection_year."""
    by_lower = {f.lower(): f for f in fields}
    return by_lower.get(name.lower()) or next(
        (f for f in fields if f.lower().endswith("_" + name.lower())), None)


def merge_year_country(paths, output):
    """ID/year/country table for the emerging-lineage step; earlier files win on duplicate IDs."""
    rows, seen = [], set()
    for path in paths:
        fields, table = read_tsv(path)
        id_col = next((f for f in ID_COLUMNS if f in fields), None)
        if id_col is None:
            log(f"Warning: {path} has no ID column ({', '.join(ID_COLUMNS)}); not used for emerging lineages")
            continue
        year_col, country_col = find_column(fields, "year"), find_column(fields, "country")
        for row in table:
            seq_id = (row.get(id_col) or "").strip()
            if seq_id and seq_id not in seen:
                seen.add(seq_id)
                rows.append({"ID": seq_id,
                             "year": (row.get(year_col) or "").strip() if year_col else "",
                             "country": (row.get(country_col) or "").strip() if country_col else ""})
    write_tsv(output, ["ID", "year", "country"], rows)


def clade_groups(annotation, clade_column):
    """{clade: [annotation rows]} in file order, unassigned queries left out."""
    fields, rows = read_tsv(annotation)
    if clade_column not in fields:
        raise ValueError(f"{annotation} has no {clade_column} column; columns: {fields}")
    groups, unassigned = {}, 0
    for row in rows:
        clade = (row.get(clade_column) or "").strip()
        if clade.upper() in NO_CLADE:
            unassigned += 1
            continue
        groups.setdefault(clade, []).append(row)
    return fields, groups, unassigned


def check_outgroup(annotation, run_dir, allow_outgroup):
    """Stop (or drop queries) when EPA places a query in the outgroup.

    The reference tree carries three non-RABV lyssaviruses (EBLV-1, EBLV-2,
    LBV) labelled "outgroup" in the major-clade taxon file. A query whose best
    major-clade placement is the outgroup is not RABV, so no sub-clade registry
    applies to it. Every query in the outgroup -> exit; some -> warn, write
    outgroup_queries.tsv and carry on with the rest.

    Returns the annotation path to use downstream.
    """
    fields, rows = read_tsv(annotation)
    major = find_column(fields, "EPA_major_clade")
    if major is None:
        log(f"Warning: {annotation} has no EPA_major_clade column; outgroup check skipped")
        return annotation

    outgroup, rabv = [], []
    for row in rows:
        clade = (row.get(major) or "").strip().lower()
        (outgroup if clade == OUTGROUP_CLADE else rabv).append(row)
    if not outgroup:
        return annotation

    id_col = next((f for f in ID_COLUMNS if f in fields), fields[0])
    listing = ", ".join((r.get(id_col) or "").strip() for r in outgroup[:10])
    if len(outgroup) > 10:
        listing += f", ... ({len(outgroup)} in total)"
    report = run_dir / "CladeAssignment" / "outgroup_queries.tsv"
    write_tsv(report, fields, outgroup)

    if not rabv:
        print(f"\nThe query is different than RABV: {len(outgroup)} of "
              f"{len(rows)} sequence(s) were placed in the outgroup "
              f"(non-RABV lyssavirus) part of the reference tree.\n"
              f"  Sequences: {listing}\n"
              f"  Details:   {report}\n"
              f"MADDOG designates RABV lineages only, so nothing further can "
              f"be assigned. Use --allow-outgroup to run anyway.", file=sys.stderr)
        raise SystemExit(2)

    if allow_outgroup:
        log(f"Warning: {len(outgroup)} query(ies) placed in the outgroup (not RABV), "
            f"kept because of --allow-outgroup: {listing}")
        return annotation

    log(f"Warning: {len(outgroup)} query(ies) are different than RABV (placed in the "
        f"outgroup) and are left out: {listing}; see {report}")
    filtered = run_dir / "CladeAssignment" / "clade_annotation_rabv.tsv"
    write_tsv(filtered, fields, rabv)
    return filtered


# ------------------------------------------------------------
# Pipeline
# ------------------------------------------------------------

def run_assignment(args, run_dir):
    out = run_dir / "CladeAssignment"
    annotation = out / "clade_annotation.tsv"
    alignment = out / "input_seqs_with_ref_alignment.fa"
    state = {"ran": False, "label": "all queries"}
    run_step("1_assignment", module(
        "Assignment",
        "--ref-tree", args.ref_tree, "--ref-aln", args.ref_aln, "--query", args.query,
        "--taxon-major", args.taxon_major, "--taxon-minor", args.taxon_minor,
        "--base-dir", run_dir, "--threads", args.threads,
    ), [annotation, alignment], run_dir / "logs", state, args.redo)
    return annotation, alignment, state["ran"]


def run_dedup(args, run_dir, annotation, alignment, upstream_ran):
    """Step 1b: drop queries that already exist in their assigned sub-clade."""
    out = run_dir / "CladeAssignment"
    duplicates = out / "duplicates.tsv"
    ded_annotation = out / f"{annotation.stem}.dedup.tsv"
    ded_alignment = out / f"{alignment.stem}.dedup.fa"
    state = {"ran": upstream_ran, "label": "all queries"}
    run_step("1b_deduplicate", module(
        "Deduplicate", "--annotation", annotation, "--input-alignment", alignment,
        "--outdir", out, "--registry-dir", args.registry_dir,
        "--clade-column", args.clade_column,
        *(["--clade-dir-alias", *(f"{c}={d}" for c, d in args.registry_aliases.items())]
          if args.registry_aliases else []),
    ), [duplicates, ded_annotation, ded_alignment], run_dir / "logs", state, args.redo)
    return ded_annotation, ded_alignment, duplicates, state["ran"]


def expand_duplicates(run_dir, duplicates, results, output):
    """Give each dropped query the lineage of the reference it duplicated."""
    _, dup_rows = read_tsv(duplicates)
    if not dup_rows:
        return 0
    fields, rows = read_tsv(output)
    by_clade = {}
    for clade, status, _ in results:
        if status != "ok":
            continue
        hits = sorted((run_dir / "clades" / safe_name(clade) / "lineage_assignment")
                      .glob("*.tip_lineage_assignments.tsv"))
        if hits:
            by_clade[clade] = read_tsv(hits[0])[1]

    added = []
    for clade, tips in by_clade.items():
        lineage_of = {(r.get("sequence_id") or "").strip(): r for r in tips}
        parent_of = {}
        for r in tips:
            child = (r.get("clade_lineage") or "").strip()
            parent = (r.get("lineage_parent") or "").strip()
            if child and parent:
                parent_of[child] = f"{clade}_{parent}"

        def path_of(lineage):
            chain, seen, current = [], set(), lineage
            while current and current not in seen:
                seen.add(current)
                chain.append(current)
                current = parent_of.get(current)
            return ">".join(reversed(chain))

        for d in dup_rows:
            if (d.get("clade") or "").strip() != clade:
                continue
            reference = (d.get("reference_id") or "").strip()
            source = lineage_of.get(reference)
            if source is None:
                continue
            lineage = (source.get("clade_lineage") or "").strip()
            parent = (source.get("lineage_parent") or "").strip()
            added.append({
                "clade": clade,
                "sequence_id": (d.get("query_id") or "").strip(),
                "lineage": lineage,
                "parent_lineage": f"{clade}_{parent}" if parent else "",
                "lineage_path": path_of(lineage),
                "duplicate_of": reference,
            })
    if not added:
        return 0
    if "duplicate_of" not in fields:
        fields = list(fields) + ["duplicate_of"]
    write_tsv(output, fields, rows + added)
    return len(added)


def run_clade(args, clade, rows, fields, alignment, emerging_meta, upstream_ran):
    name = args.name
    clade_dir = find_clade_directory(clade, args.registry_dir, aliases=args.registry_aliases)
    registry = clade_dir / "meta_data.tsv"
    if not registry.exists():
        return "skipped", f"no reference registry {registry}"

    C = safe_name(clade)
    base = args.outdir / "clades" / C
    tree_dir = base / "tree" / C
    logs = base / "logs"
    state = {"ran": upstream_ran, "label": clade}
    step = lambda *a, **kw: run_step(*a, logs, state, args.redo, **kw)

    # This clade's queries only, so every step and summary is per clade.
    annotation = base / "clade_annotation.tsv"
    write_tsv(annotation, fields, rows)

    contree = clade_dir / f"{clade_dir.name}.contree"
    phylogeny = [
        "--assignment", annotation, "--input-alignment", alignment,
        "--clade-tree-dir", args.registry_dir, "--clade-column", args.clade_column,
        "--clade-dir-alias", f"{clade}={clade_dir.name}",
        "--tree-mode", args.tree_mode, "--base-dir", base, "--threads", args.threads,
        "--bootstrap-method", args.bootstrap_method,
        "--bootstrap-replicates", args.bootstrap_replicates, "--seed", args.seed,
        # When this step runs the tree is rebuilt from scratch, never resumed
        # from an IQ-TREE checkpoint made with other settings.
        "--redo",
    ]
    if contree.exists():
        phylogeny += ["--tree-file", contree.name]
    ancestral = tree_dir / f"{C}.treetime_ancestral" / "ancestral_sequences.fasta"
    treefile = tree_dir / f"{C}.iqtree.treefile"
    rooted = tree_dir / f"{C}.iqtree.rooted.treefile"
    # The tree is only reused if it was built with the same seed.
    seed_stamp = tree_dir / "seed.txt"
    if seed_stamp.exists() and seed_stamp.read_text().strip() != str(args.seed):
        seed_stamp.unlink()
    step("2_phylogeny", module("Phylogeny", *phylogeny), [treefile, ancestral, seed_stamp],
         stamps={seed_stamp: f"{args.seed}\n"})

    step("3_reroot", module(
        "TreeReRoot", "--input_tree", treefile, "--output_tree", rooted, "--order_node", "decrease",
    ), [rooted])

    nodes = base / "NodesAssigned.tsv"
    step("4_assign_nodes", module(
        "AssignNodeDetails", "--tree", rooted, "--ancestral_fasta", ancestral,
        "--base_dir", base, "--output", nodes.name, "--reference_lineages", registry,
    ), [nodes, base / "NodesAssigned_debug.tsv"])

    tips = base / "lineage_assignment" / f"{name}.tip_lineage_assignments.tsv"
    step("5_lineage_assignment", module(
        "LineageAssignment", "--tree", rooted, "--node_assignment", nodes,
        "--reference_lineages", registry, "--base_dir", base,
        "--out_prefix", name, "--clade", clade,
    ), [tips])

    reduced = base / f"{name}.reduced.tip_lineage_assignments.tsv"
    step("6_reduce_lineages", module(
        "reduce_tip_lineage_assignments_mrca", "--assignments", tips, "--output", reduced,
        "--mapping-output", base / f"{name}.lineage_reduction_map.tsv",
        "--summary-output", base / f"{name}.reduced.lineage_summary.tsv",
        "--min-lineage-size", args.min_lineage_size, "--tree", rooted,
        "--mrca-output", base / "mrca",
    ), [reduced])

    summary = base / "summary"
    step("7_summarise", module(
        "summarise", "--queries", annotation, "--assignments", tips,
        "--node_assignment", nodes, "--reference_lineages", registry,
        "--clade", clade, "--outdir", summary,
    ), [summary / "lineages.tsv"])

    title = f"{clade} - {name} query lineages"
    plot = ["--tree", rooted, "--assignments", tips, "--node_assignment", nodes,
            "--queries", annotation, "--clade", clade, "--title", title]
    step("8_plot_tree", module("plot_tree", *plot, "--output", summary / "lineage_tree"),
         [summary / "lineage_tree.pdf"])
    html_meta = ["--metadata", *args.query_metadata, *args.reference_metadata] \
        if args.query_metadata or args.reference_metadata else []
    step("8b_plot_tree_html", module(
        "plot_tree_html", *plot, "--output", summary / "lineage_tree.html", *html_meta,
    ), [summary / "lineage_tree.html"])

    emerging = base / "emerging_lineages.tsv"
    command = module(
        "EmergingLineage", "--tree", rooted, "--node_debug", base / "NodesAssigned_debug.tsv",
        "--tip_lineages", tips, "--metadata", emerging_meta, "--output", emerging,
    )
    if args.sample_pattern:
        command += ["--sample_pattern", args.sample_pattern]
    step("9_emerging_lineages", command, [emerging])

    return "ok", ""


def combine(run_dir, results, relative, output):
    """Concatenate one per-clade table into RUN/<output> with a clade column."""
    fields, rows = ["clade"], []
    for clade, status, _ in results:
        path = run_dir / "clades" / safe_name(clade) / relative
        if status != "ok" or not path.exists():
            continue
        table_fields, table = read_tsv(path)
        fields += [f for f in table_fields if f not in fields]
        rows += [{"clade": clade, **row} for row in table]
    write_tsv(run_dir / output, fields, rows)
    return len(rows)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--query", required=True, type=Path, help="Query FASTA (any sample).")
    p.add_argument("--outdir", type=Path, default=None,
                   help="Run directory. Default: tmp/<name>")
    p.add_argument("--name", default=None,
                   help="Run name used in output file names. Default: query FASTA name")
    p.add_argument("--query-metadata", nargs="*", type=Path, default=[],
                   help="Query metadata TSV/CSV (ID + year/country/host ...). Used for plots and emerging lineages.")
    p.add_argument("--reference-metadata", nargs="*", type=Path, default=[REPO / "metadata.tsv"],
                   help="Reference metadata (accession + collection_year/country/host). Default: metadata.tsv")
    p.add_argument("--clades", nargs="+", default=None,
                   help="Only run these clades (default: every clade the queries were assigned to).")
    p.add_argument("--clade-column", default="EPA_minor_clade",
                   help="clade_annotation.tsv column that names the clade. Default: EPA_minor_clade")
    p.add_argument("--min-queries", type=int, default=1,
                   help="Skip clades with fewer queries than this. Default: 1")

    ref = p.add_argument_group("references")
    ref.add_argument("--registry-dir", type=Path, default=REPO / "extract_sub_tree/subclades",
                     help="Clade folders with <CLADE>.fasta, <CLADE>.contree and meta_data.tsv.")
    ref.add_argument("--registry-alias", nargs="*", default=[], metavar="CLADE=DIR",
                     help="Use a named folder as a clade's registry, e.g. SEA4=SEA4-tmp. "
                          "Applies to the duplicate check and the tree, so a temporary "
                          "registry is used end to end instead of relying on name matching.")
    ref.add_argument("--ref-tree", type=Path, default=DATASETS / "reference/rabv/ref.treefile")
    ref.add_argument("--ref-aln", type=Path, default=DATASETS / "reference/rabv/ref.fa")
    ref.add_argument("--taxon-major", type=Path, default=DATASETS / "clades/ref_major_clades.tsv")
    ref.add_argument("--taxon-minor", type=Path, default=DATASETS / "clades/ref_minor_clades.tsv")

    opt = p.add_argument_group("pipeline options")
    opt.add_argument("--threads", type=int, default=8, help="Threads for MAFFT, EPA-ng and IQ-TREE. Default: 8")
    opt.add_argument("--jobs", type=int, default=1, help="Clades run at the same time. Default: 1")
    opt.add_argument("--tree-mode", choices=("constraint", "starting", "fixed"), default="constraint")
    opt.add_argument("--bootstrap-method", choices=("none", "ufboot", "bootstrap"), default="ufboot")
    opt.add_argument("--bootstrap-replicates", type=int, default=1000)
    opt.add_argument("--seed", type=int, default=12345,
                     help="Random seed for IQ-TREE and TreeTime; same seed + same --threads = same tree. Default: 12345")
    opt.add_argument("--min-lineage-size", type=int, default=20, help="maddog-reduce-lineages. Default: 20")
    opt.add_argument("--sample-pattern", default=None,
                     help=r"Regex removed from query IDs to count replicates once in emerging lineages, e.g. '[-_](D\d+|FTA.*|RDT.*)$'")
    opt.add_argument("--allow-outgroup", action="store_true",
                     help="Keep queries that EPA places in the outgroup (non-RABV lyssaviruses). "
                          "Default: leave them out, and stop if every query is in the outgroup.")
    opt.add_argument("--redo", action="store_true", help="Run every step again, even if outputs exist.")
    opt.add_argument("--keep-duplicates", action="store_true",
                     help="Build the tree with every query, even ones that already exist in the "
                          "sub-clade they were assigned to. Default: drop them (step 1b) and give "
                          "them their reference's lineage in the final table.")

    args = p.parse_args()
    args.name = args.name or args.query.name.split(".")[0]
    args.outdir = (args.outdir or REPO / "tmp" / args.name).resolve()
    for path in [args.query, *args.query_metadata, *args.reference_metadata]:
        if not path.exists():
            p.error(f"file not found: {path}")
    args.query = args.query.resolve()
    args.query_metadata = [x.resolve() for x in args.query_metadata]
    args.reference_metadata = [x.resolve() for x in args.reference_metadata]
    args.registry_dir = args.registry_dir.resolve()

    aliases = {}
    for item in args.registry_alias:
        if "=" not in item:
            p.error(f"--registry-alias wants CLADE=DIR, got: {item}")
        clade, _, folder = item.partition("=")
        clade, folder = clade.strip(), folder.strip()
        if not clade or not folder:
            p.error(f"--registry-alias wants CLADE=DIR, got: {item}")
        if not (args.registry_dir / folder).is_dir():
            p.error(f"--registry-alias {item}: no such folder {args.registry_dir / folder}")
        aliases[clade] = folder
    args.registry_aliases = aliases
    return args


def main():
    args = parse_args()
    run_dir = args.outdir
    run_dir.mkdir(parents=True, exist_ok=True)
    log(f"Run {args.name}: {args.query} -> {run_dir}")

    annotation, alignment, assignment_ran = run_assignment(args, run_dir)
    annotation = check_outgroup(annotation, run_dir, args.allow_outgroup)
    duplicates = None
    if not args.keep_duplicates:
        annotation, alignment, duplicates, assignment_ran = run_dedup(
            args, run_dir, annotation, alignment, assignment_ran)
    fields, groups, unassigned = clade_groups(annotation, args.clade_column)
    log(f"Queries per clade: " + ", ".join(f"{c} {len(r)}" for c, r in groups.items())
        + (f"; {unassigned} without a clade" if unassigned else ""))

    emerging_meta = run_dir / "emerging_metadata.tsv"
    merge_year_country([*args.query_metadata, *args.reference_metadata], emerging_meta)

    results, todo = [], []
    for clade, rows in groups.items():
        if args.clades and clade not in args.clades:
            results.append((clade, "skipped", "not in --clades"))
        elif len(rows) < args.min_queries:
            results.append((clade, "skipped", f"fewer than {args.min_queries} queries"))
        else:
            todo.append((clade, rows))

    def work(item):
        clade, rows = item
        try:
            status, note = run_clade(args, clade, rows, fields, alignment, emerging_meta, assignment_ran)
        except Exception as exc:   # one clade failing does not stop the others
            status, note = "failed", str(exc)
        log(f"{clade}: {status}{' - ' + note if note else ''}")
        return clade, status, note

    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        results += list(pool.map(work, todo))

    counts = {clade: len(rows) for clade, rows in groups.items()}
    write_tsv(run_dir / "run_summary.tsv", ["clade", "queries", "status", "note", "folder"], [
        {"clade": c, "queries": counts[c], "status": s, "note": n,
         "folder": run_dir / "clades" / safe_name(c) if s == "ok" else ""}
        for c, s, n in results
    ])
    n_lineages = combine(run_dir, results, "summary/lineages.tsv", "lineages.tsv")
    n_emerging = combine(run_dir, results, "emerging_lineages.tsv", "emerging_lineages.tsv")
    n_duplicates = 0
    if duplicates is not None and duplicates.exists():
        n_duplicates = expand_duplicates(run_dir, duplicates, results, run_dir / "lineages.tsv")
        n_lineages += n_duplicates

    print()
    for c, s, n in results:
        print(f"  {s:8} {c:14} {counts[c]:5} queries  {n}")
    print(f"\nQuery rows in {run_dir / 'lineages.tsv'}: {n_lineages}"
          + (f" (including {n_duplicates} given their duplicate's lineage)" if n_duplicates else ""))
    print(f"Emerging lineages in {run_dir / 'emerging_lineages.tsv'}: {n_emerging}")
    print(f"Clade status: {run_dir / 'run_summary.tsv'}")
    return 1 if any(s == "failed" for _, s, _ in results) else 0


if __name__ == "__main__":
    raise SystemExit(main())
