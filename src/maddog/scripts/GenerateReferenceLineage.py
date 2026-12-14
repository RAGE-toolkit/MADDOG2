#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import logging
import shlex
import shutil
from pathlib import Path
from typing import Optional, Sequence

from maddog.scripts.ReferenceLineages import find_fasta, module_command, run


def write_metadata(tip_assignments: Path, output: Path, unassigned_output: Path) -> tuple[int, int]:

    if not tip_assignments.exists():
        raise FileNotFoundError(f"Tip lineage assignments not found: {tip_assignments}")

    rows: list[dict[str, str]] = []
    unassigned: list[str] = []
    seen: set[str] = set()
    with tip_assignments.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sequence_id", "lineage"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{tip_assignments} must contain sequence_id and lineage columns"
            )
        for row in reader:
            sequence_id = (row.get("sequence_id") or "").strip()
            lineage = (row.get("lineage") or "").strip()
            if not sequence_id:
                raise ValueError(f"Blank sequence ID in {tip_assignments}")
            if sequence_id in seen:
                raise ValueError(f"Duplicate reference sequence ID: {sequence_id}")
            seen.add(sequence_id)
            if not lineage or lineage == "Unassigned":
                unassigned.append(sequence_id)
            else:
                parent = (row.get("lineage_parent") or "").strip()
                rows.append({"ID": sequence_id, "Lineage": lineage, "Parent": parent})

    if not rows:
        raise ValueError(
            f"No reference sequence has an assigned lineage in {tip_assignments}"
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=["ID", "Lineage", "Parent"]
        )
        writer.writeheader()
        writer.writerows(rows)
    with unassigned_output.open("w", encoding="utf-8", newline="") as handle:
        handle.write("ID\n")
        handle.writelines(f"{sequence_id}\n" for sequence_id in unassigned)
    return len(rows), len(unassigned)


def find_tree(clade_dir: Path, clade: str) -> Path:
    exact = clade_dir / f"{clade}.contree"
    if exact.exists():
        return exact
    candidates = sorted(clade_dir.glob("*.contree"))
    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        raise FileNotFoundError(f"No .contree found in {clade_dir}")
    raise ValueError(
        f"Several .contree files found in {clade_dir}; select one with --tree: "
        + ", ".join(path.name for path in candidates)
    )


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a fixed metadata.tsv lineage registry from an existing "
            "clade tree (.contree) and its reference FASTA, skipping IQ-TREE."
        )
    )
    parser.add_argument(
        "--clade", help="Clade directory name; its .contree and FASTA are auto-detected"
    )
    parser.add_argument(
        "--clade-tree-dir", type=Path, default=Path("extract_sub_tree/subclades"),
        help="Root containing clade directories",
    )
    parser.add_argument("--tree", type=Path, default=None,
                        help="Existing clade tree (default: CLADE_DIR/CLADE.contree)")
    parser.add_argument("--fasta", type=Path, default=None,
                        help="Reference aligned FASTA (default: CLADE_DIR/CLADE.fasta)")
    parser.add_argument("--work-dir", type=Path, default=Path("tmp"),
                        help="Root for intermediate outputs, written to WORK_DIR/NAME")
    parser.add_argument("--metadata", type=Path, default=None,
                        help="Final registry (default: CLADE_DIR/meta_data.tsv)")
    parser.add_argument("--treetime-bin", default="treetime")
    parser.add_argument("--outgroup", nargs="+", default=[])
    parser.add_argument("--order-node", choices=("increase", "decrease", "none"),
                        default="decrease")
    parser.add_argument("--min-bootstrap", type=float, default=95.0)
    parser.add_argument("--min-tips", type=int, default=10)
    parser.add_argument("--min-parent-tip-diff", type=int, default=5)
    parser.add_argument("--min-exclusive-tips", type=int, default=2)
    parser.add_argument("--extra-treetime-args", default=None)
    parser.add_argument("--seed", type=int, default=12345,
                        help="TreeTime --rng-seed, for reproducible ancestral sequences. Default: 12345")
    parser.add_argument("--redo", action="store_true",
                        help="Rerun TreeTime even if ancestral sequences already exist")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args(argv)
    if not args.clade and not (args.tree and args.fasta):
        parser.error("provide --clade, or both --tree and --fasta")
    return args


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    clade_dir = args.clade_tree_dir / args.clade if args.clade else None
    fasta = args.fasta or find_fasta(clade_dir, args.clade)
    tree = args.tree or find_tree(clade_dir, args.clade)
    for path, label in ((fasta, "Reference FASTA"), (tree, "Clade tree")):
        if not path.exists():
            raise FileNotFoundError(f"{label} not found: {path}")

    fasta = fasta.resolve()
    tree = tree.resolve()
    name = args.clade or fasta.stem
    output_dir = (args.work_dir / name).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = output_dir / name
    rooted_tree = Path(str(prefix) + ".rooted.treefile")
    ancestral_dir = output_dir / f"{name}.treetime_ancestral"
    ancestral_fasta = ancestral_dir / "ancestral_sequences.fasta"
    nodes = output_dir / "NodesAssigned.tsv"
    tip_assignments = prefix.with_suffix(".tip_lineage_assignments.tsv")
    work_metadata = output_dir / "meta_data.tsv"
    metadata = (args.metadata or (clade_dir or fasta.parent) / "meta_data.tsv").resolve()

    logging.info("Using existing tree (IQ-TREE skipped): %s", tree)
    reroot = module_command(
        "maddog.scripts.TreeReRoot", "--input_tree", tree,
        "--output_tree", rooted_tree, "--order_node", args.order_node,
    )
    if args.outgroup:
        reroot.extend(["--outgroup", *args.outgroup])
    run(reroot, args.dry_run)

    if ancestral_fasta.exists() and not args.redo:
        logging.info("Reusing TreeTime ancestral sequences: %s", ancestral_fasta)
    else:
        treetime = [args.treetime_bin, "ancestral", "--aln", str(fasta),
                    "--tree", str(rooted_tree), "--outdir", str(ancestral_dir),
                    "--rng-seed", str(args.seed)]
        if args.extra_treetime_args:
            treetime.extend(shlex.split(args.extra_treetime_args))
        run(treetime, args.dry_run)

    assign_nodes = module_command(
        "maddog.scripts.AssignNodeDetails", "--tree", rooted_tree,
        "--ancestral_fasta", ancestral_fasta, "--observed_fasta", fasta,
        "--base_dir", output_dir, "--output", nodes.name,
        "--min_bootstrap", args.min_bootstrap, "--min_tips", args.min_tips,
        "--min_parent_tip_diff", args.min_parent_tip_diff,
        "--min_exclusive_tips", args.min_exclusive_tips,
    )
    run(assign_nodes, args.dry_run)
    lineage = module_command(
        "maddog.scripts.LineageAssignment", "--tree", rooted_tree,
        "--node_assignment", nodes, "--out_prefix", prefix,
    )
    run(lineage, args.dry_run)

    if args.dry_run:
        logging.info("Would write fixed lineage registry: %s", metadata)
    else:
        unassigned = output_dir / f"{name}.unassigned_references.tsv"
        count, excluded = write_metadata(tip_assignments, work_metadata, unassigned)
        metadata.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(work_metadata), str(metadata))
        logging.info("Wrote %d fixed reference lineages: %s", count, metadata)
        if excluded:
            logging.warning(
                "Excluded %d unassigned reference sequences from the registry: %s",
                excluded, unassigned,
            )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        logging.error("%s", exc)
        raise SystemExit(1)
