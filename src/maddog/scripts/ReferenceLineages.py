#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import logging
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Optional, Sequence

def run(command: Sequence[str], dry_run: bool = False) -> None:
    logging.info("Running: %s", " ".join(shlex.quote(str(x)) for x in command))
    if not dry_run:
        subprocess.run(list(command), check=True)


def module_command(module: str, *arguments: object) -> list[str]:
    return [sys.executable, "-m", module, *(str(value) for value in arguments)]


def write_metadata(tip_assignments: Path, output: Path) -> int:
    """Convert LineageAssignment output into the fixed ID/Lineage registry."""
    if not tip_assignments.exists():
        raise FileNotFoundError(f"Tip lineage assignments not found: {tip_assignments}")

    rows: list[dict[str, str]] = []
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
            if not sequence_id or not lineage or lineage == "Unassigned":
                raise ValueError(
                    f"Reference sequence {sequence_id or '<blank>'} has no assigned lineage"
                )
            if sequence_id in seen:
                raise ValueError(f"Duplicate reference sequence ID: {sequence_id}")
            seen.add(sequence_id)
            rows.append({"ID": sequence_id, "Lineage": lineage})

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["ID", "Lineage"])
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def find_fasta(clade_dir: Path, clade: str) -> Path:
    candidates = []
    for extension in (".fa", ".fasta", ".fas", ".aln", ".fna"):
        candidates.extend(clade_dir.glob(f"*{extension}"))
    candidates = sorted(
        path for path in candidates
        if ".query." not in path.name and ".merged." not in path.name
    )
    exact = [path for path in candidates if path.stem.lower() == clade.lower()]
    if exact:
        return exact[0]
    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        raise FileNotFoundError(f"No reference FASTA found in {clade_dir}")
    raise ValueError(
        f"Several FASTA files found in {clade_dir}; select one with --fasta: "
        + ", ".join(path.name for path in candidates)
    )


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a tree and fixed metadata.tsv lineage registry from a "
            "reference FASTA, without adding query sequences."
        )
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fasta", type=Path, help="Reference aligned FASTA")
    source.add_argument(
        "--clade", help="Clade directory name whose corresponding FASTA is auto-detected"
    )
    parser.add_argument(
        "--clade-tree-dir", type=Path, default=Path("clade_based_trees"),
        help="Root containing clade directories",
    )
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="Output clade directory (default: FASTA parent)")
    parser.add_argument("--metadata", type=Path, default=None,
                        help="Registry output (default: OUTPUT_DIR/metadata.tsv)")
    parser.add_argument("--threads", default="AUTO")
    parser.add_argument("--model", default="TVM+F+R5")
    parser.add_argument("--bootstrap-replicates", type=int, default=1000)
    parser.add_argument("--iqtree-bin", default="iqtree2")
    parser.add_argument("--treetime-bin", default="treetime")
    parser.add_argument("--outgroup", nargs="+", default=[])
    parser.add_argument("--order-node", choices=("increase", "decrease", "none"),
                        default="decrease")
    parser.add_argument("--min-bootstrap", type=float, default=95.0)
    parser.add_argument("--min-tips", type=int, default=10)
    parser.add_argument("--min-parent-tip-diff", type=int, default=5)
    parser.add_argument("--min-exclusive-tips", type=int, default=2)
    parser.add_argument("--extra-iqtree-args", default=None)
    parser.add_argument("--extra-treetime-args", default=None)
    parser.add_argument("--redo", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )
    if args.bootstrap_replicates < 0:
        raise ValueError("--bootstrap-replicates cannot be negative")

    if args.clade:
        output_dir = args.output_dir or args.clade_tree_dir / args.clade
        fasta = find_fasta(output_dir, args.clade)
    else:
        fasta = args.fasta
        if not fasta or not fasta.exists():
            raise FileNotFoundError(f"Reference FASTA not found: {fasta}")
        output_dir = args.output_dir or fasta.parent

    fasta = fasta.resolve()
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    name = args.clade or fasta.stem
    prefix = output_dir / name
    tree = Path(str(prefix) + ".treefile")
    rooted_tree = Path(str(prefix) + ".rooted.treefile")
    ancestral_dir = output_dir / f"{name}.treetime_ancestral"
    ancestral_fasta = ancestral_dir / "ancestral_sequences.fasta"
    nodes = output_dir / "NodesAssigned.tsv"
    lineage_prefix = output_dir / name
    tip_assignments = lineage_prefix.with_suffix(".tip_lineage_assignments.tsv")
    metadata = (args.metadata or output_dir / "metadata.tsv").resolve()

    iqtree = [args.iqtree_bin, "-s", str(fasta), "-m", args.model,
              "-nt", str(args.threads), "-pre", str(prefix)]
    if args.bootstrap_replicates:
        iqtree.extend(["-bb", str(args.bootstrap_replicates)])
    if args.redo:
        iqtree.append("-redo")
    if args.extra_iqtree_args:
        iqtree.extend(shlex.split(args.extra_iqtree_args))
    run(iqtree, args.dry_run)

    if not args.dry_run and not tree.exists():
        raise FileNotFoundError(f"Expected IQ-TREE output not found: {tree}")
    reroot = module_command(
        "maddog.scripts.TreeReRoot", "--input_tree", tree,
        "--output_tree", rooted_tree, "--order_node", args.order_node,
    )
    if args.outgroup:
        reroot.extend(["--outgroup", *args.outgroup])
    run(reroot, args.dry_run)

    treetime = [args.treetime_bin, "ancestral", "--aln", str(fasta),
                "--tree", str(rooted_tree), "--outdir", str(ancestral_dir)]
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
        "--node_assignment", nodes, "--out_prefix", lineage_prefix,
    )
    run(lineage, args.dry_run)

    if args.dry_run:
        logging.info("Would write fixed lineage registry: %s", metadata)
    else:
        count = write_metadata(tip_assignments, metadata)
        logging.info("Wrote %d fixed reference lineages: %s", count, metadata)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        logging.error("%s", exc)
        raise SystemExit(1)
