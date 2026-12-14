#!/usr/bin/env python3
"""
Extract one subtree and one alignment subset per metadata clade.

The input tree is used as rooted (e.g. already midpoint rooted); no
rerooting is done. For every value of the clade column, the tree is pruned
to the tips carrying that value while preserving:

  * the terminal order of the input tree (no ladderizing or sorting);
  * bootstrap / support labels on surviving nodes;
  * branch lengths (lengths of collapsed single-child nodes are summed).

Matching sequences are taken from the alignment FASTA and written in the
same order as the subtree tips.

This is a standalone step, not part of run_maddog.py. It produces the two
files a sub-clade registry needs; the lineage registry (meta_data.tsv) is
designated separately by GenerateReferenceLineage.

Output layout
-------------
    <outdir>/
        extraction_summary.tsv
        <clade>/
            <clade><tree suffix>      e.g. SEA4/SEA4.contree
            <clade>.fasta

Example
-------
python -m maddog.scripts.ExtractSubclades \
    --tree Datasets/tree/full_tree_midpoint_rooted.contree \
    --metadata metadata.tsv \
    --alignment alignment.fasta \
    --outdir Datasets/sub_clades \
    --clade-column EPA_minor_clade

Note on support values
----------------------
A pruned subtree carries the branch support of the FULL tree's analysis, which
describes splits among all its tips, not within the sub-clade alone. That is
fine for inspecting membership. Before using a subtree as a designation
backbone, rebuild the tree from <clade>.fasta.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Set

from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Clade, Tree

REPO = Path(__file__).resolve().parents[3]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Extract a subtree and alignment subset for each metadata clade "
            "from an already rooted tree."
        )
    )

    parser.add_argument("--tree", dest="input_tree", required=True, type=Path,
                        help="Rooted input tree (.contree). Used as rooted; "
                             "no rerooting is done.")
    parser.add_argument("--metadata", dest="metadata_tsv", required=True, type=Path,
                        help="TSV with the accession and clade columns.")
    parser.add_argument("--alignment", dest="alignment_fasta", required=True, type=Path,
                        help="Alignment the sub-clade sequences are taken from.")
    parser.add_argument("--outdir", required=True, type=Path,
                        help="One folder per clade is written here, e.g. "
                             "Datasets/sub_clades.")
    parser.add_argument("--tree-suffix", default=None,
                        help="Extension for the written subtrees. Default: the "
                             "input tree's own extension. A sub-clade registry "
                             "expects .contree.")

    parser.add_argument(
        "--accession-column",
        default="primary_accession",
    )
    parser.add_argument(
        "--clade-column",
        default="EPA_minor_clade",
    )
    parser.add_argument(
        "--fallback-column",
        default="EPA_major_clade",
        help=(
            "Column used when --clade-column is missing for a row "
            "(default: EPA_major_clade). Pass '' to disable."
        ),
    )
    parser.add_argument(
        "--missing-values",
        nargs="*",
        default=["NA"],
        help=(
            "Cell values treated as missing, in addition to empty cells "
            "(default: NA)."
        ),
    )
    parser.add_argument(
        "--clades",
        nargs="+",
        help="Only extract these clade values (default: all).",
    )
    parser.add_argument(
        "--min-tips",
        type=int,
        default=2,
        help=(
            "Skip clades with fewer tips in the tree than this "
            "(default: 2)."
        ),
    )

    return parser.parse_args()


def postorder(root: Clade) -> Iterator[Clade]:
    """Iterative postorder, so deep trees do not hit the recursion limit."""
    stack = [(root, False)]

    while stack:
        node, expanded = stack.pop()
        if expanded:
            yield node
        else:
            stack.append((node, True))
            for child in reversed(node.clades):
                stack.append((child, False))


def read_clades(
    metadata_path: Path,
    accession_column: str,
    clade_column: str,
    fallback_column: str,
    missing_values: Set[str],
) -> tuple[Dict[str, List[str]], Dict[str, Set[str]], int]:
    """
    Group accessions by clade label.

    The label is taken from clade_column, or from fallback_column when that
    cell is empty or a missing value. Rows with neither are skipped and
    counted. Also returns, per label, which column(s) it came from.
    """
    clades: Dict[str, List[str]] = defaultdict(list)
    sources: Dict[str, Set[str]] = defaultdict(set)
    seen: Dict[str, str] = {}
    unlabelled = 0

    def value(row: Dict[str, str], column: str) -> str:
        text = (row.get(column) or "").strip()
        return "" if text in missing_values else text

    with metadata_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError("The metadata file has no header.")

        required = [accession_column, clade_column]
        if fallback_column:
            required.append(fallback_column)

        missing = [
            column
            for column in required
            if column not in reader.fieldnames
        ]
        if missing:
            raise ValueError(
                "Missing metadata column(s): " + ", ".join(missing)
            )

        for row in reader:
            accession = (row.get(accession_column) or "").strip()
            if not accession:
                continue

            clade = value(row, clade_column)
            source = clade_column
            if not clade and fallback_column:
                clade = value(row, fallback_column)
                source = fallback_column

            if not clade:
                unlabelled += 1
                continue

            sources[clade].add(source)

            if accession in seen and seen[accession] != clade:
                print(
                    f"WARNING: {accession} is listed under both "
                    f"{seen[accession]!r} and {clade!r}.",
                    file=sys.stderr,
                )
            seen[accession] = clade
            clades[clade].append(accession)

    if not clades:
        raise ValueError(f"No rows have a value in {clade_column!r}.")

    return clades, sources, unlabelled


def read_alignment(path: Path) -> Dict[str, str]:
    sequences: Dict[str, str] = {}

    for record in SeqIO.parse(str(path), "fasta"):
        if record.id in sequences:
            raise ValueError(f"Duplicate alignment ID: {record.id}")
        sequences[record.id] = str(record.seq)

    if not sequences:
        raise ValueError(f"No sequences read from {path}.")

    return sequences


def safe_dirname(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "unnamed"


def combine_lengths(
    parent_length: Optional[float],
    child_length: Optional[float],
) -> Optional[float]:
    if parent_length is None:
        return child_length
    if child_length is None:
        return parent_length
    return parent_length + child_length


def extract_subtree(
    tree: Tree,
    selected: Set[str],
    tip_counts: Dict[int, int],
) -> tuple[Optional[Tree], int]:
    """
    Prune the tree to the selected tips without reordering children.

    Returns the subtree and the number of tips under the MRCA of the
    selected tips in the full tree (equal to len(selected) when the clade
    is monophyletic).
    """
    pruned: Dict[int, Optional[Clade]] = {}
    selected_counts: Dict[int, int] = {}
    mrca_size = tip_counts[id(tree.root)]

    for node in postorder(tree.root):
        key = id(node)

        if node.is_terminal():
            hit = node.name in selected
            selected_counts[key] = int(hit)
            pruned[key] = (
                Clade(
                    branch_length=node.branch_length,
                    name=node.name,
                )
                if hit
                else None
            )
        else:
            selected_counts[key] = sum(
                selected_counts.pop(id(child)) for child in node.clades
            )
            kept = [
                result
                for result in (pruned.pop(id(child)) for child in node.clades)
                if result is not None
            ]

            if not kept:
                pruned[key] = None
            elif len(kept) == 1:
                child = kept[0]
                child.branch_length = combine_lengths(
                    node.branch_length,
                    child.branch_length,
                )
                pruned[key] = child
            else:
                pruned[key] = Clade(
                    branch_length=node.branch_length,
                    name=node.name,
                    confidence=node.confidence,
                    clades=kept,
                )

        if selected_counts[key] == len(selected):
            mrca_size = min(mrca_size, tip_counts[key])

    root = pruned.pop(id(tree.root))
    if root is None:
        return None, 0

    # The root has no parent edge, so its length and support are dropped.
    root.branch_length = None
    root.confidence = None

    return Tree(root=root, rooted=True), mrca_size


def format_support(value: Optional[float]) -> str:
    if value is None:
        return ""

    numeric = float(value)
    if numeric.is_integer():
        return str(int(numeric))

    return f"{numeric:.10f}".rstrip("0").rstrip(".")


def quote_name(name: Optional[str]) -> str:
    if name is None:
        return ""

    special = set("()[],:;' \t\r\n")
    if any(character in special for character in name):
        return "'" + name.replace("'", "''") + "'"

    return name


def serialize_newick(tree: Tree) -> str:
    text: Dict[int, str] = {}

    for node in postorder(tree.root):
        if node.is_terminal():
            label = quote_name(node.name)
        else:
            label = (
                "("
                + ",".join(text.pop(id(child)) for child in node.clades)
                + ")"
            )
            if node.confidence is not None:
                label += format_support(node.confidence)
            elif node.name:
                label += quote_name(node.name)

        if node.branch_length is not None and node is not tree.root:
            label += f":{node.branch_length:.10f}"

        text[id(node)] = label

    return text[id(tree.root)] + ";\n"


def main() -> int:
    args = parse_args()

    try:
        tree = Phylo.read(str(args.input_tree), "newick")

        tip_names = [tip.name for tip in tree.get_terminals()]
        if None in tip_names:
            raise ValueError("The tree contains an unnamed terminal.")
        duplicates = [n for n, c in Counter(tip_names).items() if c > 1]
        if duplicates:
            raise ValueError(
                "Duplicate terminal names: "
                + ", ".join(sorted(duplicates)[:20])
            )
        all_taxa = set(tip_names)

        tip_counts: Dict[int, int] = {}
        for node in postorder(tree.root):
            tip_counts[id(node)] = (
                1
                if node.is_terminal()
                else sum(tip_counts[id(child)] for child in node.clades)
            )

        clades, sources, unlabelled = read_clades(
            args.metadata_tsv,
            accession_column=args.accession_column,
            clade_column=args.clade_column,
            fallback_column=args.fallback_column,
            missing_values=set(args.missing_values),
        )
        alignment = read_alignment(args.alignment_fasta)

        if args.clades:
            unknown = [c for c in args.clades if c not in clades]
            if unknown:
                raise ValueError(
                    "Clade value(s) not in metadata: " + ", ".join(unknown)
                )
            clade_names = list(args.clades)
        else:
            clade_names = sorted(clades)

        dirnames: Dict[str, str] = {}
        for clade in clade_names:
            dirname = safe_dirname(clade)
            if dirname in dirnames.values():
                raise ValueError(
                    f"Clades {clade!r} and "
                    f"{next(k for k, v in dirnames.items() if v == dirname)!r} "
                    f"map to the same directory name {dirname!r}."
                )
            dirnames[clade] = dirname

        suffix = args.tree_suffix or args.input_tree.suffix or ".nwk"
        if suffix and not suffix.startswith("."):
            suffix = "." + suffix
        args.outdir.mkdir(parents=True, exist_ok=True)
        summary_rows = []
        written = 0

        for clade in clade_names:
            accessions = set(clades[clade])
            in_tree = accessions & all_taxa
            row = {
                "clade": clade,
                "directory": dirnames[clade],
                "label_column": ",".join(sorted(sources[clade])),
                "metadata_accessions": len(accessions),
                "tips_in_tree": len(in_tree),
                "not_in_tree": len(accessions - all_taxa),
                "monophyletic": "",
                "mrca_tips": "",
                "sequences_written": 0,
                "tree_tips_missing_from_alignment": "",
                "status": "",
            }

            if len(in_tree) < args.min_tips:
                row["status"] = f"skipped (<{args.min_tips} tips in tree)"
                summary_rows.append(row)
                continue

            subtree, mrca_size = extract_subtree(tree, in_tree, tip_counts)
            assert subtree is not None
            order = [tip.name for tip in subtree.get_terminals()]

            clade_dir = args.outdir / dirnames[clade]
            clade_dir.mkdir(parents=True, exist_ok=True)

            (clade_dir / f"{dirnames[clade]}{suffix}").write_text(
                serialize_newick(subtree),
                encoding="utf-8",
            )

            missing_seqs = [name for name in order if name not in alignment]
            with (clade_dir / f"{dirnames[clade]}.fasta").open(
                "w", encoding="utf-8"
            ) as handle:
                for name in order:
                    if name in alignment:
                        handle.write(f">{name}\n{alignment[name]}\n")

            row["monophyletic"] = "yes" if mrca_size == len(in_tree) else "no"
            row["mrca_tips"] = mrca_size
            row["sequences_written"] = len(order) - len(missing_seqs)
            row["tree_tips_missing_from_alignment"] = ",".join(missing_seqs)
            row["status"] = "ok" if not missing_seqs else "ok (missing sequences)"
            summary_rows.append(row)
            written += 1

        summary_path = args.outdir / "extraction_summary.tsv"
        with summary_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(summary_rows[0]),
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(summary_rows)

    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    skipped = len(summary_rows) - written
    non_mono = sum(1 for row in summary_rows if row["monophyletic"] == "no")
    missing = sum(
        1 for row in summary_rows if row["tree_tips_missing_from_alignment"]
    )

    print(f"Tree tips: {len(all_taxa)}")
    print(f"Metadata rows with no clade label (skipped): {unlabelled}")
    print(f"Clades extracted: {written}")
    print(f"Clades skipped (too few tips): {skipped}")
    print(f"Non-monophyletic clades: {non_mono}")
    print(f"Clades with tips missing from alignment: {missing}")
    print(f"Summary: {summary_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
