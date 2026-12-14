#summarise.py

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import pandas as pd
from Bio import SeqIO

UNASSIGNED = "Unassigned"
FASTA_SUFFIXES = {".fa", ".fasta", ".fas", ".fna"}

# Columns of the main outputs; the *_debug.tsv files keep every column.
LINEAGES_COLUMNS = ["sequence_id", "clade", "lineage", "parent_lineage", "lineage_path"]
NEW_LINEAGES_COLUMNS = ["lineage", "parent_lineage", "lineage_path", "assigned_queries"]


def read_table(path):
    path = Path(path)
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    return pd.read_csv(path, sep=sep, dtype=str).fillna("")


def read_queries(path):

    path = Path(path)

    if path.suffix.lower() in FASTA_SUFFIXES:
        ids = [record.id for record in SeqIO.parse(path, "fasta")]
        return ids, {}

    df = read_table(path)

    if "sequence_id" not in df.columns:
        raise ValueError(
            f"{path} has no sequence_id column. "
            f"Available columns: {list(df.columns)}"
        )

    clades = {}
    if "EPA_minor_clade" in df.columns:
        clades = dict(zip(df["sequence_id"], df["EPA_minor_clade"]))

    return df["sequence_id"].tolist(), clades


def read_reference_lineages(path):
    """Return (set of reference lineage names, lineage -> parent from the registry)."""
    df = read_table(path)

    missing = {"ID", "Lineage"} - set(df.columns)
    if missing:
        raise ValueError(
            f"Reference lineage file is missing columns: {sorted(missing)}"
        )

    if "Parent" not in df.columns:
        df["Parent"] = ""

    df = df[df["Lineage"].str.strip() != ""]
    parents = {}

    for lineage, parent in zip(df["Lineage"].str.strip(), df["Parent"].str.strip()):
        parents[lineage] = parent or dotted_parent(lineage)

    # Parents with no direct members are still reference lineages.
    pending = [parent for parent in parents.values() if parent]
    while pending:
        lineage = pending.pop()
        if lineage not in parents:
            parents[lineage] = dotted_parent(lineage)
            if parents[lineage]:
                pending.append(parents[lineage])

    return set(parents), parents


def dotted_parent(lineage):
    return lineage.rsplit(".", 1)[0] if "." in lineage else ""


def lineage_path(lineage, parents):
    """Full ancestry from the top-level lineage down, e.g. M1>M1.8>M1.8.4>AL1."""
    if lineage in ("", UNASSIGNED):
        return ""

    path = []
    seen = set()
    current = lineage

    while current and current not in seen:
        seen.add(current)
        path.append(current)
        current = parents.get(current, dotted_parent(current))

    return ">".join(reversed(path))


def clade_lineage(clade, lineage):
    """SEA4, A1.1 -> SEA4_A1.1. Empty and Unassigned lineages are left as-is."""
    if not clade or lineage in ("", UNASSIGNED):
        return lineage

    return f"{clade}_{lineage}"


def add_clade_prefix(df, clades):
    """Prefix the lineage name columns of df with the clade of each row."""
    df = df.copy()

    for column in ("lineage", "parent_lineage", "alias_of"):
        if column in df.columns:
            df[column] = [
                clade_lineage(clade, lineage)
                for clade, lineage in zip(clades, df[column])
            ]

    if "lineage_path" in df.columns:
        df["lineage_path"] = [
            ">".join(clade_lineage(clade, part) for part in path.split(">")) if path else ""
            for clade, path in zip(clades, df["lineage_path"])
        ]

    return df


def lineage_status(lineage, reference_set):
    if lineage in ("", UNASSIGNED):
        return "unassigned"

    return "reference" if lineage in reference_set else "new"


def summarise_queries(query_ids, query_clades, assignments, parents, reference_set, alias_of):
    assigned = {
        row["sequence_id"]: row
        for _, row in assignments.iterrows()
    }

    rows = []

    for query_id in query_ids:
        row = assigned.get(query_id)

        if row is None:
            # Not in this tree: no clade, or placed in a clade not run here.
            lineage = ""
            status = "not_in_tree"
            node_id = ""
        else:
            lineage = row["lineage"]
            status = lineage_status(lineage, reference_set)
            node_id = row.get("assigned_node_id", "")

        named = lineage not in ("", UNASSIGNED)

        rows.append(
            {
                "sequence_id": query_id,
                "clade": query_clades.get(query_id, ""),
                "lineage": lineage,
                "alias_of": alias_of.get(lineage, ""),
                "parent_lineage": parents.get(lineage, dotted_parent(lineage)) if named else "",
                "lineage_path": lineage_path(lineage, parents),
                "lineage_status": status,
                "assigned_node_id": node_id,
            }
        )

    return pd.DataFrame(rows)


def summarise_new_lineages(nodes, lineages_df, parents, reference_set, alias_of):
    """One row per designated lineage that is not in the reference registry."""
    reference_ids = set()
    query_by_lineage: Dict[str, List[str]] = {}

    for _, row in lineages_df.iterrows():
        if row["lineage_status"] == "new":
            query_by_lineage.setdefault(row["lineage"], []).append(row["sequence_id"])

    query_ids = set(lineages_df["sequence_id"])
    rows = []

    for _, node in nodes.iterrows():
        lineage = node["lineage"]

        if lineage == "" or lineage in reference_set:
            continue

        tips = [tip for tip in node.get("descendant_tip_labels", "").split(",") if tip]
        queries_in_clade = [tip for tip in tips if tip in query_ids]
        assigned_queries = query_by_lineage.get(lineage, [])

        rows.append(
            {
                "lineage": lineage,
                "alias_of": alias_of.get(lineage, ""),
                "parent_lineage": parents.get(lineage, ""),
                "lineage_path": lineage_path(lineage, parents),
                "node_id": node["node_id"],
                "bootstrap": node.get("bootstrap", ""),
                "clade_tip_count": node.get("descendant_tip_count", len(tips)),
                "clade_query_count": len(queries_in_clade),
                "clade_reference_count": len(tips) - len(queries_in_clade),
                "assigned_query_count": len(assigned_queries),
                "assigned_queries": ",".join(assigned_queries),
            }
        )

    columns = [
        "lineage", "alias_of", "parent_lineage", "lineage_path", "node_id", "bootstrap",
        "clade_tip_count", "clade_query_count", "clade_reference_count",
        "assigned_query_count", "assigned_queries",
    ]

    return pd.DataFrame(rows, columns=columns)


def new_lineages_from_assignments(lineages_df):
    """Fallback without --node_assignment: new lineages seen among the queries."""
    new = lineages_df[lineages_df["lineage_status"] == "new"]

    return (
        new.groupby(["lineage", "alias_of", "parent_lineage", "lineage_path"], sort=False)["sequence_id"]
        .agg(assigned_query_count="count", assigned_queries=",".join)
        .reset_index()
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Summarise lineage assignments for query sequences and list new "
            "lineages that are not in the reference set."
        )
    )

    parser.add_argument(
        "--queries",
        required=True,
        help=(
            "Query sequences: CladeAssignment/clade_annotation.tsv (keeps the "
            "EPA clade) or the query FASTA."
        ),
    )

    parser.add_argument(
        "--assignments",
        required=True,
        nargs="+",
        help="One or more *.tip_lineage_assignments.tsv files from maddog-lineage-assignment.",
    )

    parser.add_argument(
        "--reference_lineages",
        required=True,
        nargs="+",
        help="Reference lineage registry (meta_data.tsv with ID, Lineage, Parent).",
    )

    parser.add_argument(
        "--node_assignment",
        nargs="*",
        default=[],
        help=(
            "NodesAssigned.tsv from maddog-assign-nodes. Recommended: adds the "
            "node, support and clade composition of each new lineage, and new "
            "lineages that no query is directly assigned to."
        ),
    )

    parser.add_argument(
        "--clade",
        default=None,
        help=(
            "Sub-clade used to prefix lineage names (A1.1 -> SEA4_A1.1). "
            "Default: each query's EPA clade, or the single clade of the queries "
            "in the tree for new lineages. Use --no_clade_prefix to keep bare names."
        ),
    )

    parser.add_argument(
        "--no_clade_prefix",
        action="store_true",
        help="Write lineage names without the sub-clade prefix.",
    )

    parser.add_argument(
        "--outdir",
        default=".",
        help="Output directory for lineages.tsv and new_lineages.tsv. Default: current directory",
    )

    parser.add_argument(
        "--debug_dir",
        default=None,
        help=(
            "Directory for the full lineages_debug.tsv and new_lineages_debug.tsv. "
            "Default: the lineage_assignment directory of the first --assignments file."
        ),
    )

    args = parser.parse_args()

    query_ids, query_clades = read_queries(args.queries)

    reference_set = set()
    parents = {}
    for path in args.reference_lineages:
        lineages, registry_parents = read_reference_lineages(path)
        reference_set |= lineages
        parents.update(registry_parents)

    assignments = pd.concat(
        [read_table(path) for path in args.assignments],
        ignore_index=True,
    )

    nodes = pd.DataFrame()
    alias_of = {}
    if args.node_assignment:
        nodes = pd.concat(
            [read_table(path) for path in args.node_assignment],
            ignore_index=True,
        )
        # Tree parents first, so new lineages get their actual parent;
        # registry parents take precedence for reference lineages.
        tree_parents = dict(zip(nodes["lineage"], nodes["lineage_parent"]))
        parents = {**tree_parents, **parents}
        if "alias_of" in nodes.columns:
            alias_of = {
                lineage: alias for lineage, alias in zip(nodes["lineage"], nodes["alias_of"])
                if alias
            }

    for lineage, parent in zip(assignments["lineage"], assignments["lineage_parent"]):
        if lineage not in ("", UNASSIGNED) and lineage not in parents:
            parents[lineage] = parent

    lineages_df = summarise_queries(
        query_ids, query_clades, assignments, parents, reference_set, alias_of
    )

    if nodes.empty:
        new_df = new_lineages_from_assignments(lineages_df)
    else:
        new_df = summarise_new_lineages(nodes, lineages_df, parents, reference_set, alias_of)

    if not args.no_clade_prefix:
        in_tree = lineages_df[lineages_df["lineage_status"] != "not_in_tree"]
        tree_clades = sorted(set(in_tree["clade"]) - {""})
        default_clade = args.clade or (tree_clades[0] if len(tree_clades) == 1 else "")
        if not default_clade and len(tree_clades) > 1:
            print(
                f"Warning: queries span several clades {tree_clades}; new lineages "
                "without assigned queries are left unprefixed. Use --clade."
            )

        # A new lineage takes the clade of the queries assigned to it.
        lineage_clade = dict(zip(in_tree["lineage"], in_tree["clade"]))
        new_clades = [
            args.clade or lineage_clade.get(lineage) or default_clade
            for lineage in new_df["lineage"]
        ]
        query_clades_col = [
            args.clade or clade
            for clade in lineages_df["clade"]
        ]
        lineages_df = add_clade_prefix(lineages_df, query_clades_col)
        new_df = add_clade_prefix(new_df, new_clades)

    outdir = Path(args.outdir)
    debug_dir = Path(args.debug_dir or Path(args.assignments[0]).parent)
    outdir.mkdir(parents=True, exist_ok=True)
    debug_dir.mkdir(parents=True, exist_ok=True)

    lineages_path = outdir / "lineages.tsv"
    new_path = outdir / "new_lineages.tsv"
    lineages_df[LINEAGES_COLUMNS].to_csv(lineages_path, sep="\t", index=False)
    new_df[NEW_LINEAGES_COLUMNS].to_csv(new_path, sep="\t", index=False)

    # Full tables, with status, node and clade composition columns.
    lineages_debug_path = debug_dir / "lineages_debug.tsv"
    new_debug_path = debug_dir / "new_lineages_debug.tsv"
    lineages_df.to_csv(lineages_debug_path, sep="\t", index=False)
    new_df.to_csv(new_debug_path, sep="\t", index=False)

    counts = lineages_df["lineage_status"].value_counts()
    print(f"Queries: {len(lineages_df)}")
    for status in ("reference", "new", "unassigned", "not_in_tree"):
        print(f"  {status}: {counts.get(status, 0)}")
    print(f"New lineages: {len(new_df)}")
    print(f"Wrote {lineages_path}")
    print(f"Wrote {new_path}")
    print(f"Wrote {lineages_debug_path}")
    print(f"Wrote {new_debug_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
