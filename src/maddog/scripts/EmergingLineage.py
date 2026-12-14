#!/usr/bin/env python3

import argparse
import re
from pathlib import Path
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from Bio import Phylo


# ------------------------------------------------------------
# General helpers
# ------------------------------------------------------------

def read_table(path):
    path = Path(path)

    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)

    return pd.read_csv(path, sep="\t", low_memory=False)


def parse_tip_labels(value):
    if pd.isna(value):
        return []

    value = str(value).strip()

    if value == "":
        return []

    return [
        x.strip()
        for x in value.split(",")
        if x.strip()
    ]


def clean_tip_name(name):
    """
    Keep tip naming consistent with MADDOG-V2.

    This deliberately does not strip accession versions automatically,
    because the Python MADDOG-V2 workflow keeps the tree tip identifiers.
    """
    if name is None:
        return ""

    return str(name).strip()


def count_samples(tips, sample_pattern):
    """
    Number of distinct samples among tips. Replicate tips of one sample
    collapse to the same ID once sample_pattern (a regex) is removed,
    e.g. N5-D0 and N5-FTA-D3 both become N5.
    """
    return len({
        re.sub(sample_pattern, "", tip)
        for tip in tips
    })


# ------------------------------------------------------------
# Tree / NODE_* mapping
# ------------------------------------------------------------

def make_internal_node_maps(
    tree,
    ancestral_prefix="NODE_",
    ancestral_digits=7,
    ancestral_index_base=0,
    internal_order="preorder",
):
    """
    Reproduce the NODE_* numbering used by AssignNodeDetails.py.

    Returns:
        clade_to_node_id
        node_id_to_clade
    """

    internal_nodes = tree.get_nonterminals(order=internal_order)

    clade_to_node_id = {}
    node_id_to_clade = {}

    for index, clade in enumerate(
        internal_nodes,
        start=ancestral_index_base,
    ):
        node_id = (
            f"{ancestral_prefix}"
            f"{index:0{ancestral_digits}d}"
        )

        clade_to_node_id[clade] = node_id
        node_id_to_clade[node_id] = clade

    return clade_to_node_id, node_id_to_clade


def build_parent_map(tree):
    parents = {}

    for parent in tree.find_clades(order="level"):
        for child in parent.clades:
            parents[child] = parent

    return parents


def is_descendant_of(tree, child, ancestor):
    """
    Return True when child is contained within ancestor.
    """

    if child == ancestor:
        return True

    for descendant in ancestor.find_clades(order="preorder"):
        if descendant == child:
            return True

    return False


# ------------------------------------------------------------
# Tip lineage assignments
# ------------------------------------------------------------

def read_tip_lineages(path):
    """
    Read output from MADDOG-V2 LineageAssignment.py.

    Expected columns:
        sequence_id
        lineage
    """

    df = read_table(path)

    required = {
        "sequence_id",
        "lineage",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            "Tip lineage file is missing required columns: "
            + ", ".join(sorted(missing))
        )

    df = df[
        [
            "sequence_id",
            "lineage",
        ]
    ].copy()

    df["sequence_id"] = (
        df["sequence_id"]
        .astype(str)
        .str.strip()
    )

    df["lineage"] = (
        df["lineage"]
        .astype(str)
        .str.strip()
    )

    return df


def build_lineage_maps(tip_lineages):
    tip_to_lineage = dict(
        zip(
            tip_lineages["sequence_id"],
            tip_lineages["lineage"],
        )
    )

    lineage_to_tips = defaultdict(list)

    for tip, lineage in tip_to_lineage.items():
        if lineage in [
            "",
            "NA",
            "NaN",
            "nan",
            "Unassigned",
        ]:
            continue

        lineage_to_tips[lineage].append(tip)

    return tip_to_lineage, lineage_to_tips


# ------------------------------------------------------------
# Metadata
# ------------------------------------------------------------

def read_metadata(
    path,
    id_column,
    year_column,
    country_column,
):
    df = read_table(path)

    required = {
        id_column,
        year_column,
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            "Metadata file is missing required columns: "
            + ", ".join(sorted(missing))
        )

    keep_columns = [
        id_column,
        year_column,
    ]

    if country_column in df.columns:
        keep_columns.append(country_column)

    df = df[keep_columns].copy()

    df = df.rename(
        columns={
            id_column: "sequence_id",
            year_column: "year",
            country_column: "country",
        }
    )

    df["sequence_id"] = (
        df["sequence_id"]
        .astype(str)
        .str.strip()
    )

    df["year"] = pd.to_numeric(
        df["year"],
        errors="coerce",
    )

    if "country" not in df.columns:
        df["country"] = pd.NA

    return df


# ------------------------------------------------------------
# Candidate identification
# ------------------------------------------------------------

def initial_candidate_filter(
    node_df,
    min_bootstrap,
    min_tips,
    max_tips,
    sample_pattern=None,
):
    """
    Equivalent to the initial MADDOG emerging-lineage node selection:

        bootstrap >= 70
        5 <= tips <= 9

    With sample_pattern set, tips are counted as distinct samples so
    replicate sequences of one sample count once.
    """

    df = node_df.copy()

    if "node_type" in df.columns:
        df = df[
            df["node_type"] == "internal"
        ].copy()

    df["bootstrap_numeric"] = pd.to_numeric(
        df["bootstrap"],
        errors="coerce",
    )

    if "descendant_tip_count" in df.columns:
        df["tip_count"] = pd.to_numeric(
            df["descendant_tip_count"],
            errors="coerce",
        )

    elif "n_tips" in df.columns:
        df["tip_count"] = pd.to_numeric(
            df["n_tips"],
            errors="coerce",
        )

    else:
        raise ValueError(
            "Node table requires descendant_tip_count "
            "or n_tips."
        )

    if sample_pattern:
        df["tip_count"] = df["descendant_tip_labels"].map(
            lambda value: count_samples(
                parse_tip_labels(value),
                sample_pattern,
            )
        )

    df = df[
        df["bootstrap_numeric"].notna()
    ].copy()

    df = df[
        df["bootstrap_numeric"] >= min_bootstrap
    ].copy()

    df = df[
        (
            df["tip_count"] >= min_tips
        )
        &
        (
            df["tip_count"] <= max_tips
        )
    ].copy()

    return df


# ------------------------------------------------------------
# Parent lineage determination
# ------------------------------------------------------------

def assign_parent_lineage(
    candidates,
    tip_to_lineage,
    lineage_to_tips,
    tree,
    node_id_to_clade,
    min_parent_lineage_size,
):
    """
    A candidate is accepted only when:

      1. all descendant tips belong to one existing lineage;
      2. that lineage contains at least min_parent_lineage_size tips;
      3. the candidate node occurs below the MRCA of that lineage.

    This corresponds to the PARENT LINEAGES section of additions3.1.R.
    """

    results = []

    tree_tip_names = {
        tip.name
        for tip in tree.get_terminals()
    }

    for _, row in candidates.iterrows():

        node_id = str(row["node_id"])

        candidate_clade = node_id_to_clade.get(
            node_id
        )

        if candidate_clade is None:
            continue

        descendant_tips = parse_tip_labels(
            row["descendant_tip_labels"]
        )

        descendant_lineages = []

        valid = True

        for tip in descendant_tips:

            lineage = tip_to_lineage.get(tip)

            if lineage is None:
                valid = False
                break

            if lineage in [
                "",
                "NA",
                "Unassigned",
                "nan",
            ]:
                valid = False
                break

            descendant_lineages.append(lineage)

        if not valid:
            continue

        unique_lineages = sorted(
            set(descendant_lineages)
        )

        # MADDOG:
        # if length(clades) == 1
        if len(unique_lineages) != 1:
            continue

        parent_lineage = unique_lineages[0]

        parent_tips = [
            tip
            for tip in lineage_to_tips[
                parent_lineage
            ]
            if tip in tree_tip_names
        ]

        if len(parent_tips) < min_parent_lineage_size:
            continue

        try:
            lineage_mrca = tree.common_ancestor(
                parent_tips
            )
        except Exception:
            continue

        if not is_descendant_of(
            tree,
            candidate_clade,
            lineage_mrca,
        ):
            continue

        result = row.copy()

        result["parent_lineage"] = (
            parent_lineage
        )

        result["parent_lineage_tip_count"] = (
            len(parent_tips)
        )

        results.append(result)

    if len(results) == 0:
        return pd.DataFrame(
            columns=list(candidates.columns)
            + [
                "parent_lineage",
                "parent_lineage_tip_count",
            ]
        )

    return pd.DataFrame(results)


# ------------------------------------------------------------
# Difference from ancestral node
# ------------------------------------------------------------

def filter_shared_ancestral_difference(candidates):
    """
    AssignNodeDetails.py already calculates maddog_diff_count.

    maddog_diff_count > 0 means at least one nucleotide position is
    different between the ancestral node and ALL descendant sequences.
    """

    df = candidates.copy()

    if "maddog_diff_count" not in df.columns:

        if "diff_count" in df.columns:
            df["maddog_diff_count"] = df[
                "diff_count"
            ]

        elif "n_diff_ancestor" in df.columns:
            df["maddog_diff_count"] = df[
                "n_diff_ancestor"
            ]

        else:
            raise ValueError(
                "Node debug table does not contain "
                "maddog_diff_count/diff_count/"
                "n_diff_ancestor. Run maddog-assign-nodes "
                "with ancestral FASTA first."
            )

    df["maddog_diff_count_numeric"] = (
        pd.to_numeric(
            df["maddog_diff_count"],
            errors="coerce",
        )
        .fillna(0)
    )

    df = df[
        df["maddog_diff_count_numeric"] > 0
    ].copy()

    return df


# ------------------------------------------------------------
# Overlapping candidates
# ------------------------------------------------------------

def remove_overlapping_candidates(
    candidates,
    node_id_to_clade,
):
    """
    Reproduce:

        nodes_diff$overlaps
        nodes_diff <- nodes_diff[overlaps == 0,]

    If another qualifying emerging node is descended from a candidate,
    remove the shallower/parent candidate and keep the deeper node.
    """

    if len(candidates) <= 1:
        result = candidates.copy()
        result["overlaps"] = 0
        return result

    candidate_ids = set(
        candidates["node_id"].astype(str)
    )

    overlap_counts = {}

    for node_id in candidate_ids:

        clade = node_id_to_clade.get(node_id)

        if clade is None:
            overlap_counts[node_id] = 0
            continue

        descendants = set()

        for descendant in clade.find_clades(
            order="preorder"
        ):
            if descendant == clade:
                continue

            for other_id in candidate_ids:

                if other_id == node_id:
                    continue

                if (
                    node_id_to_clade.get(other_id)
                    == descendant
                ):
                    descendants.add(other_id)

        overlap_counts[node_id] = len(
            descendants
        )

    df = candidates.copy()

    df["overlaps"] = (
        df["node_id"]
        .astype(str)
        .map(overlap_counts)
        .fillna(0)
    )

    df = df[
        df["overlaps"] == 0
    ].copy()

    return df


# ------------------------------------------------------------
# Significant diversity
# ------------------------------------------------------------

def lineage_patristic_95(
    tree,
    lineage_tips,
):
    """
    Calculate the 95th percentile of the full pairwise patristic
    distance matrix for the parent lineage.

    The R implementation uses distTips() followed by quantile(..., 0.95).
    """

    tips = [
        tip
        for tip in lineage_tips
        if tree.find_any(name=tip) is not None
    ]

    if len(tips) < 2:
        return None

    distances = []

    # Include the full matrix including diagonal zeros.
    # This mimics quantile(as.matrix(distTips(...)), 0.95).
    for tip1 in tips:
        for tip2 in tips:

            if tip1 == tip2:
                distances.append(0.0)

            else:
                distance = tree.distance(
                    tip1,
                    tip2,
                )

                distances.append(float(distance))

    if len(distances) == 0:
        return None

    return float(
        np.quantile(
            np.asarray(distances),
            0.95,
        )
    )


def filter_significant_diversity(
    candidates,
    tree,
    node_id_to_clade,
    lineage_to_tips,
):
    """
    Candidate node -> immediate parent branch distance must be at least
    the 95th percentile of patristic distances within the existing
    parent lineage.
    """

    parents = build_parent_map(tree)

    rows = []

    percentile_cache = {}

    for _, row in candidates.iterrows():

        node_id = str(row["node_id"])

        clade = node_id_to_clade.get(node_id)

        if clade is None:
            continue

        parent = parents.get(clade)

        if parent is None:
            continue

        parent_lineage = row[
            "parent_lineage"
        ]

        if parent_lineage not in percentile_cache:

            percentile_cache[
                parent_lineage
            ] = lineage_patristic_95(
                tree,
                lineage_to_tips[
                    parent_lineage
                ],
            )

        threshold = percentile_cache[
            parent_lineage
        ]

        if threshold is None:
            continue

        # Distance from node to its immediate parent.
        #
        # In a Newick tree this is simply the branch length
        # leading to the candidate node.
        branch_distance = clade.branch_length

        if branch_distance is None:
            branch_distance = tree.distance(
                parent,
                clade,
            )

        branch_distance = float(
            branch_distance
        )

        result = row.copy()

        result[
            "parent_branch_distance"
        ] = branch_distance

        result[
            "lineage_patristic_95"
        ] = threshold

        result[
            "passes_distance_filter"
        ] = (
            branch_distance >= threshold
        )

        if branch_distance >= threshold:
            rows.append(result)

    if len(rows) == 0:
        return pd.DataFrame(
            columns=list(candidates.columns)
            + [
                "parent_branch_distance",
                "lineage_patristic_95",
                "passes_distance_filter",
            ]
        )

    return pd.DataFrame(rows)


# ------------------------------------------------------------
# Metadata / time span
# ------------------------------------------------------------

def add_metadata_information(
    candidates,
    metadata,
    max_year_span,
):
    metadata_index = (
        metadata
        .drop_duplicates("sequence_id")
        .set_index("sequence_id")
    )

    rows = []

    for _, row in candidates.iterrows():

        tips = parse_tip_labels(
            row["descendant_tip_labels"]
        )

        years = []
        countries = []

        for tip in tips:

            if tip not in metadata_index.index:
                continue

            metadata_row = metadata_index.loc[
                tip
            ]

            year = metadata_row["year"]

            if pd.notna(year):
                years.append(
                    int(year)
                )

            country = metadata_row["country"]

            if (
                pd.notna(country)
                and str(country).strip()
                not in ["", "-", "NA"]
            ):
                countries.append(
                    str(country).strip()
                )

        # Original R script drops sequences without year before
        # calculating the range.
        if len(years) == 0:
            continue

        year_first = min(years)
        year_last = max(years)

        year_span = (
            year_last - year_first
        )

        # additions3.1.R:
        # (year_last - year_first) < 5
        if year_span >= max_year_span:
            continue

        result = row.copy()

        result["country"] = ",".join(
            sorted(set(countries))
        )

        result["year_first"] = (
            year_first
        )

        result["year_last"] = (
            year_last
        )

        result["year_span"] = (
            year_span
        )

        result[
            "metadata_year_tip_count"
        ] = len(years)

        rows.append(result)

    if len(rows) == 0:
        return pd.DataFrame(
            columns=list(candidates.columns)
            + [
                "country",
                "year_first",
                "year_last",
                "year_span",
                "metadata_year_tip_count",
            ]
        )

    return pd.DataFrame(rows)


# ------------------------------------------------------------
# Emerging lineage naming
# ------------------------------------------------------------

def assign_emerging_names(candidates):
    """
    Original names:

        parent_E1
        parent_E2
        parent_E3
        ...

    Number independently for each parent lineage.
    """

    df = candidates.copy()

    if len(df) == 0:
        df["emerging_lineage"] = pd.Series(
            dtype=str
        )

        return df

    # Deterministic ordering.
    sort_columns = [
        "parent_lineage",
    ]

    if "year_first" in df.columns:
        sort_columns.append(
            "year_first"
        )

    if "node_id" in df.columns:
        sort_columns.append(
            "node_id"
        )

    df = df.sort_values(
        sort_columns,
        kind="mergesort",
    ).reset_index(drop=True)

    counters = defaultdict(int)

    names = []

    for _, row in df.iterrows():

        parent = row[
            "parent_lineage"
        ]

        counters[parent] += 1

        names.append(
            f"{parent}_E{counters[parent]}"
        )

    df["emerging_lineage"] = names

    return df


# ------------------------------------------------------------
# Main workflow
# ------------------------------------------------------------

def run_emerging_lineage_detection(args):

    # --------------------------------------------------------
    # Read tree
    # --------------------------------------------------------

    tree = Phylo.read(
        args.tree,
        "newick",
    )

    # Must match AssignNodeDetails.py.
    tree.ladderize(reverse=False)

    (
        clade_to_node_id,
        node_id_to_clade,
    ) = make_internal_node_maps(
        tree,
        ancestral_prefix=args.ancestral_prefix,
        ancestral_digits=args.ancestral_digits,
        ancestral_index_base=args.ancestral_index_base,
        internal_order=args.internal_order,
    )

    # --------------------------------------------------------
    # Read raw NodeAssigned debug output
    # --------------------------------------------------------

    node_df = read_table(
        args.node_debug
    )

    required_node_columns = {
        "node_id",
        "bootstrap",
        "descendant_tip_labels",
    }

    missing = required_node_columns - set(
        node_df.columns
    )

    if missing:
        raise ValueError(
            "Node debug file is missing columns: "
            + ", ".join(sorted(missing))
        )

    # --------------------------------------------------------
    # Read established lineage assignments
    # --------------------------------------------------------

    tip_lineages = read_tip_lineages(
        args.tip_lineages
    )

    (
        tip_to_lineage,
        lineage_to_tips,
    ) = build_lineage_maps(
        tip_lineages
    )

    # --------------------------------------------------------
    # Read metadata
    # --------------------------------------------------------

    metadata = read_metadata(
        args.metadata,
        args.id_column,
        args.year_column,
        args.country_column,
    )

    # --------------------------------------------------------
    # 1. Bootstrap + 5-9 tips
    # --------------------------------------------------------

    candidates = initial_candidate_filter(
        node_df,
        min_bootstrap=args.min_bootstrap,
        min_tips=args.min_tips,
        max_tips=args.max_tips,
        sample_pattern=args.sample_pattern,
    )

    print(
        "After bootstrap/tip-count filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 2. Candidate must belong to one parent lineage
    # --------------------------------------------------------

    candidates = assign_parent_lineage(
        candidates,
        tip_to_lineage,
        lineage_to_tips,
        tree,
        node_id_to_clade,
        args.min_parent_lineage_size,
    )

    print(
        "After parent-lineage filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 3. Difference from ancestor
    # --------------------------------------------------------

    candidates = (
        filter_shared_ancestral_difference(
            candidates
        )
    )

    print(
        "After ancestral-difference filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 4. Remove overlapping candidates
    # --------------------------------------------------------

    candidates = (
        remove_overlapping_candidates(
            candidates,
            node_id_to_clade,
        )
    )

    print(
        "After overlap filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 5. Significant diversity
    # --------------------------------------------------------

    candidates = (
        filter_significant_diversity(
            candidates,
            tree,
            node_id_to_clade,
            lineage_to_tips,
        )
    )

    print(
        "After 95th-percentile distance filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 6. Metadata / year span
    # --------------------------------------------------------

    candidates = (
        add_metadata_information(
            candidates,
            metadata,
            args.max_year_span,
        )
    )

    print(
        "After temporal filter:",
        len(candidates),
    )

    # --------------------------------------------------------
    # 7. Emerging lineage naming
    # --------------------------------------------------------

    emerging = assign_emerging_names(
        candidates
    )

    # --------------------------------------------------------
    # Output
    # --------------------------------------------------------

    preferred_columns = [
        "node_id",
        "emerging_lineage",
        "parent_lineage",
        "tip_count",
        "bootstrap_numeric",
        "maddog_diff_count_numeric",
        "parent_branch_distance",
        "lineage_patristic_95",
        "country",
        "year_first",
        "year_last",
        "year_span",
        "descendant_tip_labels",
    ]

    output_columns = [
        column
        for column in preferred_columns
        if column in emerging.columns
    ]

    extra_columns = [
        column
        for column in emerging.columns
        if column not in output_columns
    ]

    emerging = emerging[
        output_columns
        + extra_columns
    ]

    output = Path(args.output)

    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    emerging.to_csv(
        output,
        sep="\t",
        index=False,
        na_rep="NA",
    )

    print()
    print(
        f"Wrote emerging lineages: {output}"
    )
    print(
        f"Number of emerging lineages: "
        f"{len(emerging)}"
    )


# ------------------------------------------------------------
# CLI
# ------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Identify MADDOG emerging/undersampled "
            "lineages using the additions3.1.R criteria."
        )
    )

    parser.add_argument(
        "--tree",
        required=True,
        help="Rooted Newick tree used by MADDOG-V2.",
    )

    parser.add_argument(
        "--node_debug",
        "--node-debug",
        required=True,
        help=(
            "Raw *_debug.tsv generated by "
            "maddog-assign-nodes."
        ),
    )

    parser.add_argument(
        "--tip_lineages",
        "--tip-lineages",
        required=True,
        help=(
            "*.tip_lineage_assignments.tsv generated "
            "by maddog-lineage-assignment."
        ),
    )

    parser.add_argument(
        "--metadata",
        required=True,
        help="Metadata TSV/CSV.",
    )

    parser.add_argument(
        "--output",
        default="emerging_lineages.tsv",
        help=(
            "Output TSV. Default: "
            "emerging_lineages.tsv"
        ),
    )

    # Original additions3.1.R defaults

    parser.add_argument(
        "--min_bootstrap",
        "--min-bootstrap",
        type=float,
        default=70.0,
        help="Minimum bootstrap. Default: 70",
    )

    parser.add_argument(
        "--min_tips",
        "--min-tips",
        type=int,
        default=5,
        help="Minimum candidate tips. Default: 5",
    )

    parser.add_argument(
        "--max_tips",
        "--max-tips",
        type=int,
        default=9,
        help="Maximum candidate tips. Default: 9",
    )

    parser.add_argument(
        "--min_parent_lineage_size",
        "--min-parent-lineage-size",
        type=int,
        default=5,
        help=(
            "Minimum size of established parent "
            "lineage. Default: 5"
        ),
    )

    parser.add_argument(
        "--max_year_span",
        "--max-year-span",
        type=int,
        default=5,
        help=(
            "Require year_last - year_first < this "
            "value. Default: 5"
        ),
    )

    parser.add_argument(
        "--sample_pattern",
        "--sample-pattern",
        default=None,
        help=(
            "Regex removed from tip IDs to get a sample ID, so "
            "replicates count once in --min_tips/--max_tips. "
            "Default: count every tip (original MADDOG)."
        ),
    )

    # Metadata columns

    parser.add_argument(
        "--id_column",
        "--id-column",
        default="ID",
        help="Metadata sequence ID column. Default: ID",
    )

    parser.add_argument(
        "--year_column",
        "--year-column",
        default="year",
        help="Metadata year column. Default: year",
    )

    parser.add_argument(
        "--country_column",
        "--country-column",
        default="country",
        help=(
            "Metadata country column. "
            "Default: country"
        ),
    )

    # NODE_* mapping must stay identical to MADDOG-V2

    parser.add_argument(
        "--ancestral_prefix",
        "--ancestral-prefix",
        default="NODE_",
    )

    parser.add_argument(
        "--ancestral_digits",
        "--ancestral-digits",
        type=int,
        default=7,
    )

    parser.add_argument(
        "--ancestral_index_base",
        "--ancestral-index-base",
        type=int,
        default=0,
    )

    parser.add_argument(
        "--internal_order",
        "--internal-order",
        choices=[
            "preorder",
            "postorder",
            "level",
        ],
        default="preorder",
    )

    args = parser.parse_args()

    run_emerging_lineage_detection(
        args
    )


if __name__ == "__main__":
    main()