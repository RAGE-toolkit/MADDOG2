#plot_new_lineages_html.py
"""Per-subclade interactive trees that highlight the newly designated lineages.

For each subclade that has a reference registry, this renders one HTML tree in
which the sequences carrying a designated lineage are drawn expanded and
colour-coded, while every subtree holding none of them starts collapsed into a
grey triangle labelled with the subclade name and sequence count. Clicking a
triangle expands it, so the unassigned remainder stays reachable without
cluttering the opening view.

It is a thin driver: it derives the highlighted set from the registry and then
calls plot_tree_html, so the rendering stays in one place.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

try:
    from maddog.scripts import plot_tree, plot_tree_html
except ImportError:  # run directly as a script path
    import plot_tree
    import plot_tree_html


# Per subclade, the reference_build artefacts plot_tree_html needs.
TREE = "{clade}.rooted.treefile"
TIP_ASSIGNMENTS = "{clade}.tip_lineage_assignments.tsv"
NODE_ASSIGNMENTS = "NodesAssigned.tsv"

UNASSIGNED_VALUES = {"", "unassigned", "none", "na", "-"}

# Plural noun for the highlighted set, shown in headers, legends and tooltips.
HIGHLIGHT_NOUN = "new-lineage sequences"


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def designated_ids(tip_assignments):
    """Sequence IDs that received a lineage, i.e. the 'new lineage' members."""
    ids = []
    for row in read_tsv(tip_assignments):
        lineage = (row.get("lineage") or "").strip()
        if lineage.lower() not in UNASSIGNED_VALUES:
            ids.append(row["sequence_id"])
    return ids


def write_highlight_file(ids, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sequence_id"])
        writer.writerows([[seq_id] for seq_id in ids])
    return path


def run_module(module, argv):
    """Call a sibling script's main() with a temporary argv."""
    saved = sys.argv
    try:
        sys.argv = [module.__name__] + argv
        module.main()
    finally:
        sys.argv = saved


def render_static(tree, tips, nodes, highlight, output_prefix, title, formats, dpi, width):
    """PDF/PNG companions to the HTML, from the same inputs via plot_tree."""
    if not formats:
        return []
    argv = [
        "--tree", str(tree),
        "--assignments", str(tips),
        "--node_assignment", str(nodes),
        "--queries", str(highlight),
        "--title", title,
        "--highlight_plural", HIGHLIGHT_NOUN,
        "--output", str(output_prefix),
        "--formats", *formats,
        "--dpi", str(dpi),
        "--width", str(width),
    ]
    run_module(plot_tree, argv)
    return [Path(f"{output_prefix}.{fmt}") for fmt in formats]


def clade_inputs(build_dir, clade):
    base = Path(build_dir) / clade
    return {
        "tree": base / TREE.format(clade=clade),
        "tips": base / TIP_ASSIGNMENTS.format(clade=clade),
        "nodes": base / NODE_ASSIGNMENTS,
    }


def render_clade(build_dir, clade, outdir, metadata, metadata_columns, title_prefix,
                 formats=(), dpi=200, width=11.0):
    paths = clade_inputs(build_dir, clade)
    missing = [str(p) for p in paths.values() if not p.exists()]
    if missing:
        return {"clade": clade, "status": "missing_inputs", "n_designated": 0,
                "n_lineages": 0, "detail": "; ".join(missing), "output": ""}

    ids = designated_ids(paths["tips"])
    if not ids:
        return {"clade": clade, "status": "no_designated_lineage", "n_designated": 0,
                "n_lineages": 0,
                "detail": "no sequence in this subclade carries a lineage", "output": ""}

    lineages = {row["lineage"].strip() for row in read_tsv(paths["tips"])
                if (row.get("lineage") or "").strip().lower() not in UNASSIGNED_VALUES}

    outdir = Path(outdir)
    highlight = write_highlight_file(ids, outdir / clade / "designated_sequences.tsv")
    output = outdir / clade / f"{clade}_new_lineages.html"

    argv = [
        "--tree", str(paths["tree"]),
        "--assignments", str(paths["tips"]),
        "--node_assignment", str(paths["nodes"]),
        "--queries", str(highlight),
        "--clade", clade,
        "--group_label_clade",
        "--highlight_plural", HIGHLIGHT_NOUN,
        "--title", f"{title_prefix}{clade} - newly designated lineages",
        "--output", str(output),
    ]
    if metadata:
        argv += ["--metadata", *metadata]
    if metadata_columns:
        argv += ["--metadata_columns", *metadata_columns]

    run_module(plot_tree_html, argv)

    title = f"{title_prefix}{clade} - newly designated lineages"
    static = render_static(paths["tree"], paths["tips"], paths["nodes"], highlight,
                           outdir / clade / f"{clade}_new_lineages", title,
                           formats, dpi, width)

    return {"clade": clade, "status": "ok", "n_designated": len(ids),
            "n_lineages": len(lineages),
            "detail": ",".join(sorted(lineages)), "output": str(output),
            "static": ",".join(str(p) for p in static)}


def discover_clades(build_dir):
    build_dir = Path(build_dir)
    return sorted(p.name for p in build_dir.iterdir()
                  if p.is_dir() and (p / NODE_ASSIGNMENTS).exists())


# ---------------------------------------------------------------------------
# Full-tree mode
# ---------------------------------------------------------------------------

def qualified(clade, lineage):
    """Lineage names are only unique within a subclade, so scope them."""
    return f"{clade}.{lineage}"


def merge_for_full_tree(build_dir, clades, workdir):
    """Pool the per-subclade designations into one tip table and one node table.

    Lineage labels are prefixed with their subclade, because every subclade
    numbers its lineages from A1 independently; without the prefix five
    unrelated lineages called 'A1' would collapse into one colour.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    tip_rows, node_rows, designated, per_clade = [], [], [], []

    for clade in clades:
        paths = clade_inputs(build_dir, clade)
        if not paths["tips"].exists():
            per_clade.append({"clade": clade, "n_designated": 0, "n_lineages": 0,
                              "status": "missing_inputs"})
            continue

        lineages = set()
        for row in read_tsv(paths["tips"]):
            lineage = (row.get("lineage") or "").strip()
            if lineage.lower() in UNASSIGNED_VALUES:
                # Unassigned tips are labelled with the bare subclade name, so a
                # collapsed triangle reads "A2 · 27 seqs". Designated lineages always
                # carry a dotted suffix (A2.B1), so a bare name is unambiguous.
                tip_rows.append({"sequence_id": row["sequence_id"], "lineage": clade})
                continue
            name = qualified(clade, lineage)
            tip_rows.append({"sequence_id": row["sequence_id"], "lineage": name})
            designated.append(row["sequence_id"])
            lineages.add(name)

        if paths["nodes"].exists():
            for row in read_tsv(paths["nodes"]):
                lineage = (row.get("lineage") or "").strip()
                tips = (row.get("descendant_tip_labels") or "").strip()
                if lineage.lower() in UNASSIGNED_VALUES or not tips:
                    continue
                node_rows.append({"lineage": qualified(clade, lineage),
                                  "descendant_tip_labels": tips})

        per_clade.append({"clade": clade, "n_designated": len(lineages) and
                          sum(1 for r in tip_rows if r["lineage"].startswith(clade + ".")),
                          "n_lineages": len(lineages),
                          "status": "ok" if lineages else "no_designated_lineage"})

    tips_path = workdir / "full_tree.designated_tip_lineages.tsv"
    with open(tips_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sequence_id", "lineage"], delimiter="\t")
        writer.writeheader()
        writer.writerows(tip_rows)

    nodes_path = workdir / "full_tree.designated_nodes.tsv"
    with open(nodes_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["lineage", "descendant_tip_labels"], delimiter="\t")
        writer.writeheader()
        writer.writerows(node_rows)

    highlight = write_highlight_file(designated, workdir / "full_tree.designated_sequences.tsv")
    return tips_path, nodes_path, highlight, designated, per_clade


def render_full_tree(tree, build_dir, clades, outdir, metadata, metadata_columns, title,
                     formats=(), dpi=200, width=11.0):
    outdir = Path(outdir)
    tips_path, nodes_path, highlight, designated, per_clade = merge_for_full_tree(
        build_dir, clades, outdir)

    if not designated:
        return {"status": "no_designated_lineage", "n_designated": 0,
                "output": "", "per_clade": per_clade}

    output = outdir / "full_tree_new_lineages.html"
    argv = [
        "--tree", str(tree),
        "--assignments", str(tips_path),
        "--node_assignment", str(nodes_path),
        "--queries", str(highlight),
        "--highlight_plural", HIGHLIGHT_NOUN,
        "--title", title,
        "--output", str(output),
    ]
    if metadata:
        argv += ["--metadata", *metadata]
    if metadata_columns:
        argv += ["--metadata_columns", *metadata_columns]

    run_module(plot_tree_html, argv)

    static = render_static(tree, tips_path, nodes_path, highlight,
                           outdir / "full_tree_new_lineages", title, formats, dpi, width)

    return {"status": "ok", "n_designated": len(designated),
            "output": str(output), "per_clade": per_clade,
            "static": ",".join(str(p) for p in static)}


def _main():
    parser = argparse.ArgumentParser(
        description="Per-subclade interactive trees highlighting the newly designated "
                    "lineages, with the unassigned remainder collapsed and expandable.")
    parser.add_argument("--reference_build", required=True,
                        help="reference_build directory holding one sub-directory per subclade.")
    parser.add_argument("--outdir", required=True, help="Directory for the HTML output.")
    parser.add_argument("--clades", nargs="*", default=[],
                        help="Subclades to render. Default: every one with a NodesAssigned.tsv.")
    parser.add_argument("--mode", choices=["per-clade", "full", "both"], default="per-clade",
                        help="per-clade: one HTML per subclade. full: a single HTML of the "
                             "whole tree with every new lineage highlighted. both: both.")
    parser.add_argument("--full_tree", default="",
                        help="Rooted whole-tree newick, required by --mode full/both.")
    parser.add_argument("--metadata", nargs="*", default=[],
                        help="Optional metadata tables passed through to plot_tree_html.")
    parser.add_argument("--metadata_columns", nargs="*", default=[],
                        help="Metadata columns to show. Passed through to plot_tree_html.")
    parser.add_argument("--formats", nargs="*", default=["png"],
                        help="Static companion formats written next to each HTML via "
                             "plot_tree (pdf, png). Pass --formats with no value to skip. "
                             "Default: png")
    parser.add_argument("--dpi", type=int, default=200, help="PNG resolution. Default: 200")
    parser.add_argument("--width", type=float, default=11.0,
                        help="Static figure width in inches. Default: 11")
    parser.add_argument("--title_prefix", default="",
                        help="Text placed before the subclade name in each page title.")
    parser.add_argument("--report", default="",
                        help="Optional TSV summarising what was rendered and what was skipped.")
    args = parser.parse_args()

    clades = args.clades or discover_clades(args.reference_build)
    if not clades:
        parser.error(f"No subclade directories found under {args.reference_build}")

    if args.mode in ("full", "both") and not args.full_tree:
        parser.error("--mode full/both needs --full_tree pointing at the rooted whole-tree newick")

    rows = []
    if args.mode in ("per-clade", "both"):
        for clade in clades:
            row = render_clade(args.reference_build, clade, args.outdir,
                               args.metadata, args.metadata_columns, args.title_prefix,
                               args.formats, args.dpi, args.width)
            rows.append(row)
            if row["status"] == "ok":
                print(f"{clade}: {row['n_designated']} sequences in {row['n_lineages']} "
                      f"new lineages -> {row['output']}")
            else:
                print(f"{clade}: skipped ({row['status']}) - {row['detail']}")

    if args.mode in ("full", "both"):
        result = render_full_tree(
            args.full_tree, args.reference_build, clades, args.outdir,
            args.metadata, args.metadata_columns,
            f"{args.title_prefix}whole tree - newly designated lineages",
            args.formats, args.dpi, args.width)
        if result["status"] == "ok":
            total = sum(c["n_lineages"] for c in result["per_clade"])
            print(f"full tree: {result['n_designated']} sequences in {total} new lineages "
                  f"-> {result['output']}")
        else:
            print(f"full tree: skipped ({result['status']})")
        rows.append({"clade": "<full tree>", "status": result["status"],
                     "n_designated": result["n_designated"],
                     "n_lineages": sum(c["n_lineages"] for c in result["per_clade"]),
                     "detail": "lineages prefixed with their subclade",
                     "output": result["output"]})

    if args.report:
        report = Path(args.report)
        report.parent.mkdir(parents=True, exist_ok=True)
        fields = ["clade", "status", "n_designated", "n_lineages", "detail", "output", "static"]
        with open(report, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                    restval="", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        print(f"report -> {report}")

    rendered = sum(1 for r in rows if r["status"] == "ok")
    print(f"{rendered}/{len(rows)} subclades rendered")


def main():
    _main()


if __name__ == "__main__":
    main()
