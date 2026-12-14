#plot_tree.py
#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from Bio import Phylo, SeqIO
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

try:
    from maddog.scripts.deep_recursion import run_with_deep_recursion
    from maddog.scripts.LineageAssignment import clade_lineage
except ImportError:  # run directly as a script path
    from deep_recursion import run_with_deep_recursion
    from LineageAssignment import clade_lineage


# Categorical slots in fixed order; lineages past the last slot fold to OTHER.
PALETTE = [
    "#2a78d6", "#eb6834", "#1baf7a", "#eda100",
    "#e87ba4", "#008300", "#4a3aa7", "#e34948",
    "#00a0b0", "#8c5a2b",
]
OTHER = "#6f6e69"          # query lineages beyond the palette
BACKGROUND = "#b9b8b3"     # branches outside query lineages
GROUP_FILL = "#e4e3df"
SURFACE = "#fcfcfb"
TEXT_PRIMARY = "#0b0b0b"
TEXT_SECONDARY = "#52514e"
TEXT_MUTED = "#8a8984"

UNASSIGNED = "Unassigned"
FASTA_SUFFIXES = {".fa", ".fasta", ".fas", ".fna"}

# Axes fractions: the tree is drawn in the left TREE_FRACTION, query lineages
# are listed in an aligned column starting at LINEAGE_COLUMN.
TREE_FRACTION = 0.62
LINEAGE_COLUMN = 0.86


def read_table(path):
    path = Path(path)
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    return pd.read_csv(path, sep=sep, dtype=str).fillna("")


def read_query_ids(path):
    path = Path(path)
    if path.suffix.lower() in FASTA_SUFFIXES:
        return {record.id for record in SeqIO.parse(path, "fasta")}
    return set(read_table(path)["sequence_id"])


class TreePlotter:

    def __init__(self, args):
        self.args = args
        self.tree = Phylo.read(args.tree, "newick")
        self.queries = read_query_ids(args.queries)

        assignments = read_table(args.assignments)
        self.tip_lineage = dict(zip(assignments["sequence_id"], assignments["lineage"]))

        self.terminals = {}
        self.tips_of = {}
        for clade in self.tree.find_clades(order="postorder"):
            if clade.is_terminal():
                self.tips_of[clade] = frozenset([clade.name])
            else:
                self.tips_of[clade] = frozenset().union(
                    *(self.tips_of[child] for child in clade.clades)
                )

        self.has_query = {
            clade: bool(tips & self.queries) for clade, tips in self.tips_of.items()
        }

        self.lineage_at = self.map_lineage_nodes(read_table(args.node_assignment))
        self.colors = self.assign_colors()

    # -----------------------------------------------------------
    # Inputs ----------------------------------------------------
    # -----------------------------------------------------------

    def map_lineage_nodes(self, nodes):
        """Clade -> lineage, matched by descendant tip set (independent of node numbering)."""
        clade_by_tips = {tips: clade for clade, tips in self.tips_of.items()}
        lineage_at = {}

        for _, row in nodes.iterrows():
            tips = frozenset(t for t in row["descendant_tip_labels"].split(",") if t)
            clade = clade_by_tips.get(tips)
            if clade is not None and row["lineage"]:
                lineage_at[clade] = row["lineage"]

        return lineage_at

    def assign_colors(self):
        """Fixed slots for the query lineages with the most queries; the rest fold to OTHER."""
        counts = Counter(
            self.tip_lineage.get(q, UNASSIGNED)
            for q in self.queries
            if q in self.tip_lineage
        )
        counts.pop(UNASSIGNED, None)
        ranked = sorted(counts, key=lambda lineage: (-counts[lineage], lineage))

        self.query_lineage_counts = counts
        return {lineage: PALETTE[i] for i, lineage in enumerate(ranked[: len(PALETTE)])}

    def display(self, lineage):
        """Lineage name as drawn: prefixed with the sub-clade when --clade is given."""
        return clade_lineage(self.args.clade, lineage)

    def lineage_color(self, lineage):
        if lineage in self.colors:
            return self.colors[lineage]
        if lineage in self.query_lineage_counts:
            return OTHER
        return BACKGROUND

    # -----------------------------------------------------------
    # Layout ----------------------------------------------------
    # -----------------------------------------------------------

    def _noun(self):
        """Plural name for the highlighted set; "queries" unless the caller renames it."""
        return getattr(self.args, "highlight_plural", "queries")

    def _noun_sing(self):
        noun = self._noun()
        return "query" if noun == "queries" else noun

    def collapsed(self, clade):
        return not clade.is_terminal() and not self.has_query[clade]

    def group_label(self, clade):
        tips = self.tips_of[clade]
        counts = Counter(self.tip_lineage.get(tip, UNASSIGNED) for tip in tips)
        names = [self.display(lineage) for lineage, _ in counts.most_common()]
        shown = ", ".join(names[:3]) + (f" +{len(names) - 3}" if len(names) > 3 else "")
        return f"{shown}  ·  {len(tips)} seqs"

    def layout(self):
        """Assign x (root distance) and y (row) to every visible clade."""
        self.x = {}
        self.y = {}
        self.rows = []
        row = [0.0]

        def place(clade, depth):
            self.x[clade] = depth
            if clade.is_terminal() or self.collapsed(clade):
                height = 1.0 if clade.is_terminal() else 1.6
                self.y[clade] = row[0] + height / 2
                row[0] += height
                self.rows.append(clade)
                return
            for child in clade.clades:
                place(child, depth + (child.branch_length or 0.0))
            self.y[clade] = (self.y[clade.clades[0]] + self.y[clade.clades[-1]]) / 2

        place(self.tree.root, 0.0)
        self.total_rows = row[0]

    def subtree_depth(self, clade):
        return max(
            (self.tree.distance(clade, tip) for tip in clade.get_terminals()),
            default=0.0,
        )

    def x_window(self):
        """
        Horizontal range to draw: from just before the query MRCA to the
        furthest visible tip. Long branches towards the root are cut off, so
        they do not squeeze the query clades into a corner.
        """
        query_tips = [tip for tip in self.tree.get_terminals() if tip.name in self.queries]
        mrca = self.tree.common_ancestor(query_tips) if query_tips else self.tree.root
        start = self.x[mrca]
        end = max(self.x[clade] for clade in self.rows)
        span = max(end - start, 1e-9)

        return start - span * 0.04, span

    # -----------------------------------------------------------
    # Drawing ---------------------------------------------------
    # -----------------------------------------------------------

    def draw(self):
        self.layout()

        x_start, span = self.x_window()
        self.span = span
        self.triangle_max = span * 0.12
        # Tree takes the left of the axes; names follow each tip, and the
        # lineage of each query sits in an aligned column on the right.
        x_end = x_start + (span * 1.17) / TREE_FRACTION

        height = max(6.0, self.total_rows * 0.17 + 1.5)
        fig, ax = plt.subplots(figsize=(self.args.width, height))
        fig.patch.set_facecolor(SURFACE)
        ax.set_facecolor(SURFACE)
        column = ax.get_yaxis_transform()   # x in axes fraction, y in data

        label_dx = span * 0.01

        def draw_clade(clade, lineage):
            lineage = self.lineage_at.get(clade, lineage)
            color = self.lineage_color(lineage)
            x, y = self.x[clade], self.y[clade]

            if clade.is_terminal() or self.collapsed(clade):
                # Tips and groups branching off before the query MRCA are
                # pinned to the left edge so they stay readable.
                x = max(x, x_start)

            if clade.is_terminal():
                if clade.name in self.queries:
                    tip_lineage = self.tip_lineage.get(clade.name, UNASSIGNED)
                    tip_color = self.lineage_color(tip_lineage)
                    ax.plot(x, y, "o", ms=4.5, color=tip_color, mec=SURFACE, mew=0.8, zorder=4)
                    ax.text(x + label_dx, y, clade.name, fontsize=6.5, color=TEXT_PRIMARY,
                            va="center", ha="left", clip_on=True)
                    ax.text(LINEAGE_COLUMN, y, self.display(tip_lineage), fontsize=6.5,
                            color=TEXT_SECONDARY,
                            va="center", ha="left", transform=column)
                else:
                    ax.plot(x, y, "o", ms=2.5, color=BACKGROUND, zorder=3)
                    ax.text(x + label_dx, y, f"{clade.name}  ·  "
                            f"{self.display(self.tip_lineage.get(clade.name, UNASSIGNED))}",
                            fontsize=5.5, color=TEXT_MUTED, va="center", ha="left", clip_on=True)
                return

            if self.collapsed(clade):
                depth = min(max(self.subtree_depth(clade), span * 0.02), self.triangle_max)
                half = 0.55
                ax.add_patch(Polygon(
                    [(x, y), (x + depth, y - half), (x + depth, y + half)],
                    closed=True, facecolor=GROUP_FILL, edgecolor=BACKGROUND,
                    linewidth=0.6, zorder=2,
                ))
                ax.text(x + depth + label_dx, y, self.group_label(clade), fontsize=5.5,
                        color=TEXT_MUTED, va="center", ha="left", clip_on=True)
                return

            ys = [self.y[child] for child in clade.clades]
            ax.plot([x, x], [min(ys), max(ys)], color=color, lw=1.0,
                    solid_capstyle="round", zorder=1)

            for child in clade.clades:
                child_lineage = self.lineage_at.get(child, lineage)
                child_color = self.lineage_color(child_lineage)
                ax.plot([x, self.x[child]], [self.y[child], self.y[child]],
                        color=child_color, lw=1.6 if self.has_query[child] else 1.0,
                        solid_capstyle="round", zorder=1)

                # Name only the lineages that hold queries; the rest stay quiet.
                if child in self.lineage_at and self.has_query[child]:
                    self.draw_lineage_node(ax, child, child_color)

                draw_clade(child, lineage)

        draw_clade(self.tree.root, "")

        ax.set_ylim(self.total_rows + 2.0, -1.0)
        ax.set_xlim(x_start, x_end)
        ax.axis("off")

        ax.text(LINEAGE_COLUMN, -0.8, "Lineage", fontsize=7, fontweight="bold",
                color=TEXT_PRIMARY, va="center", ha="left", transform=column)
        ax.text(0.0, -0.8, "Root branch truncated at the MRCA of the highlighted set", fontsize=6,
                color=TEXT_MUTED, va="center", ha="left", transform=column)

        self.draw_scale_bar(ax, x_start, span)
        self.draw_legend(ax)

        ax.set_title(self.args.title, loc="left", fontsize=11, color=TEXT_PRIMARY, pad=14)

        output = Path(self.args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        written = []
        for fmt in self.args.formats:
            path = output.with_suffix(f".{fmt}")
            fig.savefig(path, dpi=self.args.dpi, facecolor=SURFACE, bbox_inches="tight")
            written.append(path)
        plt.close(fig)

        return written

    def draw_lineage_node(self, ax, clade, color):
        x, y = self.x[clade], self.y[clade]
        lineage = self.display(self.lineage_at[clade])
        ax.plot(x, y, "o", ms=6, color=color, mec=SURFACE, mew=1.0, zorder=5)
        ax.text(x, y + 0.9, lineage, fontsize=7, fontweight="bold",
                color=TEXT_PRIMARY, ha="right", va="top", zorder=6, clip_on=True)

    def draw_scale_bar(self, ax, x_start, span):
        length = 10 ** math.floor(math.log10(span * 0.2))
        x = x_start + span * 0.02
        y = self.total_rows + 1.4
        ax.plot([x, x + length], [y, y], color=TEXT_SECONDARY, lw=1.2)
        ax.text(x + length / 2, y - 0.3, f"{length:g} subs/site", fontsize=6.5,
                color=TEXT_SECONDARY, ha="center", va="bottom")

    def draw_legend(self, ax):
        handles = [
            Line2D([0], [0], marker="o", color=color, lw=2, ms=5,
                   label=f"{self.display(lineage)} ({self.query_lineage_counts[lineage]})")
            for lineage, color in self.colors.items()
        ]
        folded = len(self.query_lineage_counts) - len(self.colors)
        if folded > 0:
            handles.append(Line2D([0], [0], marker="o", color=OTHER, lw=2, ms=5,
                                  label=f"Other lineages ({folded})"))
        handles.append(Line2D([0], [0], color=BACKGROUND, lw=2,
                              label=f"Branches without {self._noun()}"))
        handles.append(Patch(facecolor=GROUP_FILL, edgecolor=BACKGROUND,
                             label="Collapsed group"))
        ax.legend(handles=handles, title="Lineage (n sequences)",
                  loc="upper left", bbox_to_anchor=(1.01, 1.0),
                  fontsize=7, title_fontsize=7.5, frameon=False, labelcolor=TEXT_PRIMARY,
                  alignment="left")


def _main():
    parser = argparse.ArgumentParser(
        description=(
            "Plot a lineage tree highlighting query samples, with reference-only "
            "subtrees collapsed."
        )
    )
    parser.add_argument("--tree", required=True, help="Rooted tree used for lineage assignment.")
    parser.add_argument("--assignments", required=True,
                        help="*.tip_lineage_assignments.tsv from maddog-lineage-assignment.")
    parser.add_argument("--node_assignment", required=True,
                        help="NodesAssigned.tsv from maddog-assign-nodes.")
    parser.add_argument("--queries", required=True,
                        help="clade_annotation.tsv (sequence_id column) or the query FASTA.")
    parser.add_argument("--output", required=True,
                        help="Output path prefix; one file per --formats entry is written.")
    parser.add_argument("--formats", nargs="+", default=["pdf", "png"],
                        help="Output formats. Default: pdf png")
    parser.add_argument("--highlight_plural", default="queries",
                        help="Plural noun for the highlighted sequence set, used in the "
                             "legend and annotations (e.g. 'sequences in new lineages').")
    parser.add_argument("--clade", default="",
                        help="Sub-clade name, e.g. SEA4. Prefixes lineage labels (SEA4_A1.1).")
    parser.add_argument("--title", default="Query lineage assignments",
                        help="Plot title.")
    parser.add_argument("--width", type=float, default=11.0, help="Figure width in inches. Default: 11")
    parser.add_argument("--dpi", type=int, default=200, help="PNG resolution. Default: 200")

    args = parser.parse_args()

    written = TreePlotter(args).draw()
    for path in written:
        print(f"Wrote {path}")

    return 0


def main():
    return run_with_deep_recursion(_main)


if __name__ == "__main__":
    raise SystemExit(main())
