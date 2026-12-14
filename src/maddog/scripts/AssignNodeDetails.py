#AssignNodeDetails.py
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import pandas as pd
from Bio import Phylo, SeqIO
from argparse import ArgumentParser
from Bio.Phylo.BaseTree import Clade, Tree
try:
    from maddog.scripts.deep_recursion import run_with_deep_recursion
except ImportError:  # run directly as a script path
    from deep_recursion import run_with_deep_recursion

#python src/maddog/scripts/AssignNodeDetails.py --tree tmp/tree/Indian-Sub/Indian-Sub.iqtree.treefile --output maddog_ref_test --ancestral_fasta tmp/tree/Indian-Sub/Indian-Sub.treetime_ancestral/ancestral_sequences.fasta

class NodeAssigner:
    # Characters that carry no base call. A position where either sequence
    # holds one of these reflects sequence coverage, not a substitution.
    MISSING_CHARACTERS = frozenset({"-", "N", "?", ".", "~"})

    def __init__(self, tree, ancestral_fasta, base_dir, ancestral_prefix, ancestral_digits, ancestral_index_base, support_mode, internal_order, no_tip_labels, min_bootstrap, min_tips, min_parent_tip_diff, min_exclusive_tips, ancestral_tree=None, alias_style="sequential", min_parent_mutations=1, difference_rule="maddog", min_coverage=0.0):
        self.tree = tree
        self.ancestral_fasta = ancestral_fasta
        self.base_dir = base_dir
        self.ancestral_prefix = ancestral_prefix
        self.ancestral_digits = ancestral_digits
        self.ancestral_index_base = ancestral_index_base
        self.support_mode = support_mode
        self.internal_order = internal_order
        self.no_tip_labels = no_tip_labels
        self.min_bootstrap = min_bootstrap
        self.min_tips = min_tips
        self.min_parent_tip_diff = min_parent_tip_diff
        self.min_exclusive_tips = min_exclusive_tips
        self.ancestral_tree = ancestral_tree
        self.alias_style = alias_style
        self.min_parent_mutations = min_parent_mutations
        self.difference_rule = difference_rule
        self.min_coverage = min_coverage

    def load_tree(self):
        if not hasattr(self, "_tree_cache"):
            self._tree_cache = Phylo.read(self.tree, "newick")

            # Canonicalise child-clade order before assigning NODE_* IDs.
            # Bio.Phylo ladderize(reverse=False) places smaller clades first,
            # reproducing the traversal used by sea4_test and making NODE IDs,
            # lineage ordering, and output tip ordering deterministic.
            self._tree_cache.ladderize(reverse=False)

        return self._tree_cache

    def _internals_ape(self):
        if not hasattr(self, "_internals_cache"):
            tree = self.load_tree()
            self._internals_cache = tree.get_nonterminals(order="preorder")
        return self._internals_cache

    #def internals(self):
    #    return self._internals_ape()

    def terminals(self):
        return self.load_tree().get_terminals()

    def internals(self):
        return self.load_tree().get_nonterminals(order=self.internal_order)

    def assign_internal_node_names(self):
        internal_nodes = self.internals()

        internal_node_names = {}

        for index, node in enumerate(internal_nodes, start=self.ancestral_index_base):
            node_name = f"{self.ancestral_prefix}{index:0{self.ancestral_digits}d}"
            internal_node_names[node] = node_name

        return internal_node_names

    def get_node_name(self, node, internal_node_names):
        if node.is_terminal():
            return node.name

        return internal_node_names[node]

    def parent_nodes(self):
        tree = self.load_tree()

        parents = {}

        for parent in tree.find_clades(order="level"):
            for child in parent.clades:
                parents[child] = parent

        return parents

    def bootstrap(self, node):
        if node.is_terminal():
            return ""

        raw_value = ""

        if node.confidence is not None:
            raw_value = str(node.confidence)
        elif node.name is not None:
            raw_value = str(node.name)

        if raw_value == "":
            return ""

        values = re.findall(r"\d+(?:\.\d+)?", raw_value)

        if len(values) == 0:
            return ""

        if self.support_mode in ["ufboot", "second"]:
            if len(values) >= 2:
                return float(values[1])
            else:
                return float(values[0])

        if self.support_mode in ["first", "shalrt", "alrt"]:
            return float(values[0])

        return float(values[0])

    def node_table(self):
        tree = self.load_tree()

        ntips = len(tree.get_terminals())

        # NodeInfo/MADDOG-compatible internal-node order
        internal_nodes = tree.get_nonterminals(order="preorder")

        internal_node_names = {}
        internal_node_numbers = {}

        for i0, node in enumerate(internal_nodes):
            internal_pos = i0 + 1
            ape_node = ntips + internal_pos

            ancestral_index = self.ancestral_index_base + i0
            node_name = f"{self.ancestral_prefix}{ancestral_index:0{self.ancestral_digits}d}"

            internal_node_names[node] = node_name
            internal_node_numbers[node] = ape_node

        parents = {}

        for parent in tree.find_clades(order="preorder"):
            for child in parent.clades:
                parents[child] = parent

        rows = []

        for node in tree.find_clades(order="preorder"):

            if node.is_terminal():
                node_id = node.name
                node_type = "terminal"
                numeric_node = pd.NA
                node_key = ""
            else:
                node_id = internal_node_names[node]
                node_type = "internal"
                numeric_node = internal_node_numbers[node]
                node_key = node_id

            parent = parents.get(node)

            if parent is None:
                parent_id = ""
            elif parent.is_terminal():
                parent_id = parent.name
            else:
                parent_id = internal_node_names[parent]

            descendant_tips = [tip.name for tip in node.get_terminals()]
            bootstrap_value = self.bootstrap(node)

            row = {
                "Node": numeric_node,
                "node_id": node_id,
                "NODE_key": node_key,
                "parent_node_id": parent_id,
                "node_type": node_type,
                "bootstrap": bootstrap_value,
                "original_label": node.name,
                "branch_length": node.branch_length,
                "descendant_tip_count": len(descendant_tips),
                "n_tips": len(descendant_tips),
            }

            if self.no_tip_labels:
                row["descendant_tip_labels"] = ""
            else:
                row["descendant_tip_labels"] = ",".join(descendant_tips)

            rows.append(row)

        return pd.DataFrame(rows)


    #### new adds here
    def read_ancestral_fasta(self):
        if self.ancestral_fasta is None:
            return {}

        sequences = {}

        for record in SeqIO.parse(self.ancestral_fasta, "fasta"):
            sequences[record.id] = str(record.seq).upper()

        return sequences


    def read_observed_fasta(self, observed_fasta):
        if observed_fasta is None:
            return {}

        sequences = {}

        for record in SeqIO.parse(observed_fasta, "fasta"):
            seq = str(record.seq).upper()

            sequences[record.id] = seq

            if record.name:
                sequences[record.name] = seq

            if record.description:
                sequences[record.description] = seq

        return sequences


    def resolve_ancestral_tree(self):
        """Use the TreeTime tree given, else annotated_tree.nexus beside the FASTA."""
        if self.ancestral_tree is not None:
            return Path(self.ancestral_tree)

        if self.ancestral_fasta is None:
            return None

        candidate = Path(self.ancestral_fasta).with_name("annotated_tree.nexus")
        return candidate if candidate.exists() else None


    @staticmethod
    def _vertex_keys(tree, tip_index):
        """
        Key every internal node by the tip sets of the subtrees around it.

        The key is independent of rooting and child order, so the same node
        has the same key in the TreeTime tree and in the rerooted tree.
        """
        all_tips = (1 << len(tip_index)) - 1
        masks = {}

        for clade in tree.find_clades(order="postorder"):
            if clade.is_terminal():
                masks[clade] = 1 << tip_index[clade.name]
            else:
                mask = 0
                for child in clade.clades:
                    mask |= masks[child]
                masks[clade] = mask

        keys = {}

        for clade in tree.get_nonterminals():
            parts = [masks[child] for child in clade.clades]
            outside = all_tips ^ masks[clade]
            if outside:
                parts.append(outside)
            keys[clade] = frozenset(parts)

        return keys


    def ancestral_name_map(self):
        """
        Map this tree's internal node IDs to TreeTime's names for the same nodes.

        TreeTime numbers NODE_* in its own (unrooted, unladderized) tree, so the
        preorder IDs of the rerooted tree cannot be looked up directly.
        Returns None when no TreeTime tree is available.
        """
        ancestral_tree_path = self.resolve_ancestral_tree()

        if ancestral_tree_path is None:
            print(
                "WARNING: no TreeTime annotated tree found; matching ancestral "
                "sequences by NODE_* ID, which is only valid if TreeTime ran "
                "on this exact tree."
            )
            return None

        ancestral_tree = Phylo.read(str(ancestral_tree_path), "nexus")
        tree = self.load_tree()

        tip_names = sorted(tip.name for tip in tree.get_terminals())
        ancestral_tip_names = sorted(tip.name for tip in ancestral_tree.get_terminals())

        if tip_names != ancestral_tip_names:
            raise ValueError(
                f"Tips in {ancestral_tree_path} do not match tips in {self.tree}."
            )

        tip_index = {name: i for i, name in enumerate(tip_names)}

        # Bio.Phylo's NEXUS parser stores a node label followed by a
        # [&mutations=...] comment in clade.confidence instead of clade.name.
        ancestral_by_key = {
            key: clade.name or (
                str(clade.confidence) if clade.confidence is not None else None
            )
            for clade, key in self._vertex_keys(ancestral_tree, tip_index).items()
        }

        clade_to_node_id, _ = self._internal_clade_node_maps()
        name_map = {
            clade_to_node_id[clade]: ancestral_by_key.get(key)
            for clade, key in self._vertex_keys(tree, tip_index).items()
        }

        matched = sum(1 for name in name_map.values() if name is not None)
        print(
            f"Matched {matched}/{len(name_map)} internal nodes to TreeTime "
            f"nodes in {ancestral_tree_path}"
        )

        return name_map


    def add_ancestral_sequence(self, df):
        ancestral_sequences = self.read_ancestral_fasta()
        name_map = self.ancestral_name_map() if ancestral_sequences else None

        df = df.copy()

        if name_map is None:
            df["ancestral_sequence"] = df["node_id"].map(ancestral_sequences)
        else:
            # Tips keep their own names; internal nodes use the topology match.
            df["ancestral_sequence"] = df["node_id"].map(
                lambda node_id: ancestral_sequences.get(
                    name_map[node_id] if node_id in name_map else node_id
                )
            )
        df["ancestral_sequence_available"] = df["ancestral_sequence"].notna()

        df["ancestral_sequence_length"] = df["ancestral_sequence"].apply(
            lambda x: len(x) if isinstance(x, str) else pd.NA
        )

        return df


    def count_nt_differences(self, seq1, seq2):
        valid_bases = {"A", "C", "G", "T"}

        differences = 0

        for base1, base2 in zip(str(seq1).upper(), str(seq2).upper()):
            if base1 not in valid_bases:
                continue

            if base2 not in valid_bases:
                continue

            if base1 != base2:
                differences += 1

        return differences


    def ancestor_diff_positions_all(self, ancestral_sequence, descendant_sequences):
        if not isinstance(ancestral_sequence, str):
            return set()

        if len(descendant_sequences) == 0:
            return set()

        diff_positions = {
            i
            for i, (ancestor_base, descendant_base) in enumerate(
                zip(ancestral_sequence, descendant_sequences[0])
            )
            if ancestor_base != descendant_base
        }

        for descendant_sequence in descendant_sequences[1:]:
            current_diff_positions = {
                i
                for i, (ancestor_base, descendant_base) in enumerate(
                    zip(ancestral_sequence, descendant_sequence)
                )
                if ancestor_base != descendant_base
            }

            diff_positions = diff_positions.intersection(current_diff_positions)

        return diff_positions


    def parent_diff_positions(self, node_sequence, parent_sequence):
        """Positions carrying a substitution on the branch from parent to node.

        A lineage-defining mutation is a substitution that arose on the branch
        leading to the node, so the node's reconstructed ancestral sequence is
        compared with its parent's. Gap and ambiguity characters are ignored on
        both sides: a position where either sequence lacks coverage reflects
        sequence length, not a substitution, and must not define a lineage.
        """
        if not isinstance(node_sequence, str):
            return set()

        if not isinstance(parent_sequence, str):
            return set()

        return {
            i
            for i, (node_base, parent_base) in enumerate(
                zip(node_sequence.upper(), parent_sequence.upper())
            )
            if node_base != parent_base
            and node_base not in self.MISSING_CHARACTERS
            and parent_base not in self.MISSING_CHARACTERS
        }


    def add_descendant_difference(self, df, observed_fasta):
        observed_sequences = self.read_observed_fasta(observed_fasta)

        df = df.copy()

        # Ancestral sequence of every node, so each row can reach its parent's.
        ancestral_by_node = {}

        if "node_id" in df.columns and "ancestral_sequence" in df.columns:
            for node_id, node_sequence in zip(
                df["node_id"],
                df["ancestral_sequence"]
            ):
                ancestral_by_node[node_id] = node_sequence

        compared_counts = []
        missing_counts = []
        min_differences = []
        max_differences = []
        maddog_diff_counts = []
        maddog_diff_positions = []
        has_descendant_differences = []
        descendants_with_differences = []
        descendant_diff_counts_legacy = []

        for _, row in df.iterrows():

            ancestral_sequence = row.get("ancestral_sequence", pd.NA)

            descendant_tip_labels = row.get("descendant_tip_labels", "")

            if pd.isna(descendant_tip_labels):
                descendant_tips = []
            else:
                descendant_tips = str(descendant_tip_labels).split(",")

            compared_sequences = []
            differences = []
            descendants_diff_list = []
            missing_count = 0

            for tip_name in descendant_tips:
                observed_sequence = observed_sequences.get(tip_name)

                if observed_sequence is None:
                    missing_count += 1
                    continue

                compared_sequences.append(observed_sequence)

                if isinstance(ancestral_sequence, str):
                    nt_diff = self.count_nt_differences(
                        ancestral_sequence,
                        observed_sequence
                    )
                else:
                    nt_diff = 0

                differences.append(nt_diff)

                if nt_diff > 0:
                    descendants_diff_list.append(f"{tip_name}:{nt_diff}")

            if isinstance(ancestral_sequence, str):
                legacy_diff_positions = self.ancestor_diff_positions_all(
                    ancestral_sequence,
                    compared_sequences
                )
            else:
                legacy_diff_positions = set()

            # Lineage-defining mutations: substitutions on the branch from the
            # parent, with gap-only positions excluded. The older comparison
            # (every descendant differs from this node's own ancestral
            # sequence) is kept alongside for diagnostics only, because on a
            # gappy alignment it is satisfied by terminal gap columns rather
            # than by substitutions.
            parent_node_id = row.get("parent_node_id", pd.NA)

            if parent_node_id is None or parent_node_id == "":
                parent_sequence = None
            elif isinstance(parent_node_id, float) and pd.isna(parent_node_id):
                parent_sequence = None
            else:
                parent_sequence = ancestral_by_node.get(parent_node_id)

            diff_positions = self.parent_diff_positions(
                ancestral_sequence,
                parent_sequence
            )

            descendant_diff_counts_legacy.append(len(legacy_diff_positions))

            diff_positions_1based = sorted([x + 1 for x in diff_positions])

            compared_counts.append(len(compared_sequences))
            missing_counts.append(missing_count)

            if len(differences) > 0:
                min_differences.append(min(differences))
                max_differences.append(max(differences))
            else:
                min_differences.append(pd.NA)
                max_differences.append(pd.NA)

            maddog_diff_counts.append(len(diff_positions))

            if len(diff_positions_1based) > 0:
                maddog_diff_positions.append(",".join(map(str, diff_positions_1based)))
            else:
                maddog_diff_positions.append(pd.NA)

            has_descendant_differences.append(len(diff_positions) > 0)

            if len(descendants_diff_list) > 0:
                descendants_with_differences.append(",".join(descendants_diff_list))
            else:
                descendants_with_differences.append(pd.NA)

        df["n_descendants_compared"] = compared_counts
        df["n_descendants_missing_observed_sequence"] = missing_counts
        df["min_descendant_nt_differences"] = min_differences
        df["max_descendant_nt_differences"] = max_differences
        df["maddog_diff_count"] = maddog_diff_counts
        df["maddog_diff_positions_1based"] = maddog_diff_positions
        df["descendant_diff_count_legacy"] = descendant_diff_counts_legacy
        df["has_descendant_nt_difference"] = has_descendant_differences
        df["descendants_with_difference"] = descendants_with_differences

        return df


    def filter_results(self, df, require_descendant_difference=True):
        result_df = df.copy()

        result_df = result_df[result_df["node_type"] == "internal"].copy()

        result_df = result_df[
            result_df["bootstrap"].notna()
        ].copy()

        result_df = result_df[
            result_df["bootstrap"] >= self.min_bootstrap
        ].copy()

        result_df = result_df[
            result_df["descendant_tip_count"] >= self.min_tips
        ].copy()

        if require_descendant_difference:
            if "has_descendant_nt_difference" in result_df.columns:
                result_df = result_df[
                    result_df["has_descendant_nt_difference"] == True
                ].copy()

        return result_df


    def debug_output_path(self, output):
        output_path = Path(output)

        return output_path.with_name(
            f"{output_path.stem}_debug.tsv"
        )


    def write_table(self, df, output):
        output_path = Path(output)
        output_path.parent.mkdir(parents=True, exist_ok=True)

        if str(output_path).endswith(".csv"):
            df.to_csv(output_path, index=False, na_rep="NA")
        else:
            df.to_csv(output_path, sep="\t", index=False, na_rep="NA")


    def run(self, output, observed_fasta=None, require_descendant_difference=True):
        raw_df = self.node_table()

        raw_df = self.add_ancestral_sequence(raw_df)

        if observed_fasta is not None:
            raw_df = self.add_descendant_difference(raw_df, observed_fasta)

        result_df = raw_df.copy()

        result_df = self.filter_results(
            result_df,
            require_descendant_difference=require_descendant_difference
        )

        debug_output = self.debug_output_path(output)

        self.write_table(result_df, output)
        self.write_table(raw_df, debug_output)

        print(f"Wrote filtered results to: {output}")
        print(f"Wrote raw debug results to: {debug_output}")


    def filter_and_save_debug(
        self,
        df,
        output_path,
        observed_fasta=None,
        require_descendant_difference=True,
        reference_lineages=None,
        reference_lineage_report=None,
        allow_missing_reference_tips=False,
    ):
        raw_df = df.copy()

        # Add ancestral sequence for NODE_* rows
        raw_df = self.add_ancestral_sequence(raw_df)

        # NodeInfo uses the ancestral FASTA dictionary for NODE_* and tip IDs.
        # If observed_fasta is not provided, use ancestral_fasta as the descendant-tip source.
        fasta_for_descendants = observed_fasta or self.ancestral_fasta

        if fasta_for_descendants is not None:
            raw_df = self.add_descendant_difference(raw_df, fasta_for_descendants)

        if "maddog_diff_count" in raw_df.columns:
            raw_df["diff_count"] = raw_df["maddog_diff_count"]
            raw_df["n_diff_ancestor"] = raw_df["maddog_diff_count"]

        debug_path = Path(output_path).with_name(
            f"{Path(output_path).stem}_debug.tsv"
        )

        raw_df.to_csv(debug_path, sep="\t", index=False)

        result_df = raw_df.copy()

        result_df["bootstrap_numeric"] = pd.to_numeric(
            result_df["bootstrap"],
            errors="coerce"
        )

        result_df = result_df[
            result_df["node_type"] == "internal"
        ].copy()

        # Nodes carrying a fixed registry lineage are exempt from every filter
        # below, so a lineage is never dropped or renamed because this tree's
        # support is lower or because a new node took its direct members.
        protected = set()
        if reference_lineages is not None:
            protected = self.reference_mrca_node_ids(
                result_df,
                reference_lineages,
                allow_missing_reference_tips=allow_missing_reference_tips,
            )
        self.protected_node_ids = protected

        # With a registry, every reference sequence already has its lineage,
        # so a new lineage is defined by the query sequences (tips not in the
        # registry) alone: size and exclusive-tip rules count queries only.
        self.query_tips = None
        if reference_lineages is not None:
            reference_ids = set(self.read_reference_lineages(reference_lineages)["ID"])
            self.query_tips = {
                tip.name for tip in self.load_tree().get_terminals()
            } - reference_ids
            result_df["query_tip_count"] = result_df["descendant_tip_labels"].apply(
                lambda labels: len(self._tip_set(labels) & self.query_tips)
            )

        # MADDOG's coverage rule (node_info.r; off in node_info_nolength.R):
        # low-coverage sequences stay in their clades but do not count
        # towards a node's size.
        low_coverage = self.low_coverage_tips(fasta_for_descendants)
        self.low_coverage = low_coverage
        if low_coverage:
            print(
                f"{len(low_coverage)} sequences below {self.min_coverage:.0%} "
                "coverage are not counted towards lineage size."
            )

        def countable(labels):
            tips = self._tip_set(labels) - low_coverage
            if self.query_tips is not None:
                tips &= self.query_tips
            return len(tips)

        result_df["countable_tip_count"] = result_df["descendant_tip_labels"].apply(countable)
        size = result_df["countable_tip_count"]

        def keep(mask):
            return result_df[mask | result_df["node_id"].isin(protected)].copy()

        # A new lineage may only branch off below the registry lineages: a node
        # that contains a registry lineage would insert a new parent above it.
        parent_of = dict(zip(raw_df["node_id"], raw_df["parent_node_id"]))
        wraps_registry = set()
        for node_id in protected:
            parent = parent_of.get(node_id, "")
            while isinstance(parent, str) and parent and parent not in wraps_registry:
                wraps_registry.add(parent)
                parent = parent_of.get(parent, "")
        result_df = keep(~result_df["node_id"].isin(wraps_registry))

        result_df = keep(
            result_df["bootstrap_numeric"].notna()
            & (result_df["bootstrap_numeric"] >= self.min_bootstrap)
        )

        result_df = keep(size.loc[result_df.index] >= self.min_tips)

        # Sequence difference filter.
        #   maddog: as original MADDOG node_info.r, keep nodes where every
        #     descendant differs from the node's ancestral sequence at one or
        #     more positions. Any character counts, including gaps and N.
        #   parent_mutations: a lineage needs at least min_parent_mutations
        #     real A/C/G/T changes from its parent lineage.
        use_parent_mutations = (
            require_descendant_difference
            and self.difference_rule == "parent_mutations"
        )

        if require_descendant_difference and not use_parent_mutations:
            if "maddog_diff_count" not in result_df.columns:
                raise ValueError(
                    "maddog_diff_count column is missing. "
                    "Provide --ancestral_fasta containing NODE_* and tip sequences, "
                    "or provide --observed_fasta."
                )

            result_df["maddog_diff_count_numeric"] = pd.to_numeric(
                result_df["maddog_diff_count"],
                errors="coerce"
            ).fillna(0)

            result_df = keep(result_df["maddog_diff_count_numeric"] != 0)

        if use_parent_mutations:
            if "ancestral_sequence" not in raw_df.columns:
                raise ValueError(
                    "Ancestral sequences are missing. Provide --ancestral_fasta "
                    "containing NODE_* sequences."
                )

            self.sequence_by_node = {
                node_id: sequence
                for node_id, sequence in zip(raw_df["node_id"], raw_df["ancestral_sequence"])
                if isinstance(sequence, str)
            }
            root_ids = raw_df.loc[
                raw_df["parent_node_id"].fillna("").astype(str) == "", "node_id"
            ]
            self.root_sequence = (
                self.sequence_by_node.get(root_ids.iloc[0]) if len(root_ids) else None
            )

            result_df = self.remove_nodes_without_parent_mutations(result_df)

        # overlap handling
        result_df = self.add_overlap_information(result_df)

        overlap_debug_path = Path(output_path).with_name(
            f"{Path(output_path).stem}_overlap_debug.tsv"
        )
        result_df.to_csv(overlap_debug_path, sep="\t", index=False)

        # MADDOG-like step:
        # assign tips to the lowest/deepest qualifying node,
        # then remove nodes with fewer than 2 uniquely assigned tips.
        result_df = self.remove_nodes_with_few_exclusive_tips(
        result_df,
        min_exclusive_tips=self.min_exclusive_tips
        )

        exclusive_debug_path = Path(output_path).with_name(
            f"{Path(output_path).stem}_exclusive_tip_debug.tsv"
        )
        result_df.to_csv(exclusive_debug_path, sep="\t", index=False)

        # Now remove near-identical parent-child overlaps, using your existing logic.
        result_df = self.remove_nearly_identical_overlaps(result_df)

        # Recompute overlap/parent columns after removing near-identical child nodes.
        result_df = self.add_overlap_information(result_df)

        # Removing nodes changes which lineage is each node's parent, so check
        # the mutation rule again against the final parents.
        if use_parent_mutations:
            result_df = self.remove_nodes_without_parent_mutations(result_df)

        # Recompute final exclusive tip counts after parent-child filtering.
        result_df = self.add_exclusive_tip_assignment(result_df)

        result_df = self.assign_hierarchical_lineages(
            result_df,
            reference_lineages=reference_lineages,
            reference_lineage_report=reference_lineage_report,
            allow_missing_reference_tips=allow_missing_reference_tips,
        )

        result_df = result_df.drop(
            columns=["bootstrap_numeric", "maddog_diff_count_numeric"],
            errors="ignore"
        )

        return result_df
    

    # -----------------------------------------------------------
    # Dealing with overlaps -------------------------------------
    # -----------------------------------------------------------

    def _tip_set(self, value):
        if pd.isna(value) or str(value).strip() == "":
            return set()

        return set(
            tip.strip()
            for tip in str(value).split(",")
            if tip.strip()
        )


    def add_overlap_information(self, df):
        """
        NodeInfo-like overlap logic.

        overlaps = number of selected internal descendant nodes.
        direct_parent_overlap_node = closest selected ancestral internal node.
        parent_child_tip_difference = parent n_tips - child n_tips.
        """

        df = df.copy()

        internal_df = df[df["node_type"] == "internal"].copy()

        if "Node" not in internal_df.columns:
            raise ValueError(
                "Node column is missing. Update node_table() to add numeric Node values."
            )

        internal_df["Node_numeric"] = pd.to_numeric(
            internal_df["Node"],
            errors="coerce"
        )

        internal_df = internal_df[
            internal_df["Node_numeric"].notna()
        ].copy()

        internal_df["Node_numeric"] = internal_df["Node_numeric"].astype(int)

        selected_nodes = set(internal_df["Node_numeric"].tolist())

        node_to_id = dict(
            zip(
                internal_df["Node_numeric"],
                internal_df["node_id"]
            )
        )

        node_to_tip_count = dict(
            zip(
                internal_df["Node_numeric"],
                internal_df["descendant_tip_count"]
            )
        )

        overlap_child_count = {}
        overlapping_child_nodes = {}
        overlapping_child_numeric_nodes = {}
        direct_parent_overlap_node = {}
        direct_parent_overlap_numeric_node = {}
        parent_child_tip_difference = {}

        for node_number in selected_nodes:

            descendants = self._internal_descendants_ape(
                node_number,
                include_self=False
            )

            selected_descendants = [
                x for x in descendants
                if x in selected_nodes
            ]

            overlap_child_count[node_number] = len(selected_descendants)

            overlapping_child_numeric_nodes[node_number] = ",".join(
                str(x) for x in selected_descendants
            )

            overlapping_child_nodes[node_number] = ",".join(
                node_to_id.get(x, str(x))
                for x in selected_descendants
            )

            closest_parent = ""

            for ancestor in self._internal_ancestors_ape(node_number):
                if ancestor in selected_nodes:
                    closest_parent = ancestor
                    break

            if closest_parent == "":
                direct_parent_overlap_numeric_node[node_number] = pd.NA
                direct_parent_overlap_node[node_number] = ""
                parent_child_tip_difference[node_number] = pd.NA
            else:
                direct_parent_overlap_numeric_node[node_number] = closest_parent
                direct_parent_overlap_node[node_number] = node_to_id.get(
                    closest_parent,
                    str(closest_parent)
                )

                parent_tips = int(node_to_tip_count[closest_parent])
                child_tips = int(node_to_tip_count[node_number])

                parent_child_tip_difference[node_number] = parent_tips - child_tips

        df["Node_numeric"] = pd.to_numeric(df["Node"], errors="coerce")

        df["overlaps"] = df["Node_numeric"].map(overlap_child_count).fillna(0).astype(int)
        df["overlap_child_count"] = df["overlaps"]

        df["overlapping_child_nodes"] = df["Node_numeric"].map(
            overlapping_child_nodes
        ).fillna("")

        df["overlapping_child_numeric_nodes"] = df["Node_numeric"].map(
            overlapping_child_numeric_nodes
        ).fillna("")

        df["direct_parent_overlap_node"] = df["Node_numeric"].map(
            direct_parent_overlap_node
        ).fillna("")

        df["direct_parent_overlap_numeric_node"] = df["Node_numeric"].map(
            direct_parent_overlap_numeric_node
        )

        df["parent_child_tip_difference"] = df["Node_numeric"].map(
            parent_child_tip_difference
        )

        df = df.drop(columns=["Node_numeric"], errors="ignore")

        return df


    def low_coverage_tips(self, fasta):
        """
        Sequences whose N and gap content exceeds (1 - min_coverage) of the
        alignment length, as MADDOG node_info.r (95% coverage by default).
        """
        if not self.min_coverage or fasta is None:
            return set()

        low = set()
        tree_tips = {tip.name for tip in self.load_tree().get_terminals()}

        for record in SeqIO.parse(fasta, "fasta"):
            if record.id not in tree_tips:
                continue
            seq = str(record.seq).upper()
            missing = seq.count("N") + seq.count("-")
            if len(seq) - missing < len(seq) * self.min_coverage:
                low.add(record.id)

        return low


    @staticmethod
    def count_real_mutations(seq1, seq2):
        """A/C/G/T differences only; gaps, N and ambiguity codes are ignored."""
        valid = {"A", "C", "G", "T"}
        return sum(
            1 for a, b in zip(seq1, seq2)
            if a != b and a in valid and b in valid
        )


    def remove_nodes_without_parent_mutations(self, df):
        """
        Iteratively remove candidate nodes whose ancestral sequence has fewer
        than min_parent_mutations real A/C/G/T differences from the closest
        candidate ancestor (or the tree root for top-level candidates).

        Such a node is not genetically distinct from its parent lineage. Nodes
        without a reconstructed sequence to compare are kept. Registry lineage
        nodes are always kept.
        """
        result_df = df.copy()
        protected = getattr(self, "protected_node_ids", set())

        while not result_df.empty:
            result_df = self.add_overlap_information(result_df)
            counts = []

            for _, row in result_df.iterrows():
                own = self.sequence_by_node.get(row["node_id"])
                parent_id = row.get("direct_parent_overlap_node", "")
                parent = (
                    self.sequence_by_node.get(parent_id) if parent_id
                    else self.root_sequence
                )
                if own is None or parent is None:
                    counts.append(pd.NA)
                else:
                    counts.append(self.count_real_mutations(parent, own))

            result_df["parent_lineage_mutations"] = counts

            too_few = (
                result_df["parent_lineage_mutations"].notna()
                & (result_df["parent_lineage_mutations"].fillna(0) < self.min_parent_mutations)
                & ~result_df["node_id"].isin(protected)
            )

            if not too_few.any():
                return result_df

            result_df = result_df.loc[~too_few].copy()

        return result_df


    def remove_nearly_identical_overlaps(self, df):
        """
        Removes nested child nodes that are too similar to their parent.

        Example:
            Parent = 291 tips
            Child  = 290 tips
            Difference = 1

        If min_parent_tip_diff = 5, this child is removed.
        """

        df = df.copy()

        if "parent_child_tip_difference" not in df.columns:
            df = self.add_overlap_information(df)

        keep_rows = []

        for _, row in df.iterrows():
            node_type = row.get("node_type", "")

            if node_type != "internal":
                keep_rows.append(True)
                continue

            parent_node = row.get("direct_parent_overlap_node", "")
            tip_diff = row.get("parent_child_tip_difference", pd.NA)

            # No overlapping parent, or a fixed registry lineage: keep it
            if (
                parent_node == ""
                or pd.isna(tip_diff)
                or row["node_id"] in getattr(self, "protected_node_ids", set())
            ):
                keep_rows.append(True)
                continue

            # Child is meaningfully different from parent
            if int(tip_diff) >= self.min_parent_tip_diff:
                keep_rows.append(True)
            else:
                keep_rows.append(False)

        # .loc, not df[...]: an empty list would select zero columns.
        return df.loc[keep_rows].copy()


    @staticmethod
    def _dotted_parent(lineage):
        return lineage.rsplit(".", 1)[0] if "." in lineage else ""


    @classmethod
    def read_reference_parents(cls, reference_df):
        """
        Map every registry lineage to its parent lineage ("" for top level).

        Uses the optional Parent column, which is required to place aliased
        lineages (e.g. B1 under A1.1.1); otherwise falls back to the dotted
        prefix (A1.1 -> A1).
        """
        parents = {}

        for lineage, parent in zip(reference_df["Lineage"], reference_df["Parent"]):
            parent = parent or cls._dotted_parent(lineage)
            if parents.setdefault(lineage, parent) != parent:
                raise ValueError(
                    f"Fixed lineage {lineage} has conflicting parents in the "
                    f"registry: {parents[lineage]} and {parent}"
                )

        # Parents with no direct members are still lineages in the hierarchy.
        pending = [parent for parent in parents.values() if parent]
        while pending:
            lineage = pending.pop()
            if lineage not in parents:
                parents[lineage] = cls._dotted_parent(lineage)
                if parents[lineage]:
                    pending.append(parents[lineage])

        for lineage in parents:
            seen = set()
            current = lineage
            while current:
                if current in seen:
                    raise ValueError(f"Fixed lineage parents form a cycle at {lineage}")
                seen.add(current)
                current = parents.get(current, "")

        return parents


    @staticmethod
    def read_reference_lineages(path):
        """Read a fixed ID/Lineage lineage registry with an optional Parent column."""
        path = Path(path)

        if path.suffix.lower() == ".csv":
            reference_df = pd.read_csv(path, dtype=str)
        else:
            reference_df = pd.read_csv(path, sep="\t", dtype=str)

        required = {"ID", "Lineage"}
        missing = sorted(required - set(reference_df.columns))

        if missing:
            raise ValueError(
                f"Reference lineage file is missing required columns: {missing}. "
                f"Available columns: {list(reference_df.columns)}"
            )

        if "Parent" not in reference_df.columns:
            reference_df["Parent"] = ""

        reference_df = reference_df[["ID", "Lineage", "Parent"]].copy()
        reference_df["ID"] = reference_df["ID"].fillna("").str.strip()
        reference_df["Lineage"] = reference_df["Lineage"].fillna("").str.strip()
        reference_df["Parent"] = reference_df["Parent"].fillna("").str.strip()
        reference_df = reference_df[
            (reference_df["ID"] != "") & (reference_df["Lineage"] != "")
        ].copy()

        duplicate_ids = reference_df.loc[
            reference_df["ID"].duplicated(keep=False), "ID"
        ].unique().tolist()

        if duplicate_ids:
            preview = ", ".join(duplicate_ids[:10])
            raise ValueError(
                "Each reference sequence ID must occur once under its most "
                f"specific lineage. Duplicate IDs: {preview}"
            )

        return reference_df


    def _internal_clade_node_maps(self):
        """Return clade<->NODE_* maps matching node_table() exactly."""
        tree = self.load_tree()
        internal_nodes = tree.get_nonterminals(order="preorder")

        clade_to_node_id = {}
        node_id_to_clade = {}

        for i0, clade in enumerate(internal_nodes):
            ancestral_index = self.ancestral_index_base + i0
            node_id = (
                f"{self.ancestral_prefix}"
                f"{ancestral_index:0{self.ancestral_digits}d}"
            )
            clade_to_node_id[clade] = node_id
            node_id_to_clade[node_id] = clade

        return clade_to_node_id, node_id_to_clade


    def map_fixed_lineages_to_mrcas(
        self,
        selected_df,
        reference_lineages,
        allow_missing_reference_tips=False,
        check_collisions=True,
    ):
        """
        Map each fixed lineage to its MRCA in the current tree.

        The registry is exclusive: each ID appears once under its most specific
        lineage. A parent lineage is defined by its direct members plus all
        members of its descendant lineages, following the registry's parent
        links (A1 includes A1.1, and A1.1.1 includes its alias B1).

        Only an MRCA that remains in selected_df can receive the fixed name.
        Missing/filtered MRCAs are reported rather than silently moved to a
        different node.

        Returns (node_id -> lineage, lineage -> parent lineage, report).
        """
        tree = self.load_tree()
        reference_df = self.read_reference_lineages(reference_lineages)
        reference_parents = self.read_reference_parents(reference_df)
        tree_tip_names = {tip.name for tip in tree.get_terminals()}
        clade_to_node_id, _ = self._internal_clade_node_maps()
        selected_node_ids = set(selected_df["node_id"].astype(str))

        children = {}
        for lineage, parent in reference_parents.items():
            if parent:
                children.setdefault(parent, []).append(lineage)

        def hierarchy_depth(lineage):
            depth = 0
            while reference_parents.get(lineage):
                lineage = reference_parents[lineage]
                depth += 1
            return depth

        fixed_node_to_lineage = {}
        report_rows = []
        all_lineages = sorted(
            reference_parents,
            key=lambda value: (hierarchy_depth(value), value),
        )

        for lineage in all_lineages:
            members = {lineage}
            pending = list(children.get(lineage, []))
            while pending:
                child = pending.pop()
                members.add(child)
                pending.extend(children.get(child, []))

            mask = reference_df["Lineage"].isin(members)
            defining_ids = reference_df.loc[mask, "ID"].tolist()
            present_ids = [x for x in defining_ids if x in tree_tip_names]
            missing_ids = [x for x in defining_ids if x not in tree_tip_names]

            if missing_ids and not allow_missing_reference_tips:
                preview = ", ".join(missing_ids[:10])
                extra = (
                    "" if len(missing_ids) <= 10
                    else f" ... and {len(missing_ids) - 10} more"
                )
                raise ValueError(
                    f"Fixed lineage {lineage} has {len(missing_ids)} reference "
                    f"tip(s) absent from the tree: {preview}{extra}. Use "
                    "--allow_missing_reference_tips only when this is expected."
                )

            status = "mapped"
            mrca_node_id = ""
            mrca_tip_count = ""

            if not present_ids:
                status = "no_reference_tips_present"
            elif len(present_ids) == 1:
                # A single terminal does not define an internal lineage MRCA.
                status = "single_reference_tip_only"
            else:
                mrca = tree.common_ancestor(present_ids)
                mrca_node_id = clade_to_node_id.get(mrca, "")
                mrca_tip_count = len(mrca.get_terminals())

                if mrca_node_id == "":
                    status = "mrca_is_not_internal"
                elif mrca_node_id not in selected_node_ids:
                    status = "mrca_filtered_from_selected_nodes"
                elif mrca_node_id in fixed_node_to_lineage and not check_collisions:
                    status = "mrca_shared_with_" + fixed_node_to_lineage[mrca_node_id]
                elif mrca_node_id in fixed_node_to_lineage:
                    other = fixed_node_to_lineage[mrca_node_id]
                    raise ValueError(
                        f"Fixed lineages {other} and {lineage} resolve to the "
                        f"same selected MRCA node {mrca_node_id}. Resolve the "
                        "registry before assigning stable names."
                    )
                else:
                    fixed_node_to_lineage[mrca_node_id] = lineage

            report_rows.append(
                {
                    "lineage": lineage,
                    "parent_lineage": reference_parents.get(lineage, ""),
                    "defining_reference_tip_count": len(defining_ids),
                    "present_reference_tip_count": len(present_ids),
                    "missing_reference_tip_count": len(missing_ids),
                    "missing_reference_tips": ",".join(missing_ids),
                    "mrca_node_id": mrca_node_id,
                    "mrca_descendant_tip_count": mrca_tip_count,
                    "status": status,
                }
            )

        return fixed_node_to_lineage, reference_parents, pd.DataFrame(report_rows)


    def reference_mrca_node_ids(
        self,
        internal_df,
        reference_lineages,
        allow_missing_reference_tips=False,
    ):
        """NODE_* IDs of every fixed lineage's MRCA in the current tree, before filtering."""
        fixed_node_to_lineage, _, _ = self.map_fixed_lineages_to_mrcas(
            internal_df,
            reference_lineages,
            allow_missing_reference_tips=allow_missing_reference_tips,
            check_collisions=False,
        )
        return set(fixed_node_to_lineage)


    # MADDOG allows at most A1.1.1; a deeper child is aliased to a new letter
    # whose parent is recorded explicitly. alias_style "sequential" takes the
    # next free letter (A1.1.1.1 -> B1); "prefix" extends the parent's letters
    # so the family stays visible (P1.2.2.1 -> PA1, then PB1, ...).
    MAX_SUBLEVELS = 2

    @staticmethod
    def _letter_code(index):
        """0 -> A, 25 -> Z, 26 -> AA, 27 -> AB, ..."""
        code = ""
        index += 1
        while index > 0:
            index, remainder = divmod(index - 1, 26)
            code = chr(ord("A") + remainder) + code
        return code


    @staticmethod
    def _letter_index(code):
        """A -> 0, Z -> 25, AA -> 26, ... (inverse of _letter_code)."""
        index = 0
        for char in code.upper():
            index = index * 26 + (ord(char) - ord("A") + 1)
        return index - 1


    def _next_top_lineage(self, used_lineages, root_prefix="A"):
        # Like MADDOG/Pango, a new letter comes after the highest letter already
        # in use, so gaps left by retired names are never reused.
        index = ord(str(root_prefix)[0].upper()) - ord("A")
        for lineage in used_lineages:
            letters = re.match(r"[A-Za-z]+", str(lineage))
            if letters:
                index = max(index, self._letter_index(letters.group(0)) + 1)

        while True:
            candidate = f"{self._letter_code(index)}1"

            if candidate not in used_lineages:
                return candidate

            index += 1


    def _next_prefixed_alias(self, parent_lineage, used_lineages):
        letters = re.match(r"[A-Za-z]+", parent_lineage)
        base = letters.group(0) if letters else ""
        index = 0

        while True:
            candidate = f"{base}{self._letter_code(index)}1"
            if candidate not in used_lineages:
                return candidate
            index += 1


    @staticmethod
    def _next_dotted_child(parent_lineage, used_lineages):
        child_index = 1

        while True:
            candidate = f"{parent_lineage}.{child_index}"
            if candidate not in used_lineages:
                return candidate
            child_index += 1


    def _next_child_lineage(self, parent_lineage, used_lineages, root_prefix="A"):
        if parent_lineage.count(".") >= self.MAX_SUBLEVELS:
            if getattr(self, "alias_style", "sequential") == "prefix":
                return self._next_prefixed_alias(parent_lineage, used_lineages)
            return self._next_top_lineage(used_lineages, root_prefix=root_prefix)

        return self._next_dotted_child(parent_lineage, used_lineages)


    def assign_hierarchical_lineages(
        self,
        df,
        root_prefix="A",
        reference_lineages=None,
        reference_lineage_report=None,
        allow_missing_reference_tips=False,
    ):
        """
        Preserve lineage names from a fixed ID/Lineage registry.

        Fixed names are mapped to the current-tree MRCA of their defining
        reference tips. Remaining selected nodes receive new, non-conflicting
        hierarchical names. Without a registry, the original deterministic
        node-order naming behaviour is retained.
        """
        df = df.copy()

        if "direct_parent_overlap_node" not in df.columns:
            df = self.add_overlap_information(df)

        df["lineage"] = ""
        df["lineage_status"] = "new"
        df["Node_numeric_sort"] = pd.to_numeric(df["Node"], errors="coerce")

        node_ids = df["node_id"].astype(str).tolist()
        node_set = set(node_ids)
        node_order = dict(zip(df["node_id"].astype(str), df["Node_numeric_sort"]))

        children_by_parent = {}
        parent_by_node = {}

        for _, row in df.iterrows():
            node_id = str(row["node_id"])
            parent_id = str(row.get("direct_parent_overlap_node", "") or "")
            parent_by_node[node_id] = parent_id

            if parent_id in node_set:
                children_by_parent.setdefault(parent_id, []).append(node_id)

        for parent_id in children_by_parent:
            children_by_parent[parent_id] = sorted(
                children_by_parent[parent_id],
                key=lambda node_id: node_order.get(node_id, float("inf")),
            )

        top_nodes = sorted(
            [
                node_id for node_id in node_ids
                if parent_by_node.get(node_id, "") not in node_set
            ],
            key=lambda node_id: node_order.get(node_id, float("inf")),
        )

        fixed_node_to_lineage = {}
        reference_parents = {}
        report_df = pd.DataFrame()

        if reference_lineages is not None:
            fixed_node_to_lineage, reference_parents, report_df = self.map_fixed_lineages_to_mrcas(
                df,
                reference_lineages,
                allow_missing_reference_tips=allow_missing_reference_tips,
            )

            report_path = reference_lineage_report
            if report_path is None:
                reference_path = Path(reference_lineages)
                report_path = reference_path.with_name(
                    f"{reference_path.stem}.current_tree_mrca_report.tsv"
                )

            report_path = Path(report_path)
            report_path.parent.mkdir(parents=True, exist_ok=True)
            report_df.to_csv(report_path, sep="\t", index=False)
            print(f"Wrote fixed-lineage MRCA report: {report_path}")

        lineage_map = dict(fixed_node_to_lineage)
        lineage_parent = {
            lineage: reference_parents.get(lineage, "")
            for lineage in lineage_map.values()
        }
        # Every registry name stays reserved, including ones whose MRCA was not
        # selected in this tree, so a new lineage can never take a pinned name.
        used_lineages = set(lineage_map.values()) | set(reference_parents)

        # Aliased new lineage -> the dotted name it stands for (PA1 -> P1.2.2.1).
        alias_of = {}
        used_dotted = set(used_lineages)

        # Traverse selected nodes from roots to descendants. Fixed labels win;
        # unnamed nodes receive the next unused stable hierarchical label.
        stack = list(reversed(top_nodes))

        while stack:
            node_id = stack.pop()

            if node_id not in lineage_map:
                parent_id = parent_by_node.get(node_id, "")
                parent_lineage = lineage_map.get(parent_id)

                if parent_lineage:
                    lineage_map[node_id] = self._next_child_lineage(
                        parent_lineage,
                        used_lineages,
                        root_prefix=root_prefix,
                    )
                    if parent_lineage.count(".") >= self.MAX_SUBLEVELS:
                        dotted = self._next_dotted_child(parent_lineage, used_dotted)
                        alias_of[lineage_map[node_id]] = dotted
                        used_dotted.add(dotted)
                else:
                    lineage_map[node_id] = self._next_top_lineage(
                        used_lineages,
                        root_prefix=root_prefix,
                    )

                lineage_parent[lineage_map[node_id]] = parent_lineage or ""
                used_lineages.add(lineage_map[node_id])

            children = children_by_parent.get(node_id, [])
            for child_id in reversed(children):
                stack.append(child_id)

        df["lineage"] = df["node_id"].astype(str).map(lineage_map).fillna("")
        df["lineage_parent"] = df["lineage"].map(lineage_parent).fillna("")
        df["alias_of"] = df["lineage"].map(alias_of).fillna("")
        df["lineage_status"] = df["node_id"].astype(str).apply(
            lambda node_id: "existing" if node_id in fixed_node_to_lineage else "new"
        )
        df = df.drop(columns=["Node_numeric_sort"], errors="ignore")

        return df

    def _ape_parent_map(self):
        tree = self.load_tree()
        ntips = len(tree.get_terminals())
        internals = self._internals_ape()

        clade_to_ape = {
            id(clade): ntips + i + 1
            for i, clade in enumerate(internals)
        }

        ape_to_clade = {
            ntips + i + 1: clade
            for i, clade in enumerate(internals)
        }

        parent_by_id = {}

        for parent in tree.find_clades(order="preorder"):
            for child in parent.clades:
                parent_by_id[id(child)] = parent

        ape_parent = {}

        for ape_node, clade in ape_to_clade.items():
            parent = parent_by_id.get(id(clade))

            while parent is not None and id(parent) not in clade_to_ape:
                parent = parent_by_id.get(id(parent))

            if parent is None:
                ape_parent[ape_node] = None
            else:
                ape_parent[ape_node] = clade_to_ape[id(parent)]

        return ape_parent


    def _internal_descendants_ape(self, ape_node, include_self=False):
        tree = self.load_tree()
        ntips = len(tree.get_terminals())
        internals = self._internals_ape()

        internal_pos = int(ape_node) - ntips

        if internal_pos < 1 or internal_pos > len(internals):
            return []

        clade = internals[internal_pos - 1]

        clade_to_ape = {
            id(clade_obj): ntips + i + 1
            for i, clade_obj in enumerate(internals)
        }

        descendants = []

        for i, descendant in enumerate(clade.get_nonterminals(order="preorder")):
            if i == 0 and not include_self:
                continue

            descendant_node = clade_to_ape.get(id(descendant))

            if descendant_node is not None:
                descendants.append(descendant_node)

        return descendants


    def _internal_ancestors_ape(self, ape_node):
        ape_parent = self._ape_parent_map()

        ancestors = []
        current = int(ape_node)

        while True:
            parent = ape_parent.get(current)

            if parent is None:
                break

            ancestors.append(parent)
            current = parent

        return ancestors

    def add_exclusive_tip_assignment(self, df):
        """
        MADDOG-like exclusive tip assignment.

        Candidate nodes are ordered by:
            1. overlaps, highest first
            2. descendant_tip_count, highest first
            3. Node number, lowest first

        Tips are assigned repeatedly in this order.
        Later/deeper candidate nodes overwrite earlier/parent assignments.

        This gives the number of tips uniquely assigned to each candidate node.
        """

        df = df.copy()

        if "overlaps" not in df.columns:
            df = self.add_overlap_information(df)

        if df.empty:
            df["exclusive_tip_count"] = []
            df["exclusive_tip_labels"] = []
            return df

        ordered_df = df.copy()

        ordered_df["Node_numeric_sort"] = pd.to_numeric(
            ordered_df["Node"],
            errors="coerce"
        )

        ordered_df = ordered_df.sort_values(
            by=["overlaps", "descendant_tip_count", "Node_numeric_sort"],
            ascending=[False, False, True],
            kind="mergesort"
        ).reset_index(drop=True)

        tip_to_node = {}

        for _, row in ordered_df.iterrows():
            node_id = row["node_id"]
            descendant_tips = self._tip_set(row.get("descendant_tip_labels", ""))

            for tip in descendant_tips:
                tip_to_node[tip] = node_id

        exclusive_tip_counts = []
        exclusive_tip_labels = []

        for _, row in df.iterrows():
            node_id = row["node_id"]

            assigned_tips = sorted(
                tip for tip, assigned_node in tip_to_node.items()
                if assigned_node == node_id
            )

            exclusive_tip_counts.append(len(assigned_tips))

            if len(assigned_tips) > 0:
                exclusive_tip_labels.append(",".join(assigned_tips))
            else:
                exclusive_tip_labels.append("")

        df["exclusive_tip_count"] = exclusive_tip_counts
        df["exclusive_tip_labels"] = exclusive_tip_labels

        return df


    def remove_nodes_with_few_exclusive_tips(
        self,
        df,
        min_exclusive_tips=2,
        max_iterations=100
    ):
        """
        MADDOG-like iterative removal of candidate nodes with too few
        uniquely assigned tips.

        Original MADDOG repeats the exclusive assignment until no selected
        cluster has fewer than 2 uniquely assigned sequences. With a reference
        registry, only query tips count, and registry lineage nodes are kept.
        """

        result_df = df.copy()

        iteration = 0

        while True:
            if result_df.empty:
                return result_df

            result_df = self.add_overlap_information(result_df)
            result_df = self.add_exclusive_tip_assignment(result_df)

            exclusive_count = result_df["exclusive_tip_count"]
            query_tips = getattr(self, "query_tips", None)
            if query_tips is not None:
                exclusive_count = result_df["exclusive_tip_labels"].apply(
                    lambda labels: len(self._tip_set(labels) & query_tips)
                )

            too_small = (
                (exclusive_count < min_exclusive_tips)
                & ~result_df["node_id"].isin(getattr(self, "protected_node_ids", set()))
            )

            if not too_small.any():
                return result_df

            result_df = result_df.loc[~too_small].copy()

            iteration += 1

            if iteration > max_iterations:
                raise RuntimeError(
                    "Too many iterations while removing nodes with few exclusive tips. "
                    "Check overlap logic or input tree."
                )

def _main():
    parser = ArgumentParser(
        description="Link ancestral node details to tree"
    )

    parser.add_argument(
        "--tree",
        "--contree",
        dest="tree",
        required=True,
        help="IQ-TREE Newick tree file, for example .treefile or .contree.",
    )

    parser.add_argument(
        "--ancestral_fasta",
        default=None,
        help="Optional ancestral sequences FASTA. IDs usually look like NODE_0000000.",
    )

    parser.add_argument(
        "--ancestral_tree",
        default=None,
        help=(
            "TreeTime annotated tree whose node names match --ancestral_fasta. "
            "Used to match ancestral sequences to nodes by topology. Default: "
            "annotated_tree.nexus next to --ancestral_fasta, if present."
        ),
    )

    parser.add_argument(
        "--base_dir",
        default="tmp",
        help="Base directory where the output directory or files are created",
    )

    parser.add_argument(
        "--output",
        default="NodeAssignment",
        help="Output table path. Use .csv for CSV; otherwise TSV is written.",
    )

    parser.add_argument(
        "--ancestral_prefix",
        default="NODE_",
        help="Prefix used by ancestral node FASTA IDs. Default: NODE_",
    )

    parser.add_argument(
        "--ancestral_digits",
        type=int,
        default=7,
        help="Number of zero-padding digits in ancestral node IDs. Default: 7",
    )

    parser.add_argument(
        "--ancestral_index_base",
        type=int,
        default=0,
        help=(
            "Base index for ancestral node IDs. "
            "Default 0 maps first internal node to NODE_0000000."
        ),
    )

    parser.add_argument(
        "--support_mode",
        choices=["ufboot", "second", "shalrt", "alrt", "first"],
        default="ufboot",
        help="How to parse labels like SH-aLRT/UFBoot. Default: ufboot/second value.",
    )

    parser.add_argument(
        "--internal_order",
        choices=["preorder", "postorder", "level"],
        default="preorder",
        help=(
            "Internal node traversal order. Keep preorder to match "
            "the referenced MADDOG node_info.py logic."
        ),
    )

    parser.add_argument(
        "--no_tip_labels",
        action="store_true",
        help=(
            "Do not write the descendant_tip_labels column. "
            "Useful for very large trees."
        ),
    )

    parser.add_argument(
        "--min_bootstrap",
        type=float,
        default=95.0,
        help=(
            "Minimum bootstrap/UFBoot value required to keep an "
            "internal node. Default: 95."
        ),
    )

    parser.add_argument(
        "--min_tips",
        type=int,
        default=10,
        help=(
            "Minimum number of descendant tips required to keep an "
            "internal node, not counting sequences below --min_coverage. "
            "With --reference_lineages, counts query tips only, and registry "
            "lineages are exempt. Default: 10, matching "
            "the MADDOG concept."
        ),
    )

    parser.add_argument(
        "--observed_fasta",
        default=None,
        help="Observed aligned FASTA used for descendant difference checking.",
    )

    parser.add_argument(
        "--no_descendant_difference_filter",
        action="store_true",
        help="Do not require lineages to differ in sequence from their parent lineage.",
    )

    parser.add_argument(
        "--min_coverage",
        type=float,
        default=0.0,
        help=(
            "As MADDOG node_info.r: sequences with less than this fraction of "
            "non-N, non-gap alignment positions do not count towards "
            "--min_tips. Use 0.95 for whole-genome datasets. Default: 0 "
            "(off, as MADDOG node_info_nolength.R for partial/gene sequences)"
        ),
    )

    parser.add_argument(
        "--difference_rule",
        choices=["maddog", "parent_mutations"],
        default="maddog",
        help=(
            "Sequence difference a lineage needs. maddog: as original MADDOG, "
            "every descendant differs from the node's ancestral sequence "
            "(gaps and N count). parent_mutations: at least "
            "--min_parent_mutations A/C/G/T changes from the parent lineage. "
            "Default: maddog"
        ),
    )

    parser.add_argument(
        "--min_parent_mutations",
        type=int,
        default=1,
        help=(
            "Minimum A/C/G/T differences between a lineage's ancestral sequence "
            "and its parent lineage's (gaps and N ignored). Used with "
            "--difference_rule parent_mutations. Default: 1"
        ),
    )

    parser.add_argument(
        "--min_parent_tip_diff",
        type=int,
        default=5,
        help=(
            "Minimum tip difference between a parent and child node "
            "to retain the child. Default: 5"
        ),
    )

    parser.add_argument(
        "--min_exclusive_tips",
        type=int,
        default=2,
        help=(
            "Minimum number of uniquely assigned tips required to keep "
            "a candidate node. With --reference_lineages, counts query tips "
            "only. Default: 2, matching MADDOG overlap handling."
        ),
    )

    parser.add_argument(
        "--reference_lineages",
        default=None,
        help=(
            "Optional fixed lineage registry with tab-separated columns ID and "
            "Lineage. Each reference ID must appear once under its most "
            "specific lineage."
        ),
    )

    parser.add_argument(
        "--alias_style",
        choices=["sequential", "prefix"],
        default="sequential",
        help=(
            "How to name a new lineage deeper than X1.1.1. sequential: next "
            "free letter (B1). prefix: extend the parent's letters, so a child "
            "of P1.2.2 becomes PA1. Default: sequential"
        ),
    )

    parser.add_argument(
        "--reference_lineage_report",
        default=None,
        help=(
            "Optional output TSV reporting how each fixed lineage mapped to its "
            "MRCA in the current tree."
        ),
    )

    parser.add_argument(
        "--allow_missing_reference_tips",
        action="store_true",
        help=(
            "Allow fixed reference IDs that are absent from the current tree. "
            "Missing IDs are reported and excluded from MRCA calculation."
        ),
    )

    args = parser.parse_args()

    checker = NodeAssigner(
        args.tree,
        args.ancestral_fasta,
        args.base_dir,
        args.ancestral_prefix,
        args.ancestral_digits,
        args.ancestral_index_base,
        args.support_mode,
        args.internal_order,
        args.no_tip_labels,
        args.min_bootstrap,
        args.min_tips,
        args.min_parent_tip_diff,
        args.min_exclusive_tips,
        ancestral_tree=args.ancestral_tree,
        alias_style=args.alias_style,
        min_parent_mutations=args.min_parent_mutations,
        difference_rule=args.difference_rule,
        min_coverage=args.min_coverage,
    )

    df = checker.node_table()

    df = checker.filter_and_save_debug(
        df,
        Path(args.base_dir) / args.output,
        observed_fasta=args.observed_fasta,
        require_descendant_difference=not args.no_descendant_difference_filter,
        reference_lineages=args.reference_lineages,
        reference_lineage_report=args.reference_lineage_report,
        allow_missing_reference_tips=args.allow_missing_reference_tips,
    )

    output_path = Path(args.base_dir) / args.output
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if str(output_path).endswith(".csv"):
        df.to_csv(output_path, index=False)
    else:
        df.to_csv(output_path, sep="\t", index=False)


def main():
    return run_with_deep_recursion(_main)


if __name__ == "__main__":
    main()