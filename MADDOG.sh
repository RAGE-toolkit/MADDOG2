maddog-assignment \
    --ref-aln reference/rabv/reference_sequences/ref.fa \
    --ref-tree reference/rabv/tree/ref.treefile \
    --query test_data/maddog_test/sea4.fa \
    --threads 5 \
    --taxon-minor reference/rabv/epa_clades/ref_minor_clades.tsv \
    --taxon-major reference/rabv/epa_clades/ref_major_clades.tsv


maddog-phylogeny \
    --assignment tmp/CladeAssignment/clade_annotation.tsv \
    --input-alignment tmp/CladeAssignment/input_seqs_with_ref_alignment.fa \
    --clade-tree-dir clade_based_trees/


maddog-reroot \
    --input_tree tmp/tree/Asian/Asian.iqtree.treefile \
    --output tmp/tree/Asian/Asian.iqtree.rooted.treefile \
    --order_node decrease


maddog-assign-nodes \
    --tree tmp/tree/Asian/Asian.iqtree.rooted.treefile \
    --ancestral_fasta tmp/tree/Asian/Asian.treetime_ancestral/ancestral_sequences.fasta \
    --output NodesAssigned.tsv \
    --base_dir tmp 


maddog-lineage-assignment \
    --tree tmp/tree/Asian/Asian.iqtree.treefile \
    --node_assignment tmp/NodesAssigned.tsv \
    --out_prefix sea4_test

maddog-reduce-lineages \
    --output test_sea4.reduced.tip_lineage_assignments.tsv \
    --assignments tmp/lineage_assignment/sea4_test.tip_lineage_assignments.tsv \
    --mapping-output test_sea4.lineage_reduction_map.tsv \
    --summary-output test_sea4.reduced.lineage_summary.tsv \
    --min-lineage-size 10 \
    --tree tmp/tree/Asian/Asian.iqtree.rooted.treefile \
    --mrca-output mrca

maddog-emerging-lineage \
    --tree tmp/tree/Asian/Asian.iqtree.rooted.treefile \
    --node_debug tmp/NodesAssigned_debug.tsv \
    --tip_lineages tmp/lineage_assignment/sea4_test.tip_lineage_assignments.tsv \
    --metadata test_data/maddog_test/sea4_metadata.tsv \
    --output tmp/emerging_lineages.tsv


