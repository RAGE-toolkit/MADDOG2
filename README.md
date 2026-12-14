# MADDOG-V2

MADDOG-V2 is a phylogenetic lineage assignment and analysis workflow for rabies
virus (RABV). It places query sequences into major and minor clades, builds a
tree of each clade's references plus the queries, designates lineages against a
fixed reference registry, and reports the lineage of every query.

Most users only need one command, `run_maddog.py` (see
[Running the whole workflow](#running-the-whole-workflow)). The individual steps
are documented below it, for rebuilding reference data or debugging one stage.

## Installation

Create and activate the Conda environment, then install the package:

```bash
conda env create -f env.yml
conda activate maddog_v2
pip install dist/maddog-2.0.0-py3-none-any.whl
```

External tools used by the workflow and provided by the environment: `mafft`,
`epa-ng`, `gappa`, `iqtree2`, `treetime`.

Check the installed commands:

```bash
maddog-assignment --help
maddog-phylogeny --help
maddog-reroot --help
maddog-assign-nodes --help
maddog-lineage-assignment --help
maddog-reduce-lineages --help
maddog-reference-lineages --help
maddog-emerging-lineage --help
```

<<<<<<< HEAD
## Reference data
=======
## Running test data
>>>>>>> ede5d3a8e5ba7072a2d2d62656677a0b865e51ef

All reference data lives under `Datasets/`, which is what `run_maddog.py` reads
by default:

```
Datasets/
    reference/rabv/ref.fa              651 aligned reference sequences
    reference/rabv/ref.treefile        their tree, used for EPA placement
    clades/ref_major_clades.tsv        sequence_id -> major clade (8 + outgroup)
    clades/ref_minor_clades.tsv        sequence_id -> minor clade (64)
    sub_clades/<CLADE>/<CLADE>.fasta   that clade's aligned references
    sub_clades/<CLADE>/<CLADE>.contree their tree
    sub_clades/<CLADE>/meta_data.tsv   the lineage registry: ID, Lineage, Parent
    tree/full_tree_*.contree           whole-dataset trees
```

A clade can only be processed if its folder holds all three files. `meta_data.tsv`
is the **lineage registry** — it pins each reference to a lineage name, so query
runs reuse existing names instead of designating new ones. It is not the same
kind of table as `Datasets/clades/meta_data.tsv`, which is clade membership for
the whole dataset.

Note: `--registry-dir` currently defaults to `extract_sub_tree/subclades`, the
registry set used by published runs. Pass
`--registry-dir Datasets/sub_clades` to use the newer set.

## Running the whole workflow

```bash
python run_maddog.py \
    --query test_data/PHL_2026/PHL.fa \
    --query-metadata test_data/PHL_2026/PHL_metadata.tsv \
    --outdir tmp/PHL_2026_run \
    --threads 8
```

### Inputs

| input | required | what it is |
|---|---|---|
| `--query` | yes | query sequences, FASTA (aligned or not; MAFFT aligns them to the reference) |
| `--query-metadata` | no | TSV with an ID column plus `year` / `country`; used for the emerging-lineage step and the interactive tree |
| `--reference-metadata` | no | same format for the references. Default: `metadata.tsv` |
| `--outdir` | no | run directory. Default: `tmp/<query file stem>` |
| `--threads` | no | threads for MAFFT, EPA-ng and IQ-TREE. Default: 8 |
| `--jobs` | no | clades processed at the same time. Default: 1. Total CPU use is roughly `--jobs x --threads` |

Reference inputs (`--ref-tree`, `--ref-aln`, `--taxon-major`, `--taxon-minor`,
`--registry-dir`) default to the paths in [Reference data](#reference-data) and
only need setting to use a different reference set.

### What it does

Step 1 runs once over all queries; steps 2-9 run per clade, in a folder of
their own:

| step | module | produces |
|---|---|---|
| 1 | `Assignment` | MAFFT + EPA-ng + GAPPA, writes `clade_annotation.tsv` (EPA major/minor clade and LWR per query) |
| 1a | outgroup check | stops the run if queries are not RABV (see below) |
| 1b | `Deduplicate` | drops queries already present in their assigned sub-clade; they inherit their duplicate's lineage at the end |
| 2 | `Phylogeny` | IQ-TREE on the clade's references plus its queries, then TreeTime ancestral reconstruction |
| 3 | `TreeReRoot` | rooted tree, nodes ordered |
| 4 | `AssignNodeDetails` | `NodesAssigned.tsv` — which nodes qualify as lineages, keeping registry names |
| 5 | `LineageAssignment` | lineage per tip |
| 6 | `reduce_tip_lineage_assignments_mrca` | collapses lineages below `--min-lineage-size` (default 20) |
| 7 | `summarise` | `summary/lineages.tsv`, `summary/new_lineages.tsv` |
| 8 | `plot_tree`, `plot_tree_html` | lineage tree as PDF/PNG and interactive HTML |
| 9 | `EmergingLineage` | `emerging_lineages.tsv` |

### Outputs

```
<outdir>/
    CladeAssignment/
        clade_annotation.tsv          clade and LWR per query
        outgroup_queries.tsv          queries placed outside RABV, if any
        duplicates.tsv                queries identical to an existing reference
    clades/<CLADE>/
        tree/                         IQ-TREE and TreeTime output
        NodesAssigned.tsv             node designations
        lineage_assignment/           per-tip lineages
        summary/lineages.tsv          query lineages for this clade
        summary/new_lineages.tsv      lineages not in the registry
        summary/lineage_tree.pdf      lineage tree
        summary/lineage_tree.html     interactive tree
        emerging_lineages.tsv
        logs/                         one log per step
    lineages.tsv                      query lineages, all clades
    emerging_lineages.tsv             emerging lineages, all clades
    run_summary.tsv                   status of every clade
```

Read `run_summary.tsv` first: it gives `ok`, `skipped` or `failed` per clade with
a reason. A clade with no registry is reported as skipped, not as an error, and
one clade failing does not stop the others.

### Reruns

Steps whose outputs already exist are skipped, so a rerun continues where it
stopped; once a step runs, every later step of that clade runs again. Use
`--redo` to run everything from the start.

### Non-RABV queries

After step 1, any query whose best major-clade placement is `outgroup` (the
non-RABV lyssavirus references EBLV-1, EBLV-2 and LBV) is reported:

* every query in the outgroup — the run stops with
  `The query is different than RABV` and exit code 2;
* some queries in the outgroup — they are written to
  `CladeAssignment/outgroup_queries.tsv`, left out, and the rest of the run
  continues.

`--allow-outgroup` keeps them instead. The check needs taxon files that label
the outgroup references, i.e. those in `Datasets/clades/`.

### Useful options

```
--clades SEA4 SEA1b      only these clades
--min-queries 5          skip clades with fewer queries
--keep-duplicates        do not drop queries matching an existing reference
--registry-alias SEA4=SEA4-tmp
                         use a named folder as a clade's registry
--tree-mode constraint|starting|fixed
--bootstrap-method none|ufboot|bootstrap    (default ufboot, 1000 replicates)
--seed 12345             IQ-TREE/TreeTime seed, for reproducible runs
```

## Running single steps

Use these to rebuild reference data, or to repeat one stage of a finished run.
Paths below assume `Datasets/`; adjust for your own reference set.

### Build a sub-clade's lineage registry

Two commands produce `meta_data.tsv`. They share every step after the tree.

**Reusing the clade's existing tree** (IQ-TREE skipped — minutes per clade, the
usual choice for rebuilding the whole set):

```bash
python -m maddog.scripts.GenerateReferenceLineage \
    --clade SEA4 \
    --clade-tree-dir Datasets/sub_clades \
    --work-dir tmp/regen \
    --seed 12345
```

Writes `Datasets/sub_clades/SEA4/meta_data.tsv`; intermediates stay in
`tmp/regen/SEA4/`.

**Building the tree first** (IQ-TREE on `<CLADE>.fasta`, hours for large clades,
but support values are computed within the clade rather than inherited from a
pruned tree):

```bash
maddog-reference-lineages \
    --clade SEA4 \
    --clade-tree-dir Datasets/sub_clades \
    --metadata Datasets/sub_clades/SEA4/meta_data.tsv \
    --threads 8
```

Pass `--metadata` explicitly: this command's default output name is
`metadata.tsv`, while the workflow reads `meta_data.tsv`.

Designation thresholds, shared by both: `--min-bootstrap 95`, `--min-tips 10`,
`--min-parent-tip-diff 5`, `--min-exclusive-tips 2`. A clade whose nodes miss
them yields no registry and reports
`No reference sequence has an assigned lineage` — expected for clades with few
tips or weak support.

### Extract clade alignments and trees from a whole-dataset tree

Produces the `<CLADE>.fasta` and `<CLADE>.contree` that the commands above
consume. It does **not** write `meta_data.tsv`; designation is the separate step
above.

```bash
python -m maddog.scripts.ExtractSubclades \
    --tree Datasets/tree/full_tree_midpoint_rooted.contree \
    --metadata metadata.tsv \
    --alignment alignment.fasta \
    --outdir Datasets/sub_clades \
    --clade-column EPA_minor_clade
```

### 1. Clade assignment

```bash
maddog-assignment \
    --ref-aln Datasets/reference/rabv/ref.fa \
    --ref-tree Datasets/reference/rabv/ref.treefile \
    --taxon-major Datasets/clades/ref_major_clades.tsv \
    --taxon-minor Datasets/clades/ref_minor_clades.tsv \
    --query test_data/sea4_test/sea4.fa \
    --threads 8
```

### 2. Phylogeny reconstruction

```bash
maddog-phylogeny \
    --assignment tmp/CladeAssignment/clade_annotation.tsv \
    --input-alignment tmp/CladeAssignment/input_seqs_with_ref_alignment.fa \
    --clade-tree-dir Datasets/sub_clades \
    --base-dir tmp --threads 8
```

### 3. Re-root the tree

```bash
maddog-reroot \
    --input_tree tmp/tree/SEA4/SEA4.iqtree.treefile \
    --output_tree tmp/tree/SEA4/SEA4.iqtree.rooted.treefile \
    --order_node decrease
```

Midpoint rooting is used unless `--outgroup` names one or more tips.

### 4. Assign node details

```bash
maddog-assign-nodes \
    --tree tmp/tree/SEA4/SEA4.iqtree.rooted.treefile \
    --ancestral_fasta tmp/tree/SEA4/SEA4.treetime_ancestral/ancestral_sequences.fasta \
    --observed_fasta Datasets/sub_clades/SEA4/SEA4.fasta \
    --base_dir tmp \
    --output NodesAssigned.tsv \
    --reference_lineages Datasets/sub_clades/SEA4/meta_data.tsv
```

`--difference_rule` selects what counts as a defining mutation: `maddog`
(default — every descendant differs from the node's ancestral sequence, gaps
and N included) or `parent_mutations` (at least `--min_parent_mutations` real
A/C/G/T differences from the parent lineage).

### 5. Lineage assignment

```bash
maddog-lineage-assignment \
    --tree tmp/tree/SEA4/SEA4.iqtree.rooted.treefile \
    --node_assignment tmp/NodesAssigned.tsv \
    --reference_lineages Datasets/sub_clades/SEA4/meta_data.tsv \
    --out_prefix sea4_test
```

### 6. Reduce lineage assignments

```bash
maddog-reduce-lineages \
    --assignments tmp/lineage_assignment/sea4_test.tip_lineage_assignments.tsv \
    --output sea4_test.reduced.tip_lineage_assignments.tsv \
    --mapping-output sea4_test.lineage_reduction_map.tsv \
    --summary-output sea4_test.reduced.lineage_summary.tsv \
    --tree tmp/tree/SEA4/SEA4.iqtree.rooted.treefile \
    --min-lineage-size 20 \
    --mrca-output mrca
```

The output's `lineage` column is the collapsed label; `original_lineage` holds
the designation before reduction. Use `original_lineage` when writing results
back into a registry.

### Add a finished run's queries to a registry

```bash
python -m maddog.scripts.UpdateRegistry \
    --run-dir tmp/PHL_2026_run --clade SEA4 --mode temp --apply
```

`--mode temp` creates `<CLADE>-tmp/` and leaves the canonical folder untouched;
`--mode existing` updates it in place, backing up every file it replaces.
Without `--apply` it only prints what it would do.

## Version

MADDOG-V2
Version 2.0.0
