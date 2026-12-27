# Reproducing the figures, tables and quoted values

The scripts in `scripts/` regenerate the article's figures, supplementary tables and the numbers quoted in its text from
the processed data deposited on SciLifeLab figshare (doi:10.17044/scilifelab.32747586, version 7).

## Setup

1. **Software.** The environment is defined in `pixi.toml` (R with Bioconductor, Python and HMMER, from conda-forge and
   bioconda; platforms osx-arm64 and linux-64). With pixi (https://pixi.sh) installed, run in the repository root:

   ```
   pixi config set --local run-post-link-scripts insecure
   pixi install
   ```

   The first line lets the Bioconductor data package GenomeInfoDbData run its install script, which downloads the
   package data from Bioconductor; pixi skips these scripts by default. `pixi run reproduce` first installs AnnotationDbi 1.74.0, GO.db 3.23.1
   (Gene Ontology release of 2026-01-23) and topGO 2.64.0 from Bioconductor with `scripts/setup/install_go_packages.R`,
   which checks each download's md5; the GO enrichment tables were computed with this release, and older GO.db releases give different GO
   results. Without pixi, install the R packages listed in `pixi.toml` and run `scripts/setup/install_go_packages.R`.
2. **Data.** Download `data.tar.gz` from the figshare deposit and unpack only its `data/` folder in the repository root:

   ```
   tar xzf data.tar.gz ./data
   ```

   The archive also holds the deposit's own documents (README, LICENSE, CITATION.cff and others); unpacking only
   `./data` keeps them from replacing this repository's files of the same name.
3. **STRING.** Fig. S4b and the cluster-coherence values need two files of STRING v12 for *A. thaliana*
   (https://string-db.org): `3702.protein.links.detailed.v12.0.txt.gz` and `3702.protein.aliases.v12.0.txt.gz`.
   Put them in the repository root.
4. **Run.** `pixi run reproduce` (or `bash scripts/reproduce_figures_tables.sh .`) runs every script in order. Figures
   and their value files are written to the repository root (Figs 2 and 5 to `figures/`), supplementary tables to `tables/`, other outputs to
   `results/`, and each step's console output to `logs/`. The values quoted in the text are collected, each with its
   source file, in `results/manuscript_values.tsv` by `scripts/analysis/manuscript_values.R`. On a laptop (Apple M-series, 48 GB memory) the run takes
   about 6 minutes.

Any single script can also be run from the repository root once its inputs exist, for example
`Rscript scripts/figures/make_Fig2.R`.

## Inputs held in this repository

These small inputs are in neither the deposit nor a public database in this form, and are committed under `data/`:

| Folder | Content | Made by |
|---|---|---|
| `data/expression/med_expression/` | per-timepoint median expression of every gene | `scripts/expression/med_expression.R` (the run rewrites them) |
| `data/ComPlEx/core_neighbourhoods/` | the co-expression neighbours of every conserved-core clique member, per genotype pair (Fig. S1, core module directions) | `scripts/ComPlEx/core_neighbourhoods.R`, one run per genotype pair (genome-wide mutual-rank matrices; an HPC cluster). The script stops unless its overlap counts equal those of the deposited comparison tables |
| `data/pseudo_family_null/` | the unrelated-partner null of Fig. S4a | `scripts/validation/pseudo_families.R`, `pseudo_family_complex.R` (15 runs on an HPC cluster) and `pseudo_family_summary.R` |
| `data/external_gene_sets/` | the published *A. thaliana* cold gene sets (gene identifiers and direction), and the CRT/DRE motif counts of Zhao et al. (2016, Table S3) | `scripts/validation/external_gene_sets.R` from the supplementary tables of Jia et al. (2016, doi:10.1111/nph.14088), Zhao et al. (2016, doi:10.1104/pp.16.00533) and Calixto et al. (2018, doi:10.1105/tpc.18.00177) |
| `data/companion_scores/` | the score of each tested core cluster in every companion-conifer sample (Fig. S5) | `scripts/companion/companion_sample_scores.R` on the DESeq2 objects of van Zalen et al. (2026, doi:10.17044/scilifelab.32593647) |
| `data/annotation/go_terms_with_descendants.tsv` (also in the deposit) | the three GO terms used to choose genes by annotation (Table S4), each with its more specific terms; Gene Ontology release of 2026-12-16 | `scripts/analysis/go_terms_with_descendants.R` from QuickGO |
| `data/clique_map/` | the drought response of the spruce and pine genes on the clique map | `scripts/clique_map/drought_calls.R` on the DESeq2 objects and DEG lists of van Zalen et al. (2026, doi:10.17044/scilifelab.32593647) |
| `data/hr_family_domains/` | Pfam domains of the conifer-only hypersensitive-response families | `scripts/analysis/hr_family_domains.R` (hmmscan against Pfam-A, on the Norway spruce and Scots pine proteomes) |

By default the run uses the neighbourhoods as committed and copies `data/external_gene_sets/`, `data/companion_scores/` and `data/hr_family_domains/` into `results/`. To rerun them
from their raw inputs, set before the run: `CORE_NEIGHBOURHOODS=run`,
`EXTERNAL_TABLES=<folder with the five supplementary tables as downloaded>`, `COMPANION_DDS=<folder with the companion
DESeq2 objects dds_{SCR,SCN,SDR,SDN,PCR,PCN,PDR,PDN}.rda>` (about half a minute), and
`HR_DOMAINS_INPUTS="<Pfam-A.hmm> <spruce proteins .fa.gz> <pine proteins .fa.gz>"`.

## Definitions used throughout

- **DEG:** DESeq2 Wald test of each cold time point against the control, adjusted P ≤ 0.05 and |log2 fold change| ≥ 1
  (a two-fold change). The per-genotype DEG set is the union over time points.
- **Co-expressolog:** a gene pair from one orthogroup whose co-expression neighbourhoods overlap more than expected
  (ComPlEx, Max.p.val < 0.1) in a comparison of two genotypes.
- **Conserved core:** the orthogroups with a complete clique (one gene per genotype, every one of the 15 pairs a
  co-expressolog) that the size rule counts as conserved; one representative clique per orthogroup, the one with the
  lowest MeanCliqueSum.
- **GO enrichment:** topGO, classic Fisher's exact test, biological process, Benjamini–Hochberg adjustment,
  padj < 0.05 (Tables S1, S2 and S3).

## Scripts of the figures, tables and quoted values

Inputs are under `data/` unless a path says otherwise.

| Output | Script | Inputs |
|---|---|---|
| Genotype colours (every figure) | `scripts/figures/genotype_colours.R` | none; writes `scripts/figures/genotype_colours.json` |
| Per-gene DE results and DEG lists | `scripts/DE/differential_expression.R` | `dds/dds_*.rda`; writes `DE/de_results.tsv` and `DE/<genotype>/` |
| Fig. 1 | `scripts/figures/make_Fig1.R` | `expression/med_expression/`, `open/gene_orthogroup_map.tsv` (through `scripts/DE/og_map.R`), `annotation/`, `DEGs/`; panel values in `results/Figure1_panel_values.tsv` |
| Fig. 2 | `scripts/figures/make_Fig2.R` | `DEGs/per_timepoint_DEG_lists/`, `DEGs/log2FoldChange_*.RData` |
| Fig. 3 | `scripts/figures/make_Fig3.R` | `ComPlEx/co_expressologs.RData`, the Table S2 output; values in `results/Figure3_venn_regions.tsv` and `results/Figure3b_values.tsv` |
| Fig. 4 | `scripts/figures/make_Fig4.R`, with `scripts/figures/fig4_captions_family_level.R` (block captions from Table S3) and `scripts/analysis/paralogue_agreement.R` | `ComPlEx/cliques/`, `expression/med_expression/`, `scripts/figures/cluster_labels.tsv` |
| Fig. 5 | `scripts/figures/make_Fig5.R`, after `scripts/analysis/cluster_response_tests.R` (with `scripts/analysis/cluster_response_functions.R`) | `expression/`, `open/samples.tsv`, `open/gene_orthogroup_map.tsv`, `ComPlEx/cliques/`, `ComPlEx/all_expressed_genes.RData`, `annotation/Athal_go_ids.tsv`, `annotation/go_terms_with_descendants.tsv`, `companion_scores/`; samples, tests and checks in `results/cluster_responses/` |
| Fig. 6 | `scripts/figures/make_Fig6.R` (cliques from `scripts/analysis/tf_cliques.R`) | `ComPlEx/cliques/`, `expression/`, `DEGs/`, `results/orthogroup_size_rule.tsv`, `results/orthology_class.tsv`, `results/core_stability_label.tsv` |
| Fig. S1 (worked example OG0005042) | `scripts/figures/make_FigS1.R`, `scripts/analysis/worked_example_table.R` | `ComPlEx/cliques/`, `ComPlEx/orthologs-col0-*.RData`, `DE/de_results.tsv`, `expression/`, `annotation/`; neighbourhoods from `scripts/ComPlEx/core_neighbourhoods.R` and `scripts/analysis/core_module_directions.R` |
| Fig. S2 | `scripts/figures/make_FigS2.R` | `ComPlEx/co_expressologs.RData`, `DEGs/DEGs_*.RData` |
| Fig. S3 | `scripts/figures/make_FigS3.R` | `ComPlEx/co_expressologs.RData`; values in `results/Figure_S3_values.tsv` |
| Fig. S4 | `scripts/figures/make_FigS4.R` | panel a: `data/pseudo_family_null/`; panel b: `scripts/validation/make_core_clusters.R`, then `scripts/validation/string_external_validation.R` (STRING files) |
| Fig. S5 | `scripts/figures/make_FigS5.R`, after `scripts/analysis/cluster_response_tests.R` | `results/cluster_responses/tests.tsv` and `results/cluster_responses/companion_sample_scores.tsv` (copied from `data/companion_scores/`, or made from the companion DESeq2 objects when `COMPANION_DDS` is set) |
| Fig. S6 | `scripts/figures/make_FigS6.R` | `ComPlEx/co_expressologs.RData`, `expression/` |
| Table S1 | `scripts/GO/make_TableS1.R` (with `scripts/GO/go_table_utils.R`) | `DEGs/`, `ComPlEx/Orthogroups_20240613.tsv`, `annotation/` |
| Table S2 | `scripts/GO/make_TableS2.R` | `ComPlEx/co_expressologs.RData`, `annotation/`, `DEGs/` |
| Table S3 | `scripts/GO/tableS3_arabidopsis.R` (one test per cluster on the Col-0 annotation, gene and family level) | `ComPlEx/cliques/`, `ComPlEx/Orthogroups_20240613.tsv`, `expression/`, `annotation/`, `results/orthogroup_size_rule.tsv` |
| Table S4 | `scripts/analysis/make_TableS4.R`, after `scripts/analysis/cluster_response_tests.R` | `results/cluster_responses/`, `annotation/go_terms_with_descendants.tsv` |
| Size rule and size flag | `scripts/ComPlEx/size_rule.R`, `scripts/validation/orthogroup_size_flag.R` | `ComPlEx/`; `results/orthogroup_size_rule.tsv`, `results/orthogroup_size_model.tsv`, `results/orthogroup_size_flag.tsv` |
| Orthology class (orthologous or paralogous) | `scripts/analysis/hog_clique_consistency.R`, then `scripts/analysis/orthology_class.R`; tables by `scripts/analysis/orthology_class_tables.R` | `orthofinder/{N1_msa.tsv,Orthogroups.tsv,msa_trees/}`; `results/orthology_class.tsv` |
| Sample-stability label | `scripts/validation/loo_stability_score.R`, then `scripts/analysis/core_stability_label.R` | `loo_run/` (665 leave-one-sample-out runs and 15 unmodified runs); `results/core_stability_label.tsv` |
| What the stability label keeps and loses | `scripts/validation/stability_kept_lost.R`, `scripts/validation/stability_timepoint_attribution.R`, `scripts/validation/string_external_validation.R` per stratum | as above |
| Published cold gene sets | `scripts/validation/external_validation_test.R` | `data/external_gene_sets/` |
| CBF and cold-panel motifs in core promoters | `scripts/motifs/cold_motif_check.R` | `cbf_check/promoters/`, `scripts/motifs/cold_panel_motifs.tsv`, `open/orthogroup_core_status.tsv` |
| STRING coherence by cluster | `scripts/validation/string_by_cluster.R` | STRING files; `results/string_by_cluster.tsv`, `results/string_within_cluster_pairs.tsv` |
| Commonly differentially expressed orthogroups | `scripts/validation/common_orthogroups.R` | `DEGs/`, `open/gene_orthogroup_map.tsv`; `results/common_orthogroups.tsv` |
| Conifer-only co-expressologs and the hypersensitive-response families | `scripts/GO/conifer_only_go.R`, `scripts/deposit/conifer_defence_tables.R` | `ComPlEx/`, `annotation/`, `data/hr_family_domains/` (copied to `results/hr_family_domains/`) |
| TF clique responses | `scripts/analysis/tf_clique_directions.R` | `dds/`, `expression/`, `annotation/`, the cliques of `scripts/analysis/tf_cliques.R`; `results/tf_clique_directions.tsv` |
| Response patterns, duplication and direction, paralogue use | `scripts/analysis/core_response_patterns.R`, `scripts/analysis/a1_rewiring_duplication.R`, `scripts/analysis/paralogue_switching.R` | `ComPlEx/`, `DE/de_results.tsv`, `expression/`, `results/orthology_class.tsv` |
| Median log2 fold change per cluster; members of the translation cluster | `scripts/analysis/cluster_profiles.R` | `open/orthogroup_annotation.tsv`, `DE/de_results.tsv`, `ComPlEx/cliques/`; `results/cluster_profiles/` |
| Aspen DEGs per time point | `scripts/analysis/aspen_timepoint_degs.R` | `DE/de_results.tsv`, `DEGs/` |
| Gibberellin paragraph | `scripts/analysis/ga_biosynthesis_check.R` | `ComPlEx/PairwiseComparisons/`, `DEGs/`, `expression/`, `annotation/` |
| Values quoted in the text | `scripts/analysis/manuscript_values.R` | the outputs above |

Run on their own (not by the driver):

| Output | Script | Inputs |
|---|---|---|
| Complete cliques per core orthogroup (Methods) | `scripts/analysis/complete_cliques_per_orthogroup.R` | `ComPlEx/cliques/`; `results/complete_cliques_per_orthogroup.tsv`, `results/complete_cliques_summary.tsv` |
| Col-0 DEGs that are also Ost-0 DEGs | `scripts/validation/ecotype_deg_overlap.R` | `DEGs/`; `results/ecotype_deg_overlap.tsv` |
| Co-expressolog comparisons per orthogroup (run with `0.1 OG0000037 OG0001369`) | `scripts/validation/orthogroup_coexpressolog_comparisons.R` | `ComPlEx/co_expressologs.RData`, `open/orthogroup_annotation.tsv`; `results/orthogroup_coexpressolog_comparisons.tsv` |
| Core size under other size rules (Methods) | `scripts/analysis/core_sensitivity.R` | working trees built with `scripts/ComPlEx/size_rule.R` and a fixed threshold |
| ENA runs, sequencing depth and platform per sample | `scripts/deposit/sample_ena_runs.R` | `open/samples.tsv`, `quantification/`, the ENA portal API (network); `results/sample_ena_runs.tsv`, `results/sequencing_depth.tsv` |
| Species co-expression networks of the resource | `scripts/networks/export_network_inputs.R`, then `scripts/networks/build_coexpression_network.R` per genotype (method: `docs/coexpression_networks.md`) | `dds/` |
| GO terms with their more specific terms (genes chosen by annotation, Table S4) | `scripts/analysis/go_terms_with_descendants.R` | QuickGO (network); `annotation/go_terms_with_descendants.tsv` |

## How the deposited objects were made

The scripts above start from the deposit. The scripts below made the deposited objects and are needed only to
rebuild them. Several ran on an HPC cluster with Slurm; their job scripts (`RunR.sh`, `submit_ComPlEx_cold.sh`,
`loo_run_task.sh`, `motif_job.sh`, `rerun_windows_job.sh`) need your own cluster account and folders
(`WORK_DIR` and `REFERENCE_DIR` for the motif jobs).

| Deposited object | Script |
|---|---|
| `dds/`, `expression/<genotype>_root_cold_stress_expression.txt` | `scripts/expression/build_expression_inputs.R` (with `scripts/expression/sample_names.R`; Scots pine object: `scripts/expression/pine_dds_from_quant.R`); network inputs `scripts/ComPlEx/Network_Generation_setup.R` |
| `quantification/` gene tables | `scripts/deposit/quantification_tables.py` |
| `DEGs/` | `scripts/DE/deposit_de_objects.R` from `DE/de_results.tsv`; `og_summary.RData` from `scripts/DE/og_summary.R` |
| `ComPlEx/PairwiseComparisons/` (the 15 pairwise comparisons) | `scripts/ComPlEx/ComPlEx.R`, one run per genotype pair |
| `ComPlEx/co_expressologs.RData`, `ComPlEx/all_expressed_genes.RData` | `scripts/ComPlEx/coexpressolog_tables.R` |
| `ComPlEx/Common_OG_genes_*`, `ComPlEx/Unique_OG_genes_*` | `scripts/ComPlEx/lineage_gene_sets.R` |
| `ComPlEx/ones_and_zeros_all.RData` | `scripts/ComPlEx/ones_and_zeros.R` |
| `ComPlEx/cliques/` (complete cliques, the conserved core, the clusters) | `scripts/ComPlEx/complete_cliques.R`; `scripts/ComPlEx/size_rule.R`; `scripts/ComPlEx/core_cliques.R`; `scripts/ComPlEx/clique_clusters.R` (with `clique_matrix.R`); manuscript numbering `scripts/ComPlEx/manuscript_cluster_map.R` |
| `loo_run/` | `scripts/validation/loo_task.R`, one task per left-out sample (`loo_run_task.sh`, an array job) |
| `cbf_check/promoters/` | `scripts/motifs/motif_pairs.R`, `scripts/motifs/promoter_windows.R`, `scripts/motifs/extract_promoters.py`, `scripts/motifs/check_start_codons.py` |
| `open/` tables | `scripts/deposit/export_open_formats.R`, `manuscript_clusters.R`, `de_calls.R`, `de_threshold_objects.R`, `core_size_columns.R`, `core_status_columns.R`, `core_network_flag.R`, `core_network_sif.R`, `samples_table.R`, `sample_runs_columns.R`, `gene_index.R`, `export_go_tables.R` (all in `scripts/deposit/`) |

Order for the core: `ones_and_zeros.R` and `complete_cliques.R`; `size_rule.R`; `core_cliques.R`; `clique_clusters.R`.

## Committed outputs

`results/` holds outputs of a run on version 7 of the deposit, for checking a run and for outputs that need inputs
outside the deposit (`results/sample_ena_runs.tsv`, `results/sequencing_depth.tsv`: network access to ENA). A run
rewrites them.

## The clique map

The interactive clique map is built in five steps, after `pixi run reproduce` (step 3 reads `DE/de_results.tsv`). RComPlEx is not in
`pixi.toml`; the first command installs version 0.7.1 from GitLab into a library of its own.

```
pixi run Rscript scripts/clique_map/install_rcomplex.R rcomplex_library
pixi run Rscript scripts/clique_map/01_convert_to_rcomplex.R . results/clique_map
pixi run Rscript scripts/clique_map/02_find_cliques.R results/clique_map rcomplex_library 8
pixi run Rscript scripts/clique_map/03_clique_network.R . results/clique_map rcomplex_library
pixi run Rscript scripts/clique_map/04_module_go.R . results/clique_map
pixi run Rscript scripts/clique_map/05_build_page.R . results/clique_map results/clique_map/page rcomplex_library
```

| Step | Script | Output in `results/clique_map/` |
|---|---|---|
| 1 | `scripts/clique_map/01_convert_to_rcomplex.R` | the 15 comparison tables of the deposit in the form RComPlEx reads (`run.rds`, 1.4 GB) |
| 2 | `scripts/clique_map/02_find_cliques.R` | the cliques of each orthogroup (`cliques.rds`); the last argument is the number of cores |
| 3 | `scripts/clique_map/03_clique_network.R` | the links and modules (`network.rds`, `network_nodes.tsv`) |
| 4 | `scripts/clique_map/04_module_go.R` | the GO terms of each module (`module_go/`; `module_go_tested.tsv` gives the number of families tested) |
| 5 | `scripts/clique_map/05_build_page.R` | the page (`page/clique_map.html`), which opens in a browser without a server; `page/map_genes.json`, the genes on the map |

The labels, links and definitions shown on the page are in `scripts/clique_map/map_config.json`. Step 3 uses a fixed random seed for the modules; step 4 repeats them with 20 other seeds.

The drought calls that step 5 reads are held in this repository. To make them again, after step 3, with the DESeq2 objects and DEG lists of van Zalen et al.
(2026, doi:10.17044/scilifelab.32593647):

```
pixi run Rscript scripts/clique_map/drought_calls.R <folder with dds_*.rda> <folder with DE_all_*_01_2L2FC.RData>
```
