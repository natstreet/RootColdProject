#!/bin/bash
# reproduce_figures_tables.sh: run the scripts of the figures, supplementary tables and quoted values, in order, in one
# working directory that holds this repository's files plus the unpacked deposit (data/). Each script's output goes to
# the working directory (figures and their value files; Figs 2 and 5: figures/), tables/ or results/; each script's console output is kept in logs/.
#
# Inputs besides data/ (see REPRODUCE.md):
#   - the two STRING v12 A. thaliana files for Fig. S4b, in the working directory
#     (3702.protein.links.detailed.v12.0.txt.gz, 3702.protein.aliases.v12.0.txt.gz, from https://string-db.org);
#   - optional, to rerun four steps from their raw inputs instead of the copies in data/ (their outputs are committed):
#       HR_DOMAINS_INPUTS="<Pfam-A.hmm> <spruce proteins .fa.gz> <pine proteins .fa.gz>"  hmmscan of the NLR families
#       COMPANION_DDS=<folder>          the DESeq2 objects of the companion conifer experiment (van Zalen et al. 2026, doi:10.17044/scilifelab.32593647)
#       EXTERNAL_TABLES=<folder>        the published supplementary tables behind the A. thaliana cold gene sets
#       CORE_NEIGHBOURHOODS=run         recompute data/ComPlEx/core_neighbourhoods/ (15 runs of core_neighbourhoods.R)
#   - WORKED_EXAMPLE: the orthogroup of Fig. S1 (default OG0005042).
#
# Usage: bash scripts/reproduce_figures_tables.sh <working dir> [Rscript with DESeq2]
#   RSCRIPT: the Rscript to use (default: Rscript on the PATH). The second argument names an Rscript with DESeq2 for the
#   DESeq2 steps (default: the same). FIG4_CAPTIONS=none draws Fig. 4 without block captions.
set -euo pipefail
W=$1; R=${RSCRIPT:-Rscript}; RD=${2:-$R}
cd "$W"; mkdir -p logs tables results
run() { local name=$1; shift; echo "== $name"; if "$@" > "logs/$name.log" 2>&1; then tail -3 "logs/$name.log"; else echo "FAILED: $name (logs/$name.log)"; tail -5 "logs/$name.log"; exit 1; fi; }
run genotype_colours      $R scripts/figures/genotype_colours.R
run differential_expr     $RD scripts/DE/differential_expression.R                        # DE/de_results.tsv and the per-timepoint lists
run med_expression        $R scripts/expression/med_expression.R                          # per-timepoint VST medians (Figs 1, 4, S1 and the clusters)
run cluster_numbering     $R scripts/ComPlEx/manuscript_cluster_map.R --numbering            # manuscript cluster numbering (scripts/ComPlEx/cluster_numbering.tsv)
run og_summary            $R scripts/DE/og_summary.R                                        # genotypes with a gene and with a DEG, per orthogroup
run common_orthogroups    $R scripts/validation/common_orthogroups.R
run TableS1               $R scripts/GO/make_TableS1.R
run TableS2               $R scripts/GO/make_TableS2.R
run size_rule             $R scripts/ComPlEx/size_rule.R                                   # the even-odds size rule; read by Table S3
run conifer_only          $R scripts/GO/conifer_only_go.R results/conifer_only            # conifer-only co-expressologs
if [ -n "${HR_DOMAINS_INPUTS:-}" ]; then
  run hr_domains          $R scripts/analysis/hr_family_domains.R results/hr_family_domains results/conifer_only $HR_DOMAINS_INPUTS
else echo "== hr_domains: HR_DOMAINS_INPUTS not set; results/hr_family_domains copied from data/hr_family_domains"; mkdir -p results/hr_family_domains; cp data/hr_family_domains/*.tsv results/hr_family_domains/; fi
run conifer_defence       $R scripts/deposit/conifer_defence_tables.R                      # the conifer-only defence values
run TableS3               $R scripts/GO/tableS3_arabidopsis.R tables/arabidopsis            # one test per cluster on the Col-0 annotation
run TableS3_install       bash -c 'cp tables/arabidopsis/TableS3_family_level.tsv tables/TableS3_cliqueClusterGO_classic.tsv && cp tables/arabidopsis/TableS3_gene_level.tsv tables/TableS3_gene_level.tsv && cp tables/arabidopsis/Table_S3.xlsx tables/Table_S3.xlsx && cp tables/arabidopsis/annotation_coverage.tsv tables/TableS3_annotation_coverage.tsv && cp tables/arabidopsis/annotation_coverage_summary.tsv tables/TableS3_annotation_coverage_summary.tsv && echo "Table S3 = Col-0 annotation, family level; gene level in tables/TableS3_gene_level.tsv"'
run Fig1                  $R scripts/figures/make_Fig1.R
run Fig2                  $R scripts/figures/make_Fig2.R
run Fig3                  $R scripts/figures/make_Fig3.R
run paralogue_agreement   $R scripts/analysis/paralogue_agreement.R results              # drawn on Fig. 4
if [ "${FIG4_CAPTIONS:-family_level}" = none ]; then
  run Fig4                $R scripts/figures/make_Fig4.R none
else
  run Fig4_captions       $R scripts/figures/fig4_captions_family_level.R tables/TableS3_cliqueClusterGO_classic.tsv Fig4_captions_family_level.tsv 2
  run Fig4                $R scripts/figures/make_Fig4.R Fig4_captions_family_level.tsv
fi
run size_flag             $R scripts/validation/orthogroup_size_flag.R
run hog_N1msa             $R scripts/analysis/hog_clique_consistency.R data/orthofinder/N1_msa.tsv results/hog_N1msa data/orthofinder/Orthogroups.tsv
run orthology_class       $R scripts/analysis/orthology_class.R results/hog_N1msa data/orthofinder/msa_trees
run loo_score             $R scripts/validation/loo_stability_score.R data/loo_run results/loo_stability   # leave-one-sample-out test
run stability_label       $R scripts/analysis/core_stability_label.R                                     # sample-stability label
run Fig6                  $R scripts/figures/make_Fig6.R                                   # TF cliques
run FigS2                 $R scripts/figures/make_FigS2.R
run FigS3                 $R scripts/figures/make_FigS3.R
run FigS6                 $R scripts/figures/make_FigS6.R                                  # CBF co-expressologs
run tf_clique_directions  $RD scripts/analysis/tf_clique_directions.R
run core_response         $R scripts/analysis/core_response_patterns.R
run a1_rewiring           $R scripts/analysis/a1_rewiring_duplication.R                   # duplication and response direction
run aspen_degs            $R scripts/analysis/aspen_timepoint_degs.R                      # aspen DEGs per time point
mkdir -p results/cluster_responses
if [ -n "${COMPANION_DDS:-}" ]; then                                                       # scores of the companion conifer samples from their DESeq2 objects
  run companion_scores    $RD scripts/companion/companion_sample_scores.R "$COMPANION_DDS" results/cluster_responses/companion_sample_scores.tsv
else echo "== companion_scores: COMPANION_DDS not set; copied from data/companion_scores"; cp data/companion_scores/companion_sample_scores.tsv results/cluster_responses/; fi
run cluster_responses     $R scripts/analysis/cluster_response_tests.R results/cluster_responses/companion_sample_scores.tsv results/cluster_responses   # cold responses of the clusters
run Fig5                  $R scripts/figures/make_Fig5.R
run FigS5                 $R scripts/figures/make_FigS5.R                                  # companion conifers
run TableS4               $R scripts/analysis/make_TableS4.R
run orthology_tables      $R scripts/analysis/orthology_class_tables.R
if [ "${CORE_NEIGHBOURHOODS:-}" = run ]; then                                              # 15 genotype pairs; genome-wide mutual-rank matrices (HPC)
  for pr in col0-ost0 col0-aspen col0-birch col0-spruce col0-pine ost0-aspen ost0-birch ost0-spruce ost0-pine aspen-birch aspen-spruce aspen-pine birch-spruce birch-pine spruce-pine; do
    run core_neighbourhoods_$pr $R scripts/ComPlEx/core_neighbourhoods.R ${pr%-*} ${pr#*-}; done
else echo "== core_neighbourhoods: CORE_NEIGHBOURHOODS not set; data/ComPlEx/core_neighbourhoods/ as committed"; fi
run core_modules          $R scripts/analysis/core_module_directions.R 3
WX=${WORKED_EXAMPLE:-OG0005042}
run FigS1                 $R scripts/figures/make_FigS1.R "$WX"
run worked_example        $R scripts/analysis/worked_example_table.R "$WX" "results/worked_example_$WX.tsv"
run cluster_profiles      $R scripts/analysis/cluster_profiles.R data/open results/cluster_profiles
run core_clusters         $R scripts/validation/make_core_clusters.R
run string_validation     $R scripts/validation/string_external_validation.R
run string_by_cluster     $R scripts/validation/string_by_cluster.R
run FigS4                 $R scripts/figures/make_FigS4.R                                  # panel a: data/pseudo_family_null (run on an HPC cluster)
run kept_lost             $R scripts/validation/stability_kept_lost.R results/stability
run timepoints            $R scripts/validation/stability_timepoint_attribution.R data/loo_run results/stability
run string_stable         $R scripts/validation/string_external_validation.R results/stability/stable_core_clusters.tsv results/stability/stable
run string_sensitive      $R scripts/validation/string_external_validation.R results/stability/sensitive_core_clusters.tsv results/stability/sensitive
if [ -n "${EXTERNAL_TABLES:-}" ]; then
  run external_sets       $R scripts/validation/external_gene_sets.R "$EXTERNAL_TABLES" "$EXTERNAL_TABLES" results/external_validation/sets
else echo "== external_sets: EXTERNAL_TABLES not set; gene sets copied from data/external_gene_sets"; mkdir -p results/external_validation/sets; cp data/external_gene_sets/*.tsv results/external_validation/sets/; fi
run external_test         $R scripts/validation/external_validation_test.R results/external_validation/sets/external_gene_sets.tsv results/stability/kept_lost_orthogroups.tsv results/external_validation
run paralogue_switch      $R scripts/analysis/paralogue_switching.R
run cold_motif_check      $R scripts/motifs/cold_motif_check.R data/cbf_check/promoters scripts/motifs/cold_panel_motifs.tsv results/external_validation/sets/external_gene_sets.tsv data/open/orthogroup_core_status.tsv results/cbf_check
run ga_biosynthesis       $R scripts/analysis/ga_biosynthesis_check.R                     # GA biosynthesis paragraph
run manuscript_values     $R scripts/analysis/manuscript_values.R
echo "all scripts finished"
