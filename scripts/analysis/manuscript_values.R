#!/usr/bin/env Rscript
# manuscript_values.R — the values quoted in the text of the article,
# each read at run time from the output of a script; nothing is typed in. One row per value: name, value, source (file and filter).
# Inputs (working tree, written by the run): results/core_stability_label.tsv, results/loo_stability/loo_unmodified_runs.tsv,
#   results/stability/{kept_lost_orthogroups,kept_lost_summary,kept_lost_logistic,timepoint_attribution}.tsv,
#   results/stability/{stable,sensitive}_string_{obs.txt,null.csv},
#   results/external_validation/{external_validation,external_validation_control}.tsv,
#   results/cluster_responses/{tests,random_gene_sets,genes_and_samples}.tsv (cluster_response_tests.R), results/orthogroup_sizes_all.tsv and results/orthogroup_size_rule.tsv (near-core),
#   data/TranscriptionFactors/TF_col0.RData, the col0 comparison tables, results/cbf_check/ (cold_motif_check.R)
#   string_obs.txt, string_null.csv, Figure1_panel_values.tsv, results/{common_orthogroups,a1_rewiring_duplication,aspen_timepoint_degs}.tsv,
#   tables/{TableS1_commonDEG_GO_classic,conifer_only_defence_summary}.tsv, data/pseudo_family_null/null_summary.tsv
# Output: results/manuscript_values.tsv. Usage (working tree): Rscript scripts/analysis/manuscript_values.R
suppressPackageStartupMessages(library(data.table))
V <- list(); add <- function(name, value, source) V[[length(V) + 1]] <<- data.table(name = name, value = as.character(value), source = source)
S <- "results/stability"
lab <- fread("results/core_stability_label.tsv")
add("core_orthogroups", nrow(lab), "results/core_stability_label.tsv: rows")
for (st in c("stable", "sample-sensitive")) add(paste0("core_", st), lab[core_status == st, .N], paste0("core_stability_label.tsv: core_status == ", st))
unmodified <- fread("results/loo_stability/loo_unmodified_runs.tsv")
add("unmodified_comparisons_reproduced", unmodified[pairs_unmatched == 0 & max_rel_diff < 1e-9, .N], "loo_unmodified_runs.tsv: pairs_unmatched == 0 & max_rel_diff < 1e-9")
kl <- fread(file.path(S, "kept_lost_orthogroups.tsv"))
for (cl in sort(unique(kl$cluster))) { add(sprintf("cluster%d_orthogroups", cl), kl[cluster == cl, .N], "kept_lost_orthogroups.tsv: by cluster")
  add(sprintf("cluster%d_stable", cl), kl[cluster == cl & core_status == "core", .N], "kept_lost_orthogroups.tsv: by cluster, core_status == core") }
add("de3_stable", kl[core_status == "core" & de_members >= 3, .N], "kept_lost_orthogroups.tsv: de_members >= 3, stable")
add("de3_sensitive", kl[core_status == "sample-sensitive" & de_members >= 3, .N], "kept_lost_orthogroups.tsv: de_members >= 3, sample-sensitive")
sm <- fread(file.path(S, "kept_lost_summary.tsv"))
add("de3_fisher_p", signif(sm[quantity == "DE_in_at_least_3_genotypes", p], 3), "kept_lost_summary.tsv: DE_in_at_least_3_genotypes")
for (q in c("complete_cliques", "mean_expr", "median_base_p", "de_members")) {
  add(paste0(q, "_median_stable"), signif(sm[quantity == q, kept_median], 3), paste0("kept_lost_summary.tsv: ", q))
  add(paste0(q, "_median_sensitive"), signif(sm[quantity == q, lost_median], 3), paste0("kept_lost_summary.tsv: ", q))
  add(paste0(q, "_wilcoxon_p"), signif(sm[quantity == q, p], 3), paste0("kept_lost_summary.tsv: ", q)) }
add("orthologous_detail", sm[quantity == "orthology_class", detail], "kept_lost_summary.tsv: orthology_class")
lg <- fread(file.path(S, "kept_lost_logistic.tsv"))
for (i in 2:nrow(lg)) { add(paste0("logistic_", lg$term[i], "_estimate"), signif(lg$estimate[i], 3), "kept_lost_logistic.tsv")
  add(paste0("logistic_", lg$term[i], "_p"), signif(lg$p[i], 3), "kept_lost_logistic.tsv") }
ta <- fread(file.path(S, "timepoint_attribution.tsv"))[core_status == "sample-sensitive", .(rate = sum(losses) / sum(pair_tests)), by = left_out_genotype]
for (g in ta$left_out_genotype) add(paste0("loss_rate_sensitive_leftout_", g), round(ta[left_out_genotype == g, rate], 3), "timepoint_attribution.tsv: sample-sensitive, by left-out genotype")
for (st in c("stable", "sensitive")) { o <- as.integer(readLines(file.path(S, paste0(st, "_string_obs.txt")))); nl <- fread(file.path(S, paste0(st, "_string_null.csv")))$null
  add(paste0("string_", st, "_within_pairs"), o, paste0(st, "_string_obs.txt")); add(paste0("string_", st, "_null_mean"), round(mean(nl), 1), paste0(st, "_string_null.csv"))
  add(paste0("string_", st, "_fold"), round(o / mean(nl), 2), "obs / null mean"); add(paste0("string_", st, "_p"), signif((sum(nl >= o) + 1) / (length(nl) + 1), 3), "empirical, (k + 1) / (N + 1)") }
o <- as.integer(readLines("string_obs.txt")); nl <- fread("string_null.csv")$null                  # Fig. S4b: all core clusters
add("string_all_within_pairs", o, "string_obs.txt"); add("string_all_null_mean", round(mean(nl), 1), "string_null.csv")
add("string_all_fold", round(o / mean(nl), 2), "obs / null mean"); add("string_all_p", signif((sum(nl >= o) + 1) / (length(nl) + 1), 3), "empirical, (k + 1) / (N + 1)")
ctl <- fread("results/external_validation/external_validation_control.tsv")
add("external_control_fold", round(ctl$fold, 2), "external_validation_control.tsv"); add("external_control_p", signif(ctl$p, 3), "external_validation_control.tsv")
ev <- fread("results/external_validation/external_validation.tsv")[members_definition == "representative"]
source("scripts/ComPlEx/cluster_roles.R"); KR <- c(cd = cluster_of("cell_division"), tr = cluster_of("translation"))   # by role
for (st in c("stable", "sensitive", "all")) for (cl in c(sprintf("cluster_%d", KR[["tr"]]), "all_clusters")) for (se in c("calixto_up", "calixto_all_de", "zhao_cbf", "jia_cbf")) {
  r <- ev[stratum == st & cluster == cl & set == se]
  add(sprintf("ext_%s_%s_%s", st, cl, se), sprintf("%d/%d; expected %.2f; fold %.2f; q %.2g; %s", r$overlap, r$members, r$expected, r$fold, r$q, r$call),
      "external_validation.tsv: representative members") }
add("external_universe", unique(ev$universe), "external_validation.tsv: universe")
# cold responses of the clusters (Fig. 5, Fig. S5, Table S4): the change, its 95% confidence interval and adjusted P of every main comparison, then the counts and checks the text quotes
rt <- fread("results/cluster_responses/tests.tsv"); KN <- c(translation = KR[["tr"]], cell_division = KR[["cd"]], epidermal_root_hair = cluster_of("epidermal_root_hair")); DF <- "translation - cell_division"
RF <- "cluster_responses/tests.tsv"; short <- c("against control" = "response", "tree minus Arabidopsis" = "tree_minus_arabidopsis", "translation minus cell division" = "shift", "companion: mean of stress levels against control" = "companion", "companion: translation minus cell division" = "companion_shift")
rm_ <- rt[analysis == "main"]; for (i in seq_len(nrow(rm_))) { r <- rm_[i]; add(paste(c(short[[r$test]], if (r$cluster != DF) paste0("cluster", KN[[r$cluster]]), gsub(" ", "_", r$group), if (!startsWith(r$test, "companion")) r$contrast), collapse = "_"),
  sprintf("%.2f (95%% CI %.2f to %.2f), adjusted P %.2g: %s", r$estimate, r$lower, r$upper, r$P_adj, r$direction), paste0(RF, ": main")) }
for (t in names(short)) add(paste0("comparisons_", short[[t]]), rm_[test == t, .N], paste0(RF, ": main, number of comparisons"))
gs <- fread("results/cluster_responses/genes_and_samples.tsv"); for (k in names(KN)) add(sprintf("cluster%d_core_orthogroups", KN[[k]]), unique(gs[cluster == k, orthogroups]), "cluster_responses/genes_and_samples.tsv")
for (g in unique(gs$genotype)) add(paste0("samples_per_timepoint_", g), unique(gs[genotype == g, samples_per_time_point]), "cluster_responses/genes_and_samples.tsv: control/6h/24h/3d/10d")
cs <- rm_[startsWith(test, "companion")]; own <- cs[samples_shared == "none"]                   # series without samples of this study
add("companion_series", cs[, uniqueN(group)], RF); add("companion_series_without_shared_samples", own[, uniqueN(group)], paste0(RF, ": samples_shared == none"))
add("companion_series_shift_towards_translation", paste(own[cluster == DF & direction == "higher", group], collapse = "; "), paste0(RF, ": samples_shared == none, translation - cell_division higher"))
for (k in names(KN)) for (w in c("rose", "fell", "maintained")) add(sprintf("companion_cluster%d_%s", KN[[k]], w), paste(own[cluster == k & direction == w, group], collapse = "; "), paste0(RF, ": samples_shared == none"))
for (k in names(KN)) add(sprintf("companion_cluster%d_fell_shared_controls", KN[[k]]), paste(cs[cluster == k & direction == "fell" & samples_shared != "none", group], collapse = "; "), paste0(RF, ": samples_shared != none"))
uv <- rt[analysis == "unequal variances"]; for (i in which(rm_$test == "against control" & rm_$P_adj < 0.05)) { r <- rm_[i]; u <- uv[cluster == r$cluster & group == r$group & contrast == r$contrast]
  add(sprintf("unequal_variances_cluster%d_%s_%s", KN[[r$cluster]], r$group, r$contrast), if (is.na(u$P)) "not tested (fewer than three samples)" else sprintf("%.2f, adjusted P %.2g", u$estimate, u$P_adj), paste0(RF, ": unequal variances")) }
rs <- fread("results/cluster_responses/random_gene_sets.tsv"); for (i in seq_len(nrow(rs))) { r <- rs[i]; if (rm_[test == "against control" & cluster == r$cluster & group == r$group & contrast == r$contrast, P_adj < 0.05])
  add(sprintf("random_sets_cluster%d_%s_%s", KN[[r$cluster]], r$group, r$contrast), sprintf("change %.2f; random sets %.2f (%.2f to %.2f); share as far from their median %.3f", r$observed, r$random_median, r[["random_2.5"]], r[["random_97.5"]], r$share_as_far_from_median), "cluster_responses/random_gene_sets.tsv") }
an <- rt[startsWith(analysis, "genes by annotation")]; for (v in unique(an$analysis)) { v_ <- gsub("[^a-z]+", "_", v)                 # how the main results look with genes chosen by annotation alone
  for (k in names(KN)) add(sprintf("%s_cluster%d_changed", v_, KN[[k]]), paste(an[analysis == v & test == "against control" & cluster == k & P_adj < 0.05, sprintf("%s %s %+.2f", group, contrast, estimate)], collapse = "; "), paste0(RF, ": ", v))
  add(paste0(v_, "_shift"), paste(an[analysis == v & cluster == DF & P_adj < 0.05, sprintf("%s %s %+.2f", group, contrast, estimate)], collapse = "; "), paste0(RF, ": ", v)) }
# near-core and its orthogroups with an Arabidopsis TF among the Col-0 genes ComPlEx tested
sz <- fread("results/orthogroup_sizes_all.tsv"); sr <- fread("results/orthogroup_size_rule.tsv")
nc <- setdiff(sz[eligible == TRUE & all15 == TRUE, OrthoGroup], sr[has_complete_clique == TRUE, OrthoGroup])
add("near_core_orthogroups", length(nc), "orthogroup_sizes_all.tsv all15, without a complete clique (orthogroup_size_rule.tsv)")
ldd <- function(f) { e <- new.env(); load(f, envir = e); as.data.table(get(ls(e)[1], e)) }
tfc <- unique(ldd("data/TranscriptionFactors/TF_col0.RData")$Gene_ID)
tst <- unique(rbindlist(lapply(list.files("data/ComPlEx/PairwiseComparisons", "^comparison-col0-.*-table[.]RData$", full.names = TRUE),
  function(f) ldd(f)[OrthoGroup %in% nc, .(OrthoGroup, gene = Species1)])))
add("near_core_with_col0_tf", tst[gene %in% tfc, uniqueN(OrthoGroup)], "near-core orthogroups with a tested Col-0 gene in TF_col0.RData")
# CBF / cold-panel promoter check
cc <- fread("results/cbf_check/cold_motif_control.tsv")
add("cbf_control_odds_ratio", sprintf("%.2f (95%% CI %.2f-%.2f); %d/%d vs %d/%d", cc$odds_ratio, cc$ci_low, cc$ci_high, cc$fg_with, cc$fg_genes, cc$bg_with, cc$bg_genes), "cold_motif_control.tsv")
add("cbf_control_zhao_presence_agreement", cc$presence_agreement, "cold_motif_control.tsv")
ce <- fread("results/cbf_check/cold_motif_enrichment.tsv")
for (g in unique(ce$genotype)) { r <- ce[genotype == g & motif == "DRE_CRT"]
  add(paste0("cbf_core_dre_", g), sprintf("%d/%d; OR %.2f (95%% CI %.2f-%.2f); q %.2g; %s", r$fg_with, r$fg_genes, r$odds_ratio, r$ci_low, r$ci_high, r$q, r$call), "cold_motif_enrichment.tsv") }
add("cbf_panel_min_q", signif(min(ce$q), 3), "cold_motif_enrichment.tsv: all 30 tests")
add("cbf_panel_enriched_tests", ce[call == "enriched", .N], "cold_motif_enrichment.tsv")
cb <- fread("results/cbf_check/cbf_genes_status.tsv")
add("cbf1_3_orthogroup_status", paste(unique(paste(cb$OrthoGroup, cb$core_status)), collapse = "; "), "cbf_genes_status.tsv")
# duplication and response direction, and the aspen DEG counts
a1 <- fread("results/a1_rewiring_duplication.tsv")
add("a1_paralogue_opposed", sprintf("%d/%d", a1$paralogue_opposed, a1$paralogue_total), "a1_rewiring_duplication.tsv")
add("a1_orthologue_opposed", sprintf("%d/%d", a1$orthologue_opposed, a1$orthologue_total), "a1_rewiring_duplication.tsv")
add("a1_fisher", sprintf("OR %.2f (95%% CI %.2f-%.2f), P %.2g", a1$fisher_or, a1$fisher_ci_low, a1$fisher_ci_high, a1$fisher_p), "a1_rewiring_duplication.tsv")
add("a1_adjusted", sprintf("coefficient %.2f, P %.2g", a1$adjusted_coef, a1$adjusted_p), "a1_rewiring_duplication.tsv")
add(sprintf("a1_cluster%d_opposed", a1$cell_division_cluster), sprintf("%d/%d", a1$cell_division_opposed, a1$cell_division_with_direction), "a1_rewiring_duplication.tsv"); add("a1_verdict", a1$verdict, "a1_rewiring_duplication.tsv")
ad <- fread("results/aspen_timepoint_degs.tsv")
for (i in seq_len(nrow(ad))) add(paste0("aspen_degs_", ad$timepoint[i]), ad$study_degs[i],
  "aspen_timepoint_degs.tsv: the study's DEG call (lfcThreshold 0, padj <= 0.05, |log2FC| >= 1); DE results and lfc0 list agree")
# the study's call must not be confused with the two-fold-null test: at some time point they must differ
stopifnot(any(ad$study_degs != ad$twofold_null_padj_below_0.05))
# Fig. 1a: orthogroups expressed in all 12 condition sets (Results, first paragraph)
f1 <- fread("Figure1_panel_values.tsv"); stopifnot(f1[panel == "a", .N] == 1)
add("fig1a_common_orthogroups", f1[panel == "a", count], "Figure1_panel_values.tsv: panel a")
rng <- function(v) sprintf("%.1f-%.1f%%", min(v), max(v))                       # every Fig. 1 / Table S1 number the text quotes
add("fig1b_share_range", rng(f1[panel == "b", percent]), "Figure1_panel_values.tsv: panel b, percent over genotypes")
for (ct in unique(f1[panel == "c", category])) add(paste0("fig1c_", gsub("[^a-z]+", "_", tolower(ct)), "_range"), rng(f1[panel == "c" & category == ct, percent]),
  sprintf("Figure1_panel_values.tsv: panel c, %s, percent over genotypes", ct))
add("fig1d_share_range", rng(f1[panel == "d", percent]), "Figure1_panel_values.tsv: panel d, percent over genotypes")
co <- fread("results/common_orthogroups.tsv"); cv <- setNames(co$value, co$quantity)
add("common_deg_orthogroups", cv[["common_orthogroups"]], "common_orthogroups.tsv: DEG in all six genotypes (deposited gene-to-orthogroup map)")
add("common_deg_orthogroups_ge20_genes", sprintf("%d (%.1f%%)", as.integer(cv[["common_with_at_least_20_genes"]]), cv[["common_pct_at_least_20_genes"]]), "common_orthogroups.tsv")
add("all_six_orthogroups_ge20_genes", sprintf("%d of %d (%.1f%%)", as.integer(cv[["of_those_with_at_least_20_genes"]]), as.integer(cv[["orthogroups_with_genes_in_all_six_genotypes"]]), cv[["of_those_pct_at_least_20_genes"]]), "common_orthogroups.tsv")
t1 <- fread("tables/TableS1_commonDEG_GO_classic.tsv")
add("tableS1_terms", nrow(t1), "TableS1_commonDEG_GO_classic.tsv: rows (padj < 0.05)")
add("tableS1_top_terms", paste(head(t1[order(padj, GO.ID)], 6)[, sprintf("%s (%s, padj %.2g)", Term, GO.ID, padj)], collapse = "; "), "TableS1_commonDEG_GO_classic.tsv: six lowest padj")
# unrelated-partner null (Fig. S4a legend)
nu <- fread("data/pseudo_family_null/null_summary.tsv")
for (i in seq_len(nrow(nu))) add(sprintf("null_unrelated_%s", nu$statistic[i]),
  sprintf("observed %d; null mean %.2f, range %d-%d, %d replicates; P %.2g; %.1f-fold", nu$observed[i], nu$null_mean[i], nu$null_min[i], nu$null_max[i],
          nu$replicates[i], nu$P[i], nu$fold[i]), "data/pseudo_family_null/null_summary.tsv (pseudo_family_summary.R)")
# conifer-only defence (Discussion sentence)
cd <- fread("tables/conifer_only_defence_summary.tsv")
for (i in seq_len(nrow(cd))) { cf <- cd$conifer[i]
  add(sprintf("hr_%s_gene_level", cf), sprintf("%d genes, %d orthogroups, padj %.2g", cd$gene_level_study_genes[i], cd$gene_level_orthogroups[i], cd$gene_level_padj[i]), "conifer_only_defence_summary.tsv")
  add(sprintf("hr_%s_family_level", cf), sprintf("%d of %d families, padj %.2g, size-matched %.2g", cd$family_level_study_families[i], cd$family_level_background_families[i], cd$family_level_padj[i], cd$family_level_padj_size_matched[i]), "conifer_only_defence_summary.tsv")
  add(sprintf("hr_%s_in_nlr_families", cf), sprintf("%d/%d", cd$study_genes_in_nlr_families[i], cd$study_genes[i]), "conifer_only_defence_summary.tsv: Pfam domain sets")
  add(sprintf("hr_%s_in_nlr_families_ext", cf), sprintf("%d/%d", cd$study_genes_in_nlr_families_ext[i], cd$study_genes[i]), "conifer_only_defence_summary.tsv: extended Pfam NLR models") }
out <- rbindlist(V); fwrite(out, "results/manuscript_values.tsv", sep = "\t"); cat(nrow(out), "values written\n")
