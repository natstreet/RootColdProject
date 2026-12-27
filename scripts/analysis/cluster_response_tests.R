#!/usr/bin/env Rscript
# cluster_response_tests.R: did the translation, cell-division and epidermal/root-hair clusters of the conserved core change during the cold treatment?
# (Fig. 5, Fig. S5, Table S4.) Samples are the replicates. Each sample has one score per cluster: every gene minus its mean over the genotype's samples,
# the median of the clique genes of each orthogroup, and the median of the orthogroups. Tests:
#   against control                 each cold time point against the control, per genotype and cluster (linear model with time point as a factor)
#   tree minus Arabidopsis          the change in a tree minus the mean change of Col-0 and Ost-0, each genotype with its own variance
#   translation minus cell division the same test on the difference between the two scores
#   companion: ...                  the companion conifer experiment: the mean of the stress levels of a series against its control
# P values are Benjamini-Hochberg adjusted within each test. The checks repeat the tests with unequal variances, without two birch samples of lower
# quality, with genes chosen by Gene Ontology annotation, and with the representative clique members only in the companion data. Random gene sets of
# similar expression show how much an arbitrary set of genes of the same size changes.
# Usage (repository root with the deposited data in place): Rscript scripts/analysis/cluster_response_tests.R <companion sample scores> <output folder>
# Outputs: sample_scores.tsv, tests.tsv (every comparison), random_gene_sets.tsv, annotation_genes.tsv, genes_and_samples.tsv
suppressPackageStartupMessages(library(data.table))
source("scripts/analysis/cluster_response_functions.R"); source("scripts/ComPlEx/cluster_roles.R"); source("scripts/ComPlEx/clique_matrix.R")
args <- commandArgs(TRUE); companion_file <- args[1]; OUT <- args[2]; stopifnot(!is.na(companion_file), !is.na(OUT)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, f) fwrite(x, file.path(OUT, f), sep = "\t", na = "NA", quote = FALSE)
GENOTYPES <- c("col0", "ost0", "aspen", "birch", "spruce", "pine"); TREES <- GENOTYPES[3:6]; TIMES <- c("6h", "24h", "3d", "10d"); CONTROL <- "control"
DIFFERENCE <- "translation - cell_division"
# ---- expression, sample time points, cluster genes
expression <- lapply(setNames(nm = GENOTYPES), function(s) { d <- fread(sprintf("data/expression/%s_root_cold_stress_expression.txt", s)); m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; m })
samples <- fread("data/open/samples.tsv")
time_of <- lapply(setNames(nm = GENOTYPES), function(s) { t <- samples$timepoint[match(colnames(expression[[s]]), samples$sample_id)]; stopifnot(!anyNA(t)); t })
cluster_genes <- tested_cluster_genes(); core <- cluster_genes$core; clique <- cluster_genes$clique; CLUSTERS <- names(cluster_genes$number)
pairs <- as.data.table(load_one("data/ComPlEx/all_expressed_genes.RData"))                     # genes that pass the ComPlEx expression filter
expressed <- lapply(setNames(nm = GENOTYPES), function(s) unique(c(pairs[Species1 == s, GeneSpecies1], pairs[Species2 == s, GeneSpecies2]))); rm(pairs)
counts <- clique[, .(orthogroups = uniqueN(OrthoGroup), genes = uniqueN(gene)), by = .(genotype, cluster)]
counts <- merge(counts, rbindlist(lapply(GENOTYPES, function(s) data.table(genotype = s, samples = ncol(expression[[s]]), samples_per_time_point = paste(table(factor(time_of[[s]], c(CONTROL, TIMES))), collapse = "/")))))
for (s in GENOTYPES) stopifnot(all(clique[genotype == s, gene] %in% rownames(expression[[s]])))
save_table(counts, "genes_and_samples.tsv")
# ---- the three tests of this study, for one score matrix per genotype (samples x clusters)
score_of <- function(s, genes, without = character()) cluster_scores(expression[[s]][, !colnames(expression[[s]]) %in% without, drop = FALSE], as.data.frame(genes))
run_tests <- function(scores, times, analysis) {
  fit <- lapply(setNames(nm = GENOTYPES), function(s) lapply(setNames(nm = colnames(scores[[1]])), function(k) oneway(scores[[s]][, k], times[[s]])))
  row <- function(test, k, s, t, x) data.table(analysis = analysis, test = test, cluster = k, group = s, contrast = t, n_treated = sum(times[[s]] == t), n_control = sum(times[[s]] == CONTROL), x)
  o <- list()
  for (k in colnames(scores[[1]])) for (s in GENOTYPES) for (t in TIMES) o[[length(o) + 1]] <- row("against control", k, s, t, against(fit[[s]][[k]], t, CONTROL))
  for (k in colnames(scores[[1]])) for (s in TREES) for (t in TIMES) o[[length(o) + 1]] <- row("tree minus Arabidopsis", k, s, t, against_reference(fit[[s]][[k]], list(fit$col0[[k]], fit$ost0[[k]]), t, CONTROL))
  for (s in GENOTYPES) { f <- oneway(scores[[s]][, "translation"] - scores[[s]][, "cell_division"], times[[s]]); for (t in TIMES) o[[length(o) + 1]] <- row("translation minus cell division", DIFFERENCE, s, t, against(f, t, CONTROL)) }
  o <- rbindlist(o); o[, P_adj := p.adjust(P, "BH"), by = test]; o[]
}
scores <- lapply(setNames(nm = GENOTYPES), function(s) score_of(s, clique[genotype == s])); main <- run_tests(scores, time_of, "main")
save_table(rbindlist(lapply(GENOTYPES, function(s) data.table(genotype = s, sample = rownames(scores[[s]]), timepoint = time_of[[s]], scores[[s]]))), "sample_scores.tsv")
stopifnot(main[test == "against control", .N] == 72, main[test == "tree minus Arabidopsis", .N] == 48, main[test == "translation minus cell division", .N] == 24)
results <- list(main)
# ---- check: unequal variances (a group needs at least three samples)
unequal <- list()
for (k in CLUSTERS) for (s in GENOTYPES) for (t in TIMES) unequal[[length(unequal) + 1]] <- data.table(analysis = "unequal variances", test = "against control", cluster = k, group = s, contrast = t,
  n_treated = sum(time_of[[s]] == t), n_control = sum(time_of[[s]] == CONTROL), welch(scores[[s]][, k], time_of[[s]], t, CONTROL))
unequal <- rbindlist(unequal); unequal[, P_adj := p.adjust(P, "BH")]; results$unequal <- unequal
# ---- check: without two birch samples of lower quality (10 d; the smallest shares of reads counted on genes and the lowest correlations with the
# other samples of their time point; chosen from these measures, not from the scores)
LOWER_QUALITY <- c("Bp1.05", "Bp2.05"); kept <- !colnames(expression$birch) %in% LOWER_QUALITY; stopifnot(sum(!kept) == 2); scores_b <- scores; time_b <- time_of
scores_b$birch <- score_of("birch", clique[genotype == "birch"], LOWER_QUALITY); time_b$birch <- time_of$birch[kept]; results$birch <- run_tests(scores_b, time_b, "without two birch samples")
# ---- check: genes chosen by annotation. An orthogroup belongs to a set when at least half of its expressed Arabidopsis genes have the GO term. In Arabidopsis
# the genes with the term are used, in the trees every expressed gene of the orthogroup. The annotation file lists the terms given directly to a gene;
# the second rule also counts the more specific terms (go_terms_with_descendants.R).
GO_TERM <- c(translation = "GO:0003735", cell_division = "GO:0051301", epidermal_root_hair = "GO:0048765")
annotation <- fread("data/annotation/Athal_go_ids.tsv", header = FALSE, col.names = c("gene", "go")); annotation <- annotation[, .(go = unlist(strsplit(go, ","))), by = gene]
orthogroup <- unique(fread("data/open/gene_orthogroup_map.tsv", select = c("Ortholog_Group", "gene"))); orthogroup <- unique(orthogroup[grepl("^OG[0-9]+$", Ortholog_Group), .(OrthoGroup = Ortholog_Group, gene)]); stopifnot(!anyDuplicated(orthogroup$gene))
arabidopsis <- orthogroup[gene %in% c(expressed$col0, expressed$ost0)]; specific <- fread("data/annotation/go_terms_with_descendants.tsv"); stopifnot(all(GO_TERM %in% specific$term))
by_annotation <- list()
for (r in c("term itself", "term or more specific")) for (k in names(GO_TERM)) {
  terms <- if (r == "term itself") GO_TERM[[k]] else specific[term == GO_TERM[[k]], term_or_more_specific]; with_term <- annotation[go %in% terms, unique(gene)]
  chosen <- arabidopsis[, .(share = mean(gene %in% with_term)), by = OrthoGroup][share >= 0.5, OrthoGroup]
  for (s in GENOTYPES) { g <- orthogroup[OrthoGroup %in% chosen & gene %in% expressed[[s]]]; if (s %in% c("col0", "ost0")) g <- g[gene %in% with_term]
    by_annotation[[length(by_annotation) + 1]] <- data.table(rule = r, cluster = k, go_id = GO_TERM[[k]], genotype = s, g) }
}
by_annotation <- rbindlist(by_annotation); by_annotation[, in_core := OrthoGroup %in% core$OrthoGroup]; save_table(by_annotation, "annotation_genes.tsv")
for (r in unique(by_annotation$rule)) for (v in c("with", "without")) { g <- by_annotation[rule == r]; if (v == "without") g <- g[in_core == FALSE]
  results[[paste(r, v)]] <- run_tests(lapply(setNames(nm = GENOTYPES), function(s) score_of(s, g[genotype == s])), time_of, sprintf("genes by annotation (%s), %s core orthogroups", r, v)) }
# ---- check: 1,000 random gene sets of similar expression (each gene replaced by a gene of the same tenth of mean expression)
set.seed(4); random <- list()
for (s in GENOTYPES) { m <- expression[[s]]; pool <- intersect(expressed[[s]], rownames(m)); average <- rowMeans(m); limits <- quantile(average[pool], seq(0, 1, 0.1)); limits[c(1, 11)] <- c(-Inf, Inf)
  tenth <- setNames(cut(average, limits, labels = FALSE), names(average)); pool <- split(pool, tenth[pool])
  for (k in CLUSTERS) { g <- unique(clique[genotype == s & cluster == k, .(cluster, OrthoGroup, gene)]); gene_tenth <- tenth[g$gene]
    change <- vapply(seq_len(1000), function(i) { r <- g; for (x in unique(gene_tenth)) r$gene[gene_tenth == x] <- sample(pool[[x]], sum(gene_tenth == x))
      y <- tapply(cluster_scores(m, as.data.frame(r))[, 1], time_of[[s]], mean); y[TIMES] - y[[CONTROL]] }, numeric(4))
    observed <- main[test == "against control" & cluster == k & group == s][match(TIMES, contrast), estimate]; middle <- apply(change, 1, median)
    random[[paste(s, k)]] <- data.table(cluster = k, group = s, contrast = TIMES, observed = observed, random_median = middle, random_2.5 = apply(change, 1, quantile, 0.025), random_97.5 = apply(change, 1, quantile, 0.975),
      share_as_far_from_median = rowMeans(abs(change - middle) >= abs(observed - middle))) } }
save_table(rbindlist(random), "random_gene_sets.tsv")
# ---- companion conifer experiment: 12 series of a tissue and a stress; one linear model per tissue and experiment
cold <- function(p) paste0(p, TIMES); series <- list(); NONE <- "none"
add_series <- function(object, species, tissue, stress, control, levels, shared) series[[length(series) + 1]] <<- list(object = object, name = paste(species, tissue, stress), control = control, levels = levels, shared = shared)
for (o in c("SCR", "SCN", "PCR", "PCN")) for (stress in c("5C", "-5C")) { root <- endsWith(o, "R")
  add_series(o, if (startsWith(o, "S")) "spruce" else "pine", if (root) "root" else "needle", stress, "20C_0h", cold(if (stress == "5C") "5C_" else "neg5C_"), if (!root) NONE else if (stress == "5C") "all" else "control samples") }
for (o in c("SDR", "SDN")) add_series(o, "spruce", if (o == "SDR") "root" else "needle", "drought", "80%", c("60%", "40%", "30%", "30%7d", "Collapse", "C2d"), NONE)
for (o in c("PDR", "PDN")) add_series(o, "pine", if (o == "PDR") "root" else "needle", "drought", "FC80", c("FC60", "FC40", "FC30", "FC30d7", "Collapsed", "Collapsed2d"), NONE)
companion <- fread(companion_file, colClasses = c(sample = "character", level = "character"))
companion_tests <- function(set, analysis) { o <- list()
  for (q in series) { d <- companion[genes == set & object == q$object]; stopifnot(all(c(q$control, q$levels) %in% d$level)); d[, (DIFFERENCE) := translation - cell_division]
    weight <- c(setNames(rep(1 / length(q$levels), length(q$levels)), q$levels), setNames(-1, q$control))
    for (k in c(CLUSTERS, DIFFERENCE)) o[[length(o) + 1]] <- data.table(analysis = analysis, test = if (k == DIFFERENCE) "companion: translation minus cell division" else "companion: mean of stress levels against control",
      cluster = k, group = q$name, contrast = "mean of stress levels", n_treated = sum(d$level %in% q$levels), n_control = sum(d$level == q$control), contrast1(oneway(d[[k]], d$level), weight), samples_shared = q$shared) }
  o <- rbindlist(o); o[, P_adj := p.adjust(P, "BH"), by = test]; o[] }
results$companion <- companion_tests("all clique genes", "main"); results$representative <- companion_tests("representative genes", "representative clique members only")
stopifnot(results$companion[cluster != DIFFERENCE, .N] == 36, results$companion[cluster == DIFFERENCE, .N] == 12)
results <- rbindlist(results, fill = TRUE); results[, direction := ifelse(is.na(P_adj), NA, verdict(P_adj, estimate, lower, upper))]
results[test == "tree minus Arabidopsis" | cluster == DIFFERENCE, direction := ifelse(P_adj < 0.05, ifelse(estimate > 0, "higher", "lower"), "no clear difference")]
save_table(results, "tests.tsv"); cat("comparisons:", nrow(results), "written to", OUT, "\n")
