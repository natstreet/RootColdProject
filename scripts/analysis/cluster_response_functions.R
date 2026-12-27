# Functions for testing whether the transcript level of a gene cluster changed during the cold treatment, with samples (not genes) as replicates.
# Sourced by scripts/companion/companion_sample_scores.R and scripts/analysis/cluster_response_tests.R.

col_median <- function(M) unname(matrixStats::colMedians(M))
# One score per sample and cluster: each gene minus its mean over the samples; per orthogroup the median of its genes; per cluster the median of its orthogroups.
#   V: matrix genes x samples; G: data.frame(cluster, OrthoGroup, gene). Genes missing from V are an error.
cluster_scores <- function(V, G) {
  G <- unique(G[, c("cluster", "OrthoGroup", "gene")]); stopifnot(!anyNA(G), all(G$gene %in% rownames(V)), !anyDuplicated(rownames(V)))
  X <- V[G$gene, , drop = FALSE]; X <- X - rowMeans(X); id <- paste(G$cluster, G$OrthoGroup, sep = "\r")
  og <- t(vapply(split(seq_len(nrow(X)), id), function(i) col_median(X[i, , drop = FALSE]), numeric(ncol(X))))
  k <- sub("\r.*$", "", rownames(og))
  s <- vapply(split(seq_len(nrow(og)), k), function(i) col_median(og[i, , drop = FALSE]), numeric(ncol(V)))
  rownames(s) <- colnames(V); s
}
# Group means and one common variance (the residual variance of a linear model of y on the groups).
oneway <- function(y, g) { g <- factor(g, unique(g)); stopifnot(length(y) == length(g), !anyNA(y)); n <- tapply(y, g, length); m <- tapply(y, g, mean)
  df <- length(y) - nlevels(g); list(n = c(n), mean = c(m), s2 = sum((y - m[g])^2) / df, df = df) }
# A weighted sum of group means (weights w named by group) with its 95% interval and two-sided P.
contrast1 <- function(f, w) { stopifnot(all(names(w) %in% names(f$mean)), abs(sum(w)) < 1e-9); est <- sum(w * f$mean[names(w)])
  v <- f$s2 * sum(w^2 / f$n[names(w)]); wrap(est, v, f$df) }
wrap <- function(est, v, df) { h <- qt(0.975, df) * sqrt(v); data.frame(estimate = est, se = sqrt(v), df = df, lower = est - h, upper = est + h, P = 2 * pt(-abs(est) / sqrt(v), df)) }
against <- function(f, level, control) contrast1(f, setNames(c(1, -1), c(level, control)))
# Change in one genotype minus the mean change of the reference genotypes; each genotype keeps its own variance (Welch-Satterthwaite degrees of freedom).
against_reference <- function(f, refs, level, control) {
  part <- function(x, k) { c <- against(x, level, control); c(est = k * c$estimate, v = k^2 * c$se^2, df = x$df) }
  p <- rbind(part(f, 1), do.call(rbind, lapply(refs, part, k = -1 / length(refs)))); wrap(sum(p[, "est"]), sum(p[, "v"]), sum(p[, "v"])^2 / sum(p[, "v"]^2 / p[, "df"])) }
# Unequal variances: Welch test of one time point against the control; NA where a group has fewer than three samples.
welch <- function(y, g, level, control) { a <- y[g == level]; b <- y[g == control]
  if (min(length(a), length(b)) < 3) return(data.frame(estimate = mean(a) - mean(b), se = NA, df = NA, lower = NA, upper = NA, P = NA))
  va <- var(a) / length(a); vb <- var(b) / length(b); wrap(mean(a) - mean(b), va + vb, (va + vb)^2 / (va^2 / (length(a) - 1) + vb^2 / (length(b) - 1))) }
# How a change is described: induced or repressed ("rose", "fell") where the adjusted P is below 0.05; maintained where the 95% interval lies within +-bound (log2).
verdict <- function(P_adj, estimate, lower, upper, bound = 0.5) ifelse(P_adj < 0.05, ifelse(estimate > 0, "rose", "fell"), ifelse(lower >= -bound & upper <= bound, "maintained", "no clear change"))
# The object of an R data file that holds one object.
load_one <- function(f) { e <- new.env(); load(f, envir = e); get(ls(e)[1], e) }
# Genes of the translation, cell-division and epidermal/root-hair clusters. clique: every gene of a genotype in any complete clique of the orthogroup;
# representative: the member of the orthogroup's representative clique. core: the conserved-core orthogroups with their manuscript cluster number.
# Needs scripts/ComPlEx/cluster_roles.R and scripts/ComPlEx/clique_matrix.R.
tested_cluster_genes <- function() {
  roles <- c("translation", "cell_division", "epidermal_root_hair"); number <- setNames(vapply(roles, cluster_of, 1), roles); role_of <- setNames(roles, number)
  core <- data.table::as.data.table(readRDS("data/ComPlEx/cliques/conserved_genes_COMPLETE_filtered.RDS")); hm <- load_one("data/ComPlEx/cliques/clique_HMcluster_list.rda")
  map <- utils::read.delim("data/ComPlEx/cliques/manuscript_cluster_map.tsv"); core$number <- map$manuscript_cluster[match(hm$Cluster[match(core$cliqueID, hm$ID)], map$analysis_cluster)]
  stopifnot(!anyNA(core$number), !anyDuplicated(core$OrthoGroup)); core$cluster <- unname(role_of[as.character(core$number)])
  clique <- data.table::as.data.table(clique_genes_by_genotype()); clique <- clique[!is.na(clique$gene) & clique$gene != "", ]
  clique$cluster <- core$cluster[match(clique$OrthoGroup, core$OrthoGroup)]; clique <- clique[!is.na(clique$cluster), ]
  species <- c("col0", "ost0", "aspen", "birch", "spruce", "pine")
  representative <- data.table::rbindlist(lapply(species, function(s) data.table::data.table(OrthoGroup = core$OrthoGroup, genotype = s, gene = core[[s]], cluster = core$cluster)))
  list(number = number, core = core, clique = clique, representative = representative[!is.na(representative$cluster), ])
}
