#!/usr/bin/env Rscript
# Clique map, step 3 of 5.
# Links the cliques by profile similarity with RComPlEx clique_network() at its defaults (density 0.002, min_r 0.5,
# min_species 3, min_module 10), without shifts or sample alignment. Two shared genotypes are enough when the smaller clique has only two. Link correlations use all samples; the profiles
# stored for drawing are the mean per sampling time (control, 6 h, 24 h, 3 d, 10 d).
# Inputs: cliques.rds; run directory: data/expression/*.txt (VST), data/open/samples.tsv,
#   data/open/orthogroup_core_status.tsv, data/open/conserved_core.tsv (representative cliques), DE/de_results.tsv,
#   data/annotation/gene_aliases_20140331.txt (Col-0 symbols, first per locus)
# Outputs: network.rds, network_nodes.tsv, network_parameters.txt and the check tables check_*.tsv
# Usage: Rscript scripts/clique_map/03_clique_network.R . results/clique_map <R library holding RComPlEx>
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; .libPaths(c(a[3], .libPaths())); f <- function(p) file.path(run, p); o <- function(p) file.path(out, p)
suppressPackageStartupMessages({ library(RComPlEx); library(data.table) })
CL <- list(angiosperm = c("col0", "ost0", "aspen", "birch"), conifer = c("spruce", "pine")); SP <- unlist(CL, use.names = FALSE)
TIMES <- c("control", "6h", "24h", "3d", "10d"); MAX_NODES <- 12000L; SEED <- 1L; SEED2 <- 2L
W <- function(x, p) fwrite(x, o(p), sep = "\t", na = "NA", quote = FALSE)
cq <- readRDS(o("cliques.rds")); st <- fread(f("data/open/orthogroup_core_status.tsv")); core <- fread(f("data/open/conserved_core.tsv"))
stopifnot(st[core_status == "core", .N] == nrow(core), setequal(st[core_status == "core", OrthoGroup], core$OrthoGroup))
slot <- function(x) strsplit(x, "/", fixed = TRUE)

# ---- node labels: symbol of the node's own Col-0 genes ----
al <- fread(f("data/annotation/gene_aliases_20140331.txt"), sep = "\t", quote = ""); setnames(al, 1:2, c("locus", "symbol")); al <- al[symbol != ""][!duplicated(toupper(locus))]
symof <- function(g) { s <- al$symbol[match(toupper(g), toupper(al$locus))]; fifelse(is.na(s) | toupper(s) == toupper(g), "", s) }
sy <- lapply(slot(cq$col0), function(g) if (all(is.na(g))) character(0) else setdiff(unique(symof(g)), ""))
cq$Name <- vapply(sy, function(s) if (length(s)) s[1] else NA_character_, ""); cq$Symbol <- vapply(sy, function(s) if (length(s)) paste(s, collapse = "/") else NA_character_, ""); cq$Description <- NA_character_; cq$n_merged <- as.integer(cq$n_merged)

ex <- lapply(setNames(SP, SP), function(s) { d <- fread(f(sprintf("data/expression/%s_root_cold_stress_expression.txt", s)), sep = "\t"); m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; m })
sm <- fread(f("data/open/samples.tsv")); sm <- sm[species %in% SP]; stopifnot(all(sm$timepoint %in% TIMES))
for (s in SP) stopifnot(setequal(colnames(ex[[s]]), sm[species == s, sample_id]))
lay <- expression_layout(ex, samples = data.frame(dataset = sm$species, sample = sm$sample_id, replicate = as.character(sm$replicate), x = match(sm$timepoint, TIMES), stage = sm$timepoint),
  replicates = "mean", stage_names = TIMES, stage_colours = c(control = "#9E9E9E", `6h` = "#C9DAEE", `24h` = "#7BADD3", `3d` = "#3A73B5", `10d` = "#12306B"), clades = CL,
  clade_colours = c(angiosperm = "#E08214", conifer = "#1B7837"), labels = c(col0 = "Col-0", ost0 = "Ost-0", aspen = "Aspen", birch = "Birch", spruce = "Spruce", pine = "Pine"))

u <- unique_cliques(cq[cq$subclass != "flat", ]); cat("rows from find_cliques:", nrow(cq), " nodes (no gene in two nodes):", nrow(u), "\n")
if (nrow(u) > MAX_NODES) stop("more than ", MAX_NODES, " nodes: use a computer with more memory")
t0 <- Sys.time(); net <- clique_network(cq, ex, layout = lay, density = 0.002, min_r = 0.5, min_species = 3L, min_module = 10L, unique = TRUE, seed = SEED, align = FALSE, shift = FALSE)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n"); n <- as.data.table(net$nodes); e <- as.data.table(net$edges); stopifnot(identical(n$clique_id, u$clique_id))
net2 <- clique_network(cq, ex, density = 0.002, min_r = 0.5, min_species = 3L, min_module = 10L, unique = TRUE, seed = SEED2, align = FALSE, shift = FALSE, verbose = FALSE)

# ---- the paper's sets, and the node holding each representative clique ----
n[, core_status := st$core_status[match(orthogroup, st$OrthoGroup)]]; n[is.na(core_status), core_status := "none"]
n[, set := fcase(core_status == "core", "core", core_status %in% c("near-core", "set aside by size"), "all15", default = "none")]
holds <- function(tab, k) which(tab$orthogroup == core$OrthoGroup[k] & Reduce(`&`, lapply(SP, function(s) vapply(slot(tab[[s]]), function(g) core[[s]][k] %in% g, TRUE))))
rp <- rbindlist(lapply(seq_len(nrow(core)), function(k) { i <- holds(n, k); j <- holds(cq, k)
  data.table(OrthoGroup = core$OrthoGroup[k], cliqueID = core$cliqueID[k], nodes_of_orthogroup = sum(n$orthogroup == core$OrthoGroup[k]), node = if (length(i)) n$clique_id[i[1]] else NA_character_,
             node_subclass = if (length(i)) n$subclass[i[1]] else NA_character_, module = if (length(i)) n$module[i[1]] else NA_integer_, in_find_cliques_as = paste(unique(cq$subclass[j]), collapse = "+")) }))
W(rp, "check_representatives.tsv"); n[, representative := clique_id %in% rp$node]
cat("core orthogroups with a node holding the representative:", sum(!is.na(rp$node)), "of", nrow(rp), "; with any node:", sum(rp$nodes_of_orthogroup > 0), "\n")

# ---- DE genes per node ----
de <- fread(f("DE/de_results.tsv")); dg <- de[deg == TRUE, unique(paste(species, gene))]
dn <- sapply(SP, function(s) vapply(slot(n[[s]]), function(g) sum(paste(s, g) %in% dg), 0L)); ang <- rowSums(dn[, CL$angiosperm]); con <- rowSums(dn[, CL$conifer]); n[, `:=`(de_angiosperm = ang, de_conifer = con)]
W(n[, .(nodes = .N, with_DE_gene = sum(ang[.I] + con[.I] > 0), share = round(mean(ang[.I] + con[.I] > 0), 3), with_DE_in_both = sum(ang[.I] > 0 & con[.I] > 0), share_both = round(mean(ang[.I] > 0 & con[.I] > 0), 3)), by = class], "check_DE_per_class.tsv")

# ---- links by class, and as a share of eligible pairs by number of shared genotypes ----
pr <- sapply(SP, function(s) !is.na(n[[s]])) * 1L; sh <- tcrossprod(pr); nsz <- rowSums(pr); need <- pmin(3L, outer(nsz, nsz, pmin)); ut <- upper.tri(sh)
elig <- table(factor(sh[ut & sh >= need & sh > 0], 1:6)); kept <- table(factor(e$n_species, 1:6)); W(data.table(shared_genotypes = 1:6, eligible_pairs = as.numeric(elig), links = as.numeric(kept), share = signif(as.numeric(kept) / as.numeric(elig), 3))[eligible_pairs > 0], "check_links_by_shared_genotypes.tsv"); rm(sh, need, ut)
lk <- e[, .(a = n$class[i], b = n$class[j])]; lk[, c("a", "b") := .(pmin(a, b), pmax(a, b))]; W(lk[, .(links = .N), by = .(a, b)][order(-links)], "check_links_by_class.tsv")
W(n[, .(nodes = .N, linked = sum(degree > 0), in_module = sum(module > 0)), by = .(class, subclass)][order(class, subclass)], "check_nodes_by_class.tsv")
W(dcast(n, class + subclass ~ core_status, value.var = "clique_id", fun.aggregate = length), "check_status_by_class.tsv")

# ---- link correlations recomputed directly from the VST matrices, without RComPlEx functions ----
z1 <- function(s, x) { m <- ex[[s]][strsplit(x, "/", fixed = TRUE)[[1]], , drop = FALSE]; colMeans(t(scale(t(m)))) }
r1 <- function(i, j) { s <- SP[!is.na(unlist(n[i, ..SP])) & !is.na(unlist(n[j, ..SP]))]; v <- vapply(s, function(k) cor(z1(k, n[[k]][i]), z1(k, n[[k]][j])), 0); c(tanh(mean(atanh(pmin(pmax(v, -0.999), 0.999)))), length(s)) }
set.seed(7); q <- e[sample(.N, 200)]; h <- t(mapply(r1, q$i, q$j)); d <- abs(h[, 1] - q$r); cat("200 links recomputed: max |difference in r|", signif(max(d), 2), "; shared genotypes equal:", all(h[, 2] == q$n_species), "; smallest r", round(min(e$r), 3), "\n"); stopifnot(max(d) < 1e-8, all(h[, 2] == q$n_species), min(e$r) >= 0.5)

# ---- modules with another seed ----
m2 <- net2$nodes$module; tb <- table(n$module[n$module > 0], factor(m2[n$module > 0])); best <- colnames(tb)[max.col(tb, "first")]
same <- best[match(n$module, as.integer(rownames(tb)))] == as.character(m2); same[n$module == 0] <- m2[n$module == 0] == 0
cat("seed 2: modules", max(n$module), "->", max(m2), "; links identical:", identical(net$edges[, 1:2], net2$edges[, 1:2]), "; nodes changing module:", sum(!same), "of", nrow(n), "(", round(100 * mean(!same), 1), "% ); among nodes in a module:", sum(!same & n$module > 0), "of", sum(n$module > 0), "\n")
W(n[, .(nodes = .N, core_nodes = sum(core_status == "core"), core_orthogroups = uniqueN(orthogroup[core_status == "core"]), representatives = sum(representative), changed_with_seed2 = sum(!same[.I])), by = module][order(module)], "check_core_by_module.tsv")
W(n[, c("clique_id", "orthogroup", "class", "subclass", "n_species", "missing_species", SP, "n_merged", "degree", "module", "Name", "Symbol", "core_status", "set", "representative", "de_angiosperm", "de_conifer"), with = FALSE], "network_nodes.tsv")
net$nodes <- as.data.frame(n); saveRDS(net, o("network.rds")); print(net)
writeLines(c(readLines(o("clique_parameters.txt")), paste(names(net$params), unlist(net$params), sep = " = "), paste("seed for the stability check =", SEED2), "align = FALSE", "shift = FALSE"), o("network_parameters.txt"))
