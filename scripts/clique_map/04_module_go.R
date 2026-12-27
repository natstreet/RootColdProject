#!/usr/bin/env Rscript
# Clique map, step 4 of 5.
# GO terms (biological process) over-represented among the orthogroups of each module of the clique map.
#   unit       orthogroup; counted once per module
#   universe   orthogroups on the map whose clique genes of the genotype used have at least one biological-process term other than the root
#   study set  orthogroups with a clique in the module that itself holds a gene of this genotype with such a term; "no module" (0) is not tested
#   annotation an orthogroup carries a term when any of its clique genes does, after propagation (topGO, GO.db)
#   test       one-sided Fisher's exact test, terms with 5 to 500 orthogroups in the universe; Benjamini-Hochberg over
#              all tested modules x terms of one annotation, also those with no orthogroup of the module
#   run twice  Col-0 (Athal_go_ids.tsv) and Norway spruce (Picab02_go_ids.csv); a module with fewer than 20 annotated
#              orthogroups is "not tested" and is left out of the correction
#   checks     20 other seeds of the module search (modules matched by the largest Jaccard overlap of their cliques); a term is
#              kept only if significant in at least 80% of the seeds. Size-matched P (exact, deciles of
#              orthogroup size: the distinct genes in its cliques, an Arabidopsis gene found in Col-0 and Ost-0 once)
#   page       of a parent and child term carried by the same orthogroups of the module, the most specific one; then the smaller P
# Inputs: <out_dir>/network.rds; data/annotation/{Athal_go_ids.tsv,Picab02_go_ids.csv}; scripts/GO/go_table_utils.R (run directory)
# Outputs: <out_dir>/module_go/{module_go.tsv,module_go_all.tsv,module_go_tested.tsv,module_seeds.tsv}
# Usage: Rscript scripts/clique_map/04_module_go.R . results/clique_map
a <- commandArgs(TRUE); run <- normalizePath(a[1]); out <- normalizePath(a[2]); setwd(run); DIR <- "module_go"; ROOT <- "GO:0008150"
suppressPackageStartupMessages({ library(data.table); library(Matrix) }); source("scripts/GO/go_table_utils.R")
MIN_T <- 5L; MAX_T <- 500L; MIN_OG <- 20L; ALPHA <- 0.05; SEEDS <- 2:21; SHARE <- 0.8

# ---- the test, for one annotation and one assignment of cliques to modules
universe <- function(gene_sets, gene2go) {                     # gene_sets: named list, orthogroup -> genes; gene2go: only genes with a term below the root
  f <- lapply(gene_sets, function(g) unique(unlist(gene2go[intersect(g, names(gene2go))], use.names = FALSE))); f <- f[lengths(f) > 0]
  gl <- factor(rep(0:1, length.out = length(f))); names(gl) <- names(f)
  d <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl, annot = annFUN.gene2GO, gene2GO = f, nodeSize = 1))
  U <- sort(genes(d)); m <- genesInTerm(d); m <- m[lengths(m) >= MIN_T & lengths(m) <= MAX_T]
  sparseMatrix(i = match(unlist(m), U), j = rep(seq_along(m), lengths(m)), x = 1, dims = c(length(U), length(m)), dimnames = list(U, names(m)))
}
test_modules <- function(M, og, module) {                      # M: orthogroups x terms; og, module: one entry per clique
  U <- rownames(M); K <- colSums(M); mods <- sort(unique(module[module > 0]))
  n <- vapply(mods, function(k) sum(U %in% og[module == k]), 0L); mods <- mods[n >= MIN_OG]
  r <- rbindlist(lapply(mods, function(k) { s <- U %in% og[module == k]; x <- colSums(M[s, , drop = FALSE])
    data.table(module = k, GO.ID = colnames(M), in_module = as.integer(x), in_universe = as.integer(K), module_orthogroups = sum(s), universe_orthogroups = length(U),
               p = phyper(x - 1, K, length(U) - K, sum(s), lower.tail = FALSE)) }))
  r[, padj := p.adjust(p, "BH")][]
}

# ---- known answer: family f1 has six cliques in module 1. By cliques, term T looks enriched there (6 of 10); by orthogroups it is not (1 of 5).
toy <- local({ og <- c(rep("f1", 6), paste0("f", 2:5), paste0("f", 6:13)); md <- c(rep(1L, 10), rep(2L, 8)); U <- unique(og)
  M <- Matrix(matrix(as.numeric(U %in% c("f1", "f6", "f7", "f8", "f9")), ncol = 1, dimnames = list(U, "T")), sparse = TRUE); o <- MIN_OG; MIN_OG <<- 1L; r <- test_modules(M, og, md); MIN_OG <<- o
  list(ours = r[module == 1], by_clique = phyper(6 - 1, 10, 8, 10, lower.tail = FALSE)) })
stopifnot(toy$ours$in_module == 1L, toy$ours$module_orthogroups == 5L, abs(toy$ours$p - (1 - choose(8, 5) / choose(13, 5))) < 1e-12)
cat("known-answer test passed: orthogroup P", signif(toy$ours$p, 3), "; counting cliques would give", signif(toy$by_clique, 3), "\n")

# ---- data
net <- readRDS(file.path(out, "network.rds")); n <- as.data.table(net$nodes); e <- as.data.table(net$edges)
ok <- AnnotationDbi::Ontology(GO.db::GOTERM); BELOW <- setdiff(names(ok)[ok == "BP"], ROOT)   # biological-process terms other than the root
informative <- function(g2g) g2g[vapply(g2g, function(x) any(x %in% BELOW), TRUE)]             # genes with at least one of them
stopifnot(identical(names(informative(list(a = ROOT, b = c(ROOT, "GO:0006412"), c = "GO:0005634"))), "b"))
sp <- read.csv("data/annotation/Picab02_go_ids.csv"); ANN <- list(col0 = read_go_mapping("data/annotation/Athal_go_ids.tsv"), spruce = split(sp$go_id, sp$external_gene_name))
genes_of <- function(s) { x <- n[!is.na(get(s)), .(orthogroup, g = strsplit(get(s), "/", fixed = TRUE))]; lapply(split(x$g, x$orthogroup), function(v) unique(unlist(v))) }

cat("placeholders: cliques without a Col-0 gene", sum(is.na(n$col0)), ", without a spruce gene", sum(is.na(n$spruce)), "; cliques in no module", sum(n$module == 0), "\n")

# ---- modules with other seeds: the package's own step (Louvain on the links, weight r; at least min_module cliques; numbered by size)
modules <- function(seed) { set.seed(seed); g <- igraph::make_graph(as.vector(rbind(e$i, e$j)), n = nrow(n), directed = FALSE)
  m <- as.character(igraph::membership(igraph::cluster_louvain(g, weights = e$r))); z <- table(m); b <- names(z)[z >= net$params$min_module]; b <- b[order(-z[b])]; fifelse(m %in% b, match(m, b), 0L) }
seeds <- lapply(SEEDS, modules)
jac <- function(x, y) { t <- table(x, y); t / (outer(rowSums(t), colSums(t), `+`) - t) }
MAP <- rbindlist(lapply(seq_along(SEEDS), function(i) { keep <- n$module > 0 | seeds[[i]] > 0; J <- jac(factor(n$module[keep], 0:max(n$module)), factor(seeds[[i]][keep], 0:max(seeds[[i]])))[-1, -1, drop = FALSE]
  data.table(seed = SEEDS[i], module = seq_len(nrow(J)), matched = max.col(J, "first"), jaccard = round(apply(J, 1, max), 3)) }))
fwrite_ <- function(x, f) fwrite(x, file.path(out, DIR, f), sep = "\t", na = "NA", quote = FALSE); dir.create(file.path(out, DIR), showWarnings = FALSE)
fwrite_(MAP, "module_seeds.tsv"); print(MAP[, .(median_jaccard = median(jaccard), smallest = min(jaccard)), by = module])

res <- list(); tested <- list()
for (s in names(ANN)) {
  gs <- genes_of(s); A <- informative(ANN[[s]]); cat(s, "orthogroups with any annotated gene", sum(vapply(gs, function(g) any(g %in% names(ANN[[s]])), TRUE)), "\n"); M <- universe(gs, A); U <- rownames(M)
  has <- vapply(strsplit(n[[s]], "/", fixed = TRUE), function(g) any(g %in% names(A)), TRUE); og <- fifelse(has, n$orthogroup, NA_character_)   # placeholder: NA never matches a universe orthogroup
  stopifnot(all(U %in% n$orthogroup), !anyDuplicated(U), setequal(U, unique(og[has])))
  r <- test_modules(M, og, n$module); stopifnot(nrow(r) == uniqueN(r$module) * ncol(M), all(r$in_module <= pmin(r$in_universe, r$module_orthogroups)))
  tested[[s]] <- n[module > 0, .(orthogroups = uniqueN(orthogroup), with_gene = sum(unique(orthogroup) %in% names(gs)), annotated = sum(U %in% og[n$module == .BY$module])), by = module][order(module)][, `:=`(annotation = s, tested = annotated >= MIN_OG, universe = length(U), terms = ncol(M))]
  stopifnot(setequal(tested[[s]][tested == TRUE, module], r$module))
  # share of the seeds in which the matched module has the term
  hit <- matrix(0L, nrow(r), length(SEEDS)); for (i in seq_along(SEEDS)) { q <- test_modules(M, og, seeds[[i]]); k <- MAP[seed == SEEDS[i]]
    z <- q$padj[match(paste(k$matched[match(r$module, k$module)], r$GO.ID), paste(q$module, q$GO.ID))]; hit[, i] <- as.integer(!is.na(z) & z < ALPHA) }
  r[, seed_share := rowMeans(hit)]
  # size-matched P: families redrawn within deciles of the number of distinct clique genes of the orthogroup (all six genotypes)
  G <- c("col0", "ost0", "aspen", "birch", "spruce", "pine"); size <- n[, .(size = length(unique(unlist(lapply(G, function(g) { v <- get(g); unlist(strsplit(v[!is.na(v)], "/", fixed = TRUE)) }))))), by = orthogroup]
  sz <- size$size[match(U, size$orthogroup)]; b <- cut(sz, unique(quantile(sz, 0:10 / 10)), include.lowest = TRUE, labels = FALSE); L <- sort(unique(b)); Ns <- as.numeric(table(factor(b, L))); Ks <- vapply(L, function(l) colSums(M[b == l, , drop = FALSE]), numeric(ncol(M)))
  for (k in unique(r$module)) { i <- which(r$module == k); st <- U %in% og[n$module == k]; pos <- i[r$in_module[i] > 0]; w <- match(r$GO.ID[pos], colnames(M))
    set(r, i, "p_size_matched", 1); set(r, pos, "p_size_matched", size_matched_p(r$in_module[pos], Ks[w, , drop = FALSE], Ns, as.numeric(table(factor(b[st], L))))$p) }
  r[, padj_size_matched := p.adjust(p_size_matched, "BH")]; r[, annotation := s]
  # terms for the page: groups of related terms with the same orthogroups in the module are shown once
  r[, page := padj < ALPHA & seed_share >= SHARE]; anc <- as.list(GO.db::GOBPANCESTOR)
  for (k in unique(r$module)) { i <- which(r$module == k & r$page); if (length(i) < 2) next; st <- U %in% og[n$module == k]
    key <- apply(M[st, r$GO.ID[i], drop = FALSE] > 0, 2, function(v) paste(which(v), collapse = ",")); id <- r$GO.ID[i]; rel <- outer(seq_along(i), seq_along(i), Vectorize(function(x, y) key[x] == key[y] && id[x] %in% anc[[id[y]]]))   # x is an ancestor of y
    grp <- igraph::components(igraph::graph_from_adjacency_matrix(rel, "directed"), "weak")$membership; for (h in unique(grp)) { w <- which(grp == h); w <- w[!apply(rel[w, , drop = FALSE], 1, any)]; w <- w[order(r$p[i[w]], id[w])][1]; r[i[setdiff(which(grp == h), w)], page := FALSE] } }
  res[[s]] <- r
}
R <- rbindlist(res); R[, term := unname(AnnotationDbi::Term(GO.db::GOTERM[GO.ID]))]; R[, `:=`(significant = padj < ALPHA, kept = padj < ALPHA & seed_share >= SHARE)]
setcolorder(R, c("annotation", "module", "GO.ID", "term")); setorder(R, annotation, module, padj, p, GO.ID); TT <- rbindlist(tested); setcolorder(TT, c("annotation", "module"))
fwrite_(R, "module_go_all.tsv"); fwrite_(R[significant == TRUE], "module_go.tsv"); fwrite_(TT, "module_go_tested.tsv"); print(TT[, .(annotation, module, orthogroups, with_gene, annotated, tested, universe, terms)])
print(R[, .(significant = sum(significant), kept = sum(kept), kept_and_size_matched = sum(kept & padj_size_matched < ALPHA), page = sum(page)), by = .(annotation, module)])
