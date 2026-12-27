#!/usr/bin/env Rscript
# Clique map, step 5 of 5.
# Writes clique_map.html (RComPlEx's exported network data in clique_map_template.html, with genes, DE
# calls, tool links and the article's sets). Every count in the text is computed here or read from the search.
# Inputs: network.rds, clique_search_log.tsv; run directory: DE/de_results.tsv, data/open/orthogroup_core_status.tsv, data/open/conserved_core.tsv;
#   module_go/module_go_all.tsv and module_go_tested.tsv (04_module_go.R);
#   map_config.json (links, labels, definitions); clique_map_template.html
#   data/clique_map/drought_calls.tsv.gz (drought calls of van Zalen et al. 2026 for the spruce and pine genes, from drought_calls.R)
# Outputs: clique_map.html; map_genes.json (genes on the map, per experiment); RCOMPLEX_LICENSE.md
# Usage: Rscript scripts/clique_map/05_build_page.R . results/clique_map results/clique_map/page <R library holding RComPlEx>
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; site <- a[3]; .libPaths(c(a[4], .libPaths())); suppressPackageStartupMessages({ library(RComPlEx); library(data.table); library(jsonlite) })
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))); rd <- function(p) paste(readLines(file.path(here, p), encoding = "UTF-8", warn = FALSE), collapse = "\n")
dir.create(site, showWarnings = FALSE, recursive = TRUE); C <- fromJSON(file.path(here, "map_config.json"), simplifyVector = FALSE); SP <- names(C$labels); TPS <- c("6h", "24h", "3d", "10d")
net <- readRDS(file.path(out, "network.rds")); n <- as.data.table(net$nodes); st <- fread(file.path(run, "data/open/orthogroup_core_status.tsv")); num <- function(x) format(x, big.mark = ",", trim = TRUE)

# RComPlEx's own export; its JSON is taken out unchanged
tmp <- tempfile(fileext = ".html"); export_clique_network(net, tmp, title = C$title); h <- paste(readLines(tmp, encoding = "UTF-8", warn = FALSE), collapse = "\n")
tp <- paste(readLines(system.file("network", "clique_network.html", package = "RComPlEx"), encoding = "UTF-8"), collapse = "\n"); q <- strsplit(sub("__TITLE__", C$title, tp, fixed = TRUE), "__DATA__", fixed = TRUE)[[1]]
stopifnot(length(q) == 2, startsWith(h, q[1])); end <- regexpr(substr(q[2], 1, 200), h, fixed = TRUE); json <- substr(h, nchar(q[1]) + 1, end - 1); stopifnot(validate(json), length(fromJSON(json)$nodes$id) == nrow(n))

de <- fread(file.path(run, "DE/de_results.tsv")); stopifnot(all(TPS %in% de$timepoint))
gl <- rbindlist(lapply(SP, function(s) data.table(species = s, gene = unique(unlist(strsplit(n[[s]][!is.na(n[[s]])], "/", fixed = TRUE))))))
x <- merge(gl[, .(timepoint = TPS), by = .(species, gene)], de, by = c("species", "gene", "timepoint"), all.x = TRUE); miss <- x[is.na(deg) & is.na(padj) & is.na(log2FoldChange), .N]
x[, call := fcase(is.na(padj), "n", deg == TRUE & log2FoldChange > 0, "u", deg == TRUE & log2FoldChange < 0, "d", default = "-")]; x[, timepoint := factor(timepoint, TPS)]; setorder(x, species, gene, timepoint)
dc <- x[, .(code = paste(call, collapse = "")), by = .(species, gene)]; stopifnot(all(nchar(dc$code) == 4)); cat("genes on the page:", nrow(gl), " gene-times without a DE row:", miss, " not testable:", sum(x$call == "n"), "\n")

all15 <- st[all15 == TRUE, OrthoGroup]; core <- st[core_status == "core", OrthoGroup]; w <- function(o) sum(o %in% n$orthogroup)
capped <- fread(file.path(out, "clique_search_log.tsv"))[grepl("max_cliques_per_group", warning), sum(orthogroups)]; limit <- as.integer(sub(".*max_cliques_per_group *: *int *([0-9]+).*", "\\1", grep("max_cliques_per_group", readLines(file.path(out, "clique_parameters.txt")), value = TRUE))); stopifnot(length(limit) == 1, !is.na(limit)); two <- net$edges$n_species == 2; P <- net$params
about <- c(
  sprintf("Each circle is a clique: genes of one orthogroup, one per genotype, that are co-expressologs of each other (false discovery rate below 0.1, the published co-expressologs). Overlapping cliques that share genes are merged, so a genotype can show more than one gene, and not every gene shown is linked to every other. The map holds %s cliques of %s orthogroups, found with RComPlEx (Hvidsten lab).", num(nrow(n)), num(uniqueN(n$orthogroup))),
  sprintf("Two cliques are linked when their expression profiles are alike. The correlation is computed in each genotype they share, over all samples, and averaged. Pairs are then ranked by mutual rank: how high each clique stands in the other's list of correlations. A link is kept when the pair is among the best %s%% of all clique pairs and its mean correlation is at least %s. Cliques must share three genotypes, or two when the smaller clique has only two (spruce and pine). %s of the %s links rest on two genotypes. Angiosperm-specific and conifer-specific cliques share no genotype, so they are never linked to each other.", format(100 * P$density), format(P$min_r), num(sum(two)), num(nrow(net$edges))),
  "Modules (M1, M2, ...) group linked cliques with similar profiles. They are an aid for browsing, not a result of the article, and some cliques change module when the calculation is repeated with another random seed. The lines drawn in a circle are means per sampling time, with each gene scaled to its own range, so the height of a line does not show the size of the response.",
  sprintf("Black outlines show the article's conserved core: %d orthogroups. A solid outline is the clique that represents the orthogroup in the article; a dashed outline is another clique of the same orthogroup. Grey dashed outlines show the rest of the %d orthogroups with a co-expressolog in all 15 comparisons, of which %d are on the map%s. For %d large orthogroups the search reached its limit of %s cliques and kept the best ones. The article and RComPlEx use different size limits for large orthogroups; the map does not redefine the core.", length(core), length(all15), w(all15), if (length(setdiff(all15, n$orthogroup))) sprintf(" (not on the map, because they have too many genes or no clique that fits a class: %s)", paste(setdiff(all15, n$orthogroup), collapse = ", ")) else "", capped, num(limit)),
  "The words after the class say why a group has no clique of its own: 'no orthologs', the other group has no gene in the orthogroup; 'not expressed', none of its genes is in a tested gene pair; 'paralog conserved' and 'paralog linked', its genes take part through other gene copies; 'no clique', its genes were tested but form no clique.")
stopifnot(w(core) == length(core), n[class == "angiosperm.specific", all(n_species == 4)], n[class == "conifer.specific", all(n_species == 2)])   # the texts below state these
about <- append(about, C$class_note)
de_text <- "Cold response uses the DE calls listed for each gene (adjusted P at most 0.05 and |log2FC| at least 1). A clique has a DE gene when at least one of its genes, in any genotype, is differentially expressed at one or more time points. The other cliques are kept in two groups: every gene could be tested at every time point, or at least one gene could not (no adjusted P), so a response may have been missed."
about <- append(about, de_text)
X <- list(n_core = unbox(length(core)), n_all15 = unbox(length(all15)), n_all15_map = unbox(w(all15)), class_note = unbox(C$class_note), de_text = unbox(de_text), sets = c("all cliques", sprintf("co-expressolog in all 15 comparisons (%d of %d)", w(all15), length(all15)), sprintf("conserved core (%d)", length(core))),
  set = as.integer(match(n$set, c("none", "all15", "core")) - 1L), rep = as.integer(n$representative), status = ifelse(n$core_status == "none", "", n$core_status), study = unbox(C$study), tools_base = unbox(C$tools_base), timepoints = c("6 h", "24 h", "3 d", "10 d"),
  genotypes = data.frame(key = SP, name = unlist(C$labels), experiment = unlist(C$experiments[SP]), row.names = NULL), genes = lapply(setNames(SP, SP), function(s) n[[s]]),
  de = lapply(setNames(SP, SP), function(s) { d <- dc[species == s]; as.list(setNames(d$code, d$gene)) }), class_text = lapply(C$class_text, unbox), about = about)
rp <- fread(file.path(run, 'data/open/conserved_core.tsv')); k <- match(n$orthogroup, rp$OrthoGroup)
X$repg <- lapply(setNames(SP, SP), function(s) ifelse(n$representative, rp[[s]][k], NA_character_)); for (s in SP) { z <- which(n$representative); stopifnot(all(mapply(function(g, v) g %in% strsplit(v, '/', fixed = TRUE)[[1]], X$repg[[s]][z], n[[s]][z]))) }
X$fig4 <- ifelse(n$orthogroup %in% core, rp$ManuscriptCluster[k], NA_integer_); stopifnot(!anyNA(X$fig4[n$orthogroup %in% core]))   # Fig. 4 numbering (scripts/deposit/manuscript_clusters.R)
# drought calls of van Zalen et al. for the spruce and pine genes of the map ("n": not testable, also when the gene has no row)
STG <- C$drought$stages; DX <- C$drought$datasets; dv <- as.data.table(read.delim(gzfile(file.path(run, "data/clique_map/drought_calls.tsv.gz"))))
stopifnot(setequal(unique(dv$condition), vapply(STG, `[[`, "", "key")), setequal(unique(dv$dataset), unlist(DX)), all(dv$call %in% c("u", "d", "-", "n")), !anyDuplicated(dv[, .(dataset, gene, condition)]))
dcode <- function(s) { g <- gl[species == s, gene]; m <- vapply(DX[[s]], function(e) { k <- CJ(gene = g, condition = vapply(STG, `[[`, "", "key"), sorted = FALSE); k[dv[dataset == e], call := i.call, on = .(gene, condition)]; k[is.na(call), call := "n"]; k[, paste(call, collapse = ""), by = gene]$V1 }, character(length(g)))
  setNames(lapply(seq_along(g), function(i) unname(m[i, ])), g) }
X$drought <- list(tissues = names(DX[[1]]), stages = lapply(STG, function(z) lapply(z, unbox)), note = unbox(C$drought$note), de = lapply(setNames(names(DX), names(DX)), dcode))
cat("drought calls, spruce and pine genes:", vapply(X$drought$de, length, 1L), "\n")
# GO terms of the modules: per annotation and module, the families tested and at most five terms
gt <- fread(file.path(out, "module_go/module_go_tested.tsv")); ga <- fread(file.path(out, "module_go/module_go_all.tsv"))[page == TRUE]; setorder(ga, annotation, module, padj, p, GO.ID)
stopifnot(setequal(unique(gt$annotation), names(C$go$annotations)), all(paste(ga$annotation, ga$module) %in% gt[tested == TRUE, paste(annotation, module)]), gt[, all(orthogroups == n[module > 0, uniqueN(orthogroup), by = module][order(module)]$V1), by = annotation]$V1)
X$go <- list(note = unbox(C$go$note), sets = lapply(names(C$go$annotations), function(s) list(name = unbox(C$go$annotations[[s]]), universe = unbox(gt[annotation == s, universe[1]]),
  modules = lapply(split(gt[annotation == s], by = "module"), function(z) list(families = unbox(z$orthogroups), annotated = unbox(z$annotated), tested = unbox(z$tested),
    terms = ga[annotation == s & module == z$module][seq_len(min(5L, .N)), .(id = GO.ID, term, k = in_module, K = in_universe, p = sprintf("%.1e", padj), weak = padj_size_matched >= 0.05)])))))
X$about <- append(X$about, sprintf(C$go$about, num(gt[annotation == "col0", universe[1]]), num(gt[annotation == "spruce", universe[1]])), after = 3)
cat("GO terms on the page:", sum(vapply(X$go$sets, function(s) sum(vapply(s$modules, function(m) nrow(m$terms), 1L)), 1L)), "\n")
X$de <- lapply(X$de, function(l) lapply(l, unbox)); stopifnot(!anyNA(X$set), all(net$classes %in% names(C$class_text)))
ex <- gsub("</", "<\\/", toJSON(X, na = "null", null = "null"), fixed = TRUE)
put <- function(s, k, v) { p <- strsplit(s, k, fixed = TRUE)[[1]]; stopifnot(length(p) >= 2); paste(p, collapse = v) }
page <- put(put(put(rd("clique_map_template.html"), "__TITLE__", C$title), "__DATA__", json), "__EXTRA__", ex); writeLines(page, file.path(site, "clique_map.html"), useBytes = TRUE)

# genes on the map, per experiment: exCompare reads this to decide where to show its link to the map
writeLines(toJSON(setNames(lapply(SP, function(s) sort(gl[species == s, gene])), unlist(C$experiments[SP]))), file.path(site, "map_genes.json"))

stopifnot(file.copy(file.path(here, "RCOMPLEX_LICENSE.md"), site, overwrite = TRUE))
f <- list.files(site, full.names = TRUE); print(data.frame(file = basename(f), MB = round(file.size(f) / 1e6, 2)))
