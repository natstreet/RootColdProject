#!/usr/bin/env Rscript
# Drought response of the Norway spruce and Scots pine genes on the clique map, from the companion conifer experiment
# (van Zalen et al. 2026, doi:10.64898/2026.08.03.742458), called as in that article: each drought level against 80% field
# capacity, DESeq2 Wald test, adjusted P < 0.01 and |log2 fold change| >= 2. The map shows these calls in a side panel.
# The genes called in each dataset must equal the DEG list deposited with that article; otherwise nothing is written.
# Inputs: the deposit of van Zalen et al. (doi:10.17044/scilifelab.32593647): <dds dir>/dds_<dataset>.rda and
#   <deg dir>/DE_all_<dataset>_01_2L2FC.RData for SDR, SDN (spruce roots, needles), PDR and PDN (pine roots, needles);
#   results/clique_map/network_nodes.tsv (03_clique_network.R)
# Output: data/clique_map/drought_calls.tsv.gz: dataset, gene, condition, call (u up, d down, - tested but not called at
#   these cut-offs, n no adjusted P). Genes without a fold change have no row; the page shows them as n
# Usage: Rscript scripts/clique_map/drought_calls.R <dds dir> <deg dir>
suppressPackageStartupMessages({ library(DESeq2); library(matrixStats); library(data.table) })
a <- commandArgs(TRUE); SETS <- c(SDR = "spruce", SDN = "spruce", PDR = "pine", PDN = "pine")
# the level names of the drought objects differ between spruce and pine; C2d, the stage after collapse, is 3 days in spruce and 2 days in pine
LEVEL <- c(FC60 = "FC60", `60.` = "FC60", FC40 = "FC40", `40.` = "FC40", FC30 = "FC30", `30.` = "FC30", FC30d7 = "FC30_7d", `30.7d` = "FC30_7d",
           Collapsed = "Collapsed", Collapse = "Collapsed", Collapsed2d = "C2d", C2d = "C2d", Rehydrated = "Rehydrated", Rehydrate = "Rehydrated")
getobj <- function(f) { e <- new.env(); load(f, envir = e); get(ls(e)[1], envir = e) }
n <- fread("results/clique_map/network_nodes.tsv", na.strings = "NA"); genes <- lapply(c(spruce = "spruce", pine = "pine"), function(s) unique(unlist(strsplit(n[[s]][!is.na(n[[s]])], "/", fixed = TRUE))))
tab <- rbindlist(lapply(names(SETS), function(k) {
  dds <- DESeq(getobj(file.path(a[1], sprintf("dds_%s.rda", k))), quiet = TRUE); f <- rowMedians(counts(dds, normalized = TRUE))
  d <- rbindlist(lapply(setdiff(resultsNames(dds), "Intercept"), function(cf) { lv <- sub("^(Condition|Level)_", "", sub("_vs_.*$", "", cf)); stopifnot(lv %in% names(LEVEL)); r <- results(dds, name = cf, filter = f)
    data.table(dataset = k, gene = rownames(r), condition = LEVEL[[lv]], log2fc = r$log2FoldChange, padj = r$padj) }))
  d[, deg := !is.na(padj) & padj < 0.01 & abs(log2fc) >= 2]; stopifnot(uniqueN(d$condition) == 7, setequal(d[deg == TRUE, unique(gene)], as.character(getobj(file.path(a[2], sprintf("DE_all_%s_01_2L2FC.RData", k))))))
  cat(k, "DEGs equal the deposited list:", d[deg == TRUE, uniqueN(gene)], "\n")
  d[!is.na(log2fc) & gene %in% genes[[SETS[[k]]]], .(dataset, gene, condition, call = fcase(is.na(padj), "n", deg & log2fc > 0, "u", deg & log2fc < 0, "d", default = "-"))] }))
dir.create("data/clique_map", showWarnings = FALSE, recursive = TRUE); setorder(tab, dataset, gene, condition); fwrite(tab, "data/clique_map/drought_calls.tsv.gz", sep = "\t"); print(tab[, .N, by = .(dataset, call)])
