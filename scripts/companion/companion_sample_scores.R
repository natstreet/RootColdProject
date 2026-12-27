#!/usr/bin/env Rscript
# companion_sample_scores.R: the score of each core cluster in every sample of the companion Norway spruce and Scots pine experiment (Fig. S5, Table S4).
# Input: the DESeq2 objects of van Zalen et al. (2026, doi:10.17044/scilifelab.32593647), dds_{SCR,SCN,SDR,SDN,PCR,PCN,PDR,PDN}.rda (first letter: spruce or pine; second: cold or drought;
# third: root or needle). Their counts are variance-stabilised per object. A score is made as in cluster_response_functions.R, once from every clique gene
# of the conifer and once from the representative clique member of each orthogroup only (column genes).
# Usage (repository root with the deposited data in place): Rscript scripts/companion/companion_sample_scores.R <folder with the DESeq2 objects> <output file>
suppressPackageStartupMessages({ library(data.table); library(DESeq2) })
source("scripts/analysis/cluster_response_functions.R"); source("scripts/ComPlEx/cluster_roles.R"); source("scripts/ComPlEx/clique_matrix.R")
args <- commandArgs(TRUE); dds_folder <- args[1]; out <- args[2]; stopifnot(!is.na(dds_folder), !is.na(out)); dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
genes <- tested_cluster_genes()
gene_sets <- list(`all clique genes` = genes$clique, `representative genes` = genes$representative)
rows <- list()
for (object in c("SCR", "SCN", "PCR", "PCN", "SDR", "SDN", "PDR", "PDN")) {
  d <- load_one(file.path(dds_folder, sprintf("dds_%s.rda", object))); v <- assay(varianceStabilizingTransformation(d, blind = TRUE))
  info <- colData(d); level <- as.character(if ("Condition" %in% names(info)) info$Condition else info$Level)
  for (set in names(gene_sets)) {
    g <- gene_sets[[set]][genotype == if (startsWith(object, "S")) "spruce" else "pine"]
    absent <- setdiff(g$gene, rownames(v)); if (length(absent)) stop(object, ": genes without expression: ", length(absent))
    score <- cluster_scores(v, as.data.frame(g)); rows[[paste(object, set)]] <- data.table(genes = set, object = object, sample = rownames(score), level = level, score)
  }
}
rows <- rbindlist(rows); fwrite(rows, out, sep = "\t"); cat(out, ":", nrow(rows), "rows,", rows[, uniqueN(paste(object, sample))], "samples\n")
