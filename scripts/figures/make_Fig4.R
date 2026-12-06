#!/usr/bin/env Rscript
# make_Fig4.R — Figure 4: heatmap of the conserved core across species.
# One row per core orthogroup: per species, the median over the orthogroup's clique genes (every gene in any of
# its complete cliques) of the per-gene z-scored MEDIAN expression over the cold time course (Control, 6h, 24h, 3d, 10d);
# family_matrix() in clique_matrix.R. A black triangle after a species block marks a cell whose clique genes differ in
# their DE direction (results/paralogue_agreement.tsv from scripts/analysis/paralogue_agreement.R). Rows are clustered (Euclidean distance, Ward.D2)
# and cut into four clusters, as in the original analysis (E. van Zalen). The figure shows one block per
# manuscript cluster, joined by one dendrogram; colours are capped at |z| = 1.5, and the colour key carries a one-line
# title saying so. The dendrogram's branches are rotated (rotate_hclust, scripts/figures/dendrogram_order.R) so
# that the blocks read Cluster 1, 2, 3, 4 from the top, as the clusters are numbered; rotation changes only the
# drawing order, not the clustering, and the script stops if the blocks do not read 1, 2, 3, 4.
#
# Each block is captioned with GO terms listed by ID per manuscript cluster in a caption table (default
# scripts/figures/Fig4_captions.tsv; fig4_caption_candidates.R proposes terms). Term names are read from the
# Table S3 output, and the script stops unless each term is significant in that cluster, so run
# scripts/GO/make_TableS3.R first.
#
# Inputs:
#   data/ComPlEx/cliques/conserved_genes_COMPLETE_filtered.RDS  the core cliques, one gene per species
#   data/ComPlEx/cliques/clique_HMcluster_list.rda              clique -> analysis cluster (clique_clusters.R)
#   scripts/ComPlEx/clique_matrix.R                            the z-scored matrix and the row clustering
#   data/expression/med_expression/<sp>_med.txt.gz             per-timepoint median expression
#   data/ComPlEx/cliques/manuscript_cluster_map.tsv            manuscript -> analysis cluster map
#   tables/TableS3_cliqueClusterGO_classic.tsv                 GO terms per manuscript cluster
#   scripts/figures/Fig4_captions.tsv (or the first argument)   GO IDs captioning each cluster (cluster, GO.ID);
#                                                              "none" draws the blocks without GO captions
#   results/paralogue_agreement.tsv                            the paralogue agreement per orthogroup x species
#   scripts/figures/dendrogram_order.R                          rotate_hclust()
# Output: Figure4.pdf, Figure4.png, Figure4_values.tsv (rows top to bottom: orthogroup row, manuscript cluster, the
#         unclipped cell values)
# Usage:  Rscript scripts/figures/make_Fig4.R [caption table]

suppressPackageStartupMessages({ library(dplyr); library(readr); library(pheatmap); library(cowplot)
  library(grid); library(ggplot2) })

source("scripts/ComPlEx/clique_matrix.R")                                   # the matrix, shared with clique_clusters.R
source("scripts/figures/dendrogram_order.R")                                # rotate_hclust()
sp <- clique_sp; labs <- clique_labs; conds <- clique_conds
ld <- function(f){ e <- new.env(); load(f, envir = e); get(ls(e)[1], envir = e) }

## ---- z-scored median expression, one row per clique ----
M  <- family_matrix()
cat("Orthogroups in heatmap:", nrow(M), "\n")

## ---- row clustering; check it against the deposited cluster assignment ----
tr  <- clique_tree(M)
cut <- cutree(tr, k = 4)
hm  <- ld(Sys.glob("data/*/cliques/clique_HMcluster_list.rda")[1])            # ID, Cluster (analysis)
ana <- hm$Cluster[match(rownames(M), hm$ID)]
tab <- table(cut, ana)                                                        # must be a one-to-one relabelling
if (anyNA(ana) || any(rowSums(tab > 0) != 1) || any(colSums(tab > 0) != 1))
  stop("row clustering differs from clique_HMcluster_list.rda")
mm <- read.delim("data/ComPlEx/cliques/manuscript_cluster_map.tsv")               # scripts/ComPlEx/manuscript_cluster_map.R
MAP <- setNames(mm$analysis_cluster, mm$manuscript_cluster)                                # manuscript -> analysis
man <- as.integer(names(MAP))[match(ana, MAP)]                               # manuscript cluster per row
if (anyNA(man)) stop("manuscript_cluster_map.tsv does not cover every analysis cluster")
tr  <- rotate_hclust(tr, man)                                                 # clusters 1-4 from the top
if (!identical(unname(cutree(tr, k = 4)), unname(cut))) stop("rotation changed the cluster membership")
cat("Dendrogram branches rotated:", attr(tr, "swaps"), "\n")
ord <- tr$order
mo  <- man[ord]                                                               # manuscript cluster, dendrogram order
runs <- rle(mo)
if (anyDuplicated(runs$values)) stop("a cluster is not contiguous in dendrogram order")
blk_cl <- runs$values                                                         # one block per cluster, top to bottom
if (!identical(as.integer(runs$values), 1:4))
  stop("blocks read ", paste(runs$values, collapse = ", "), " from the top; the numbering requires 1, 2, 3, 4")
bo  <- rep(seq_along(runs$values), runs$lengths)
nb  <- runs$lengths; NB <- length(nb)
cat("Blocks (cluster: size):", paste(blk_cl, nb, sep = ": ", collapse = ", "), "\n")

## ---- block captions: GO IDs -> names from Table S3, each required to be significant there ----
s3  <- read.delim("tables/TableS3_cliqueClusterGO_classic.tsv", check.names = FALSE)
cargs <- commandArgs(trailingOnly = TRUE)
no_caps <- length(cargs) && cargs[1] == "none"
cap <- if (no_caps) data.frame(cluster = integer(0), GO.ID = character(0)) else
  read.delim(if (length(cargs)) cargs[1] else "scripts/figures/Fig4_captions.tsv", stringsAsFactors = FALSE)
go_label <- if (no_caps) rep("", length(blk_cl)) else sapply(blk_cl, function(mc) {
  ids <- cap$GO.ID[cap$cluster == mc]
  hit <- s3[s3[["Cluster (manuscript)"]] == mc & s3$GO.ID %in% ids, ]
  miss <- setdiff(ids, hit$GO.ID)
  if (length(miss)) stop("caption table: not significant in Table S3 for cluster ", mc, ": ", paste(miss, collapse = ", "))
  nm <- hit$Term[match(ids, hit$GO.ID)]
  nm <- paste0(toupper(substr(nm, 1, 1)), substring(nm, 2))
  if ("label" %in% names(cap)) { lb <- cap$label[cap$cluster == mc]; nm <- ifelse(is.na(lb) | lb == "", nm, lb) }   # approved names
  paste(nm, collapse = "\n") })
tag <- paste("Cluster", blk_cl)

## ---- drawing ----
pal  <- colorRampPalette(c("#313695", "#f8f8f8", "#A50026"))(100)
brks <- seq(-1.5, 1.5, length.out = 101)
Mo   <- pmin(pmax(M[ord, ], -1.5), 1.5)                                      # rows in dendrogram order
spl  <- split(seq_len(nrow(Mo)), bo)
mkblock <- function(rows) pheatmap(Mo[rows, , drop = FALSE], cluster_rows = FALSE, cluster_cols = FALSE,
  gaps_col = c(5, 10, 15, 20, 25), color = pal, breaks = brks, legend = FALSE,
  show_rownames = FALSE, show_colnames = FALSE, border_color = NA, silent = TRUE)$gtable
gb <- lapply(spl, mkblock)
leg <- pheatmap(Mo, cluster_rows = FALSE, cluster_cols = FALSE, color = pal, breaks = brks,
  legend = TRUE, show_rownames = FALSE, show_colnames = FALSE, border_color = NA, silent = TRUE)$gtable
leg <- leg$grobs[[which(leg$layout$name == "legend")]]

CW <- 9.5; CH <- 10.6
BX <- 0.085; BW <- 0.805; Wreg <- BW * CW                                    # matrix-block region on canvas
L  <- gb[[1]]$layout; mi <- which(L$name == "matrix")
absin <- sapply(seq_along(gb[[1]]$widths), function(k) convertWidth(gb[[1]]$widths[[k]], "in", valueOnly = TRUE))
absin[L$l[mi]:L$r[mi]] <- 0
mx0 <- sum(absin[seq_len(L$l[mi] - 1)]) / Wreg; mx1 <- mx0 + (Wreg - sum(absin)) / Wreg
mL <- BX + BW * mx0; mR <- BX + BW * mx1
xm <- function(fr) BX + BW * (mx0 + (mx1 - mx0) * fr)
gf <- 0.24; tot_u <- 30 + 5 * gf
tp_cen <- sapply(1:30, function(c){ g <- sum(c > c(5, 10, 15, 20, 25)); (c - 0.5 + g * gf) / tot_u })
sp_cen <- sapply(1:6,  function(k) (((k - 1) * 5 + (k - 1) * gf) + 2.5) / tot_u)

hH <- 0.045; hG <- 0.058; hT <- 0.052; hS <- 0.030; topm <- 0.008; botm <- 0.006
avail <- 1 - topm - hH - (NB - 1) * hG - hT - hS - botm
bh <- avail * nb / sum(nb)
y_top <- (1 - topm - hH) - c(0, cumsum(bh[-NB] + hG))
y_bot <- y_top - bh
y_cap <- c((1 - topm + y_top[1]) / 2, y_bot[-NB] - hG / 2)
y_tp <- y_bot[NB] - hT / 2; y_sp <- y_bot[NB] - hT - hS / 2

## one dendrogram across the blocks: leaf position -> canvas y, gaps built in
## the matrix sits inside each block's gtable between fixed top and bottom margins (pheatmap: 5 bigpts each); earlier, leaves and
## triangles were spaced over the whole block height, so they drifted by up to about one row at the block ends
habs <- sapply(seq_along(gb[[1]]$heights), function(k) convertHeight(gb[[1]]$heights[[k]], "in", valueOnly = TRUE))
mt <- sum(habs[seq_len(L$t[mi] - 1)]) / CH; mb <- sum(habs[-seq_len(L$b[mi])]) / CH                 # canvas fractions
yj <- unlist(lapply(seq_len(NB), function(b) (y_top[b] - mt) - (seq_len(nb[b]) - 0.5) / nb[b] * (bh[b] - mt - mb)))
ymap <- approxfun(seq_along(yj), yj, rule = 2)
lp <- match(seq_len(nrow(M)), tr$order); nodex <- numeric(nrow(tr$merge)); H <- tr$height
gx <- function(k) if (k < 0) lp[-k] else nodex[k]; gy <- function(k) if (k < 0) 0 else H[k]
seg <- NULL
for (i in seq_len(nrow(tr$merge))) {
  a <- tr$merge[i, 1]; b <- tr$merge[i, 2]; xa <- gx(a); xb <- gx(b); h <- H[i]; nodex[i] <- (xa + xb) / 2
  seg <- rbind(seg, cbind(x = c(xa, xb, xa), y = c(gy(a), gy(b), h), xe = c(xa, xb, xb), ye = c(h, h, h)))
}
xdR <- mL - 0.006; xdL <- 0.006; xd <- function(h) xdR - (h / max(H)) * (xdR - xdL)
segdf <- data.frame(x = xd(seg[, "y"]), y = ymap(seg[, "x"]), xend = xd(seg[, "ye"]), yend = ymap(seg[, "xe"]))

p <- ggdraw() + theme(plot.background = element_rect(fill = "white", colour = NA))
for (b in seq_len(NB)) p <- p + draw_grob(gb[[b]], x = BX, y = y_bot[b], width = BW, height = bh[b]) +
  draw_label(go_label[b], x = mL + 0.004, y = y_cap[b], hjust = 0, vjust = 0.5, size = 11, fontface = "bold") +
  draw_label(tag[b], x = mR - 0.004, y = y_cap[b], hjust = 1, vjust = 0.5, size = 11.5, fontface = "bold", colour = "#8C8C8C")
key_title <- "Median over clique genes of z-scored time-point medians (clipped at \u00B1 1.5)"   # what each cell is
p <- p + draw_label(key_title, x = 0.900, y = 0.51, angle = 90, hjust = 0.5, vjust = 0.5, size = 7.5) +
  draw_grob(leg, x = 0.905, y = 0.34, width = 0.09, height = 0.34) +
  geom_segment(data = segdf, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.22, colour = "grey35")
for (c in 1:30) p <- p + draw_label(rep(conds, 6)[c], x = xm(tp_cen[c]), y = y_tp, angle = 90, hjust = 1, vjust = 0.5, size = 8)
for (k in 1:6)  p <- p + draw_label(labs[[k]], x = xm(sp_cen[k]), y = y_sp, hjust = 0.5, vjust = 0.5, size = 10, fontface = "bold")

## ---- cells whose clique genes differ in DE direction ----
ag <- read.delim("results/paralogue_agreement.tsv", stringsAsFactors = FALSE)
og_row <- sub("_[0-9]+$", "", rownames(M))[ord]                              # orthogroup per row, dendrogram order
dif <- ag[ag$agreement == "differ", c("OrthoGroup", "genotype")]
k_of <- match(dif$genotype, sp); r_of <- match(dif$OrthoGroup, og_row)
if (anyNA(k_of) || anyNA(r_of)) stop("paralogue_agreement.tsv does not match the heatmap rows")
gap_x <- sapply(1:6, function(k) xm((k * 5 + (k - 1) * gf + gf / 2) / tot_u))  # centre of the gap after species k
mk <- data.frame(x = gap_x[k_of], y = ymap(r_of))
p <- p + geom_point(data = mk, aes(x = x, y = y), shape = 17, size = 0.9, colour = "black") +
  geom_point(data = data.frame(x = 0.912, y = 0.30), aes(x = x, y = y), shape = 17, size = 1.4, colour = "black") +
  draw_label("clique genes\ndiffer in DE\ndirection", x = 0.922, y = 0.30, hjust = 0, vjust = 0.5, size = 7)
cat("cells marked 'differ':", nrow(mk), "\n")

pdf("Figure4.pdf", width = CW, height = CH, encoding = "ISOLatin1"); print(p); invisible(dev.off())
ggsave("Figure4.png", p, width = CW, height = CH, dpi = 300, bg = "white")
V <- M[ord, , drop = FALSE]                                                   # the drawn rows, top to bottom
write.table(data.frame(position = seq_len(nrow(V)), row = rownames(V), cluster = mo,
  apply(V, 2, function(x) sprintf("%.17g", x)), check.names = FALSE),
  "Figure4_values.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
