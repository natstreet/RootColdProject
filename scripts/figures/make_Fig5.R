#!/usr/bin/env Rscript
# make_Fig5.R: Figure 5, the cold responses of the translation, cell-division and epidermal/root-hair clusters of the conserved core.
#   a to c  change in the score of each cluster relative to the control, per genotype and time point; d  translation minus cell division.
#   Small points: samples. Large points and bars: estimated change and its 95% confidence interval; filled where the adjusted P is below 0.05.
# Inputs: results/cluster_responses/{tests.tsv,sample_scores.tsv} (scripts/analysis/cluster_response_tests.R), scripts/figures/genotype_colours.json
# Outputs: figures/Figure5.pdf, figures/Figure5.png (300 dpi). Usage (repository root): Rscript scripts/figures/make_Fig5.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite); library(patchwork) })
source("scripts/ComPlEx/cluster_roles.R"); source("scripts/figures/cluster_labels.R")
tests <- fread("results/cluster_responses/tests.tsv")[analysis == "main" & test %in% c("against control", "translation minus cell division")]; scores <- fread("results/cluster_responses/sample_scores.tsv")
genotype_names <- c(col0 = "Col-0", ost0 = "Ost-0", aspen = "Aspen", birch = "Birch", spruce = "Norway spruce", pine = "Scots pine"); times <- c("control", "6h", "24h", "3d", "10d"); time_names <- c("0", "6 h", "24 h", "3 d", "10 d")
labels <- response_labels(); DIFFERENCE <- "translation - cell_division"; rows <- c(setNames(labels$strip, labels$cluster), setNames("Translation minus\ncell division", DIFFERENCE)); colours <- unlist(fromJSON("scripts/figures/genotype_colours.json"))
scores[, (DIFFERENCE) := translation - cell_division]; points <- melt(scores, id.vars = c("genotype", "sample", "timepoint"), variable.name = "cluster", value.name = "y"); points[, cluster := as.character(cluster)]
points[, change := y - mean(y[timepoint == "control"]), by = .(genotype, cluster)]
as_factors <- function(d, genotype_column, time_column) { d[, G := factor(genotype_names[d[[genotype_column]]], genotype_names)]; d[, X := factor(time_names[match(d[[time_column]], times)], time_names)]; d[, C := factor(rows[cluster], rows)]; d }
as_factors(points, "genotype", "timepoint"); as_factors(tests, "group", "contrast"); tests[, significant := P_adj < 0.05]
# the three clusters share one scale; the difference has its own
limits <- range(points[cluster != DIFFERENCE, change], tests[cluster != DIFFERENCE, c(lower, upper)])
panel <- function(k) {
  last <- k == DIFFERENCE; e <- tests[cluster == k]
  p <- ggplot(points[cluster == k], aes(X, change, colour = genotype)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_point(size = 0.6, alpha = 0.45, position = position_nudge(x = -0.2)) +
    geom_linerange(data = e, aes(X, ymin = lower, ymax = upper, colour = group), inherit.aes = FALSE, linewidth = 0.5) +
    geom_point(data = e, aes(X, estimate, colour = group, shape = significant), inherit.aes = FALSE, size = 1.5, fill = "white", stroke = 0.6) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) + scale_colour_manual(values = colours) + facet_grid(C ~ G) +
    labs(x = if (last) expression("Time at 5 " * degree * "C"), y = if (last) expression("Difference (" * log[2] * ")") else expression("Change (" * log[2] * ")")) +
    theme_classic(base_size = 8) + theme(strip.background = element_blank(), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.3), axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
      legend.position = "none", strip.text.y = element_text(angle = 0, hjust = 0), plot.margin = margin(1, 2, 1, 2), plot.tag = element_text(face = "bold", size = 9))
  if (!last) p <- p + coord_cartesian(ylim = limits) + theme(axis.text.x = element_blank())
  if (k != names(rows)[1]) p <- p + theme(strip.text.x = element_blank())
  p
}
fig <- wrap_plots(lapply(names(rows), panel), ncol = 1) + plot_annotation(tag_levels = "a"); dir.create("figures", showWarnings = FALSE)
ggsave("figures/Figure5.pdf", fig, width = 180, height = 150, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
ggsave("figures/Figure5.png", fig, width = 180, height = 150, units = "mm", dpi = 300, bg = "white")
cat("Figure 5:", nrow(tests), "changes,", nrow(scores), "samples\n")
