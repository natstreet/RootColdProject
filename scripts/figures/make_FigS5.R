#!/usr/bin/env Rscript
# make_FigS5.R: Fig. S5, the translation, cell-division and epidermal/root-hair clusters in the companion Norway spruce and Scots pine experiment
# (van Zalen et al. 2026): roots and needles at 5 C, at -5 C and under drought. Blue points: control samples; orange points: stressed samples. The 5 C and -5 C
# panels of a tissue share their control samples. Samples taken after rewatering are not drawn, but are part of the linear model. Black points and bars: the mean of the
# stress levels minus the control and its 95% confidence interval; filled where the adjusted P is below 0.05.
# Inputs: results/cluster_responses/{tests.tsv,companion_sample_scores.tsv}. Outputs: Figure_S5.pdf, Figure_S5.png (300 dpi)
# Usage (repository root): Rscript scripts/figures/make_FigS5.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("scripts/ComPlEx/cluster_roles.R"); source("scripts/figures/cluster_labels.R")
tests <- fread("results/cluster_responses/tests.tsv")[analysis == "main" & startsWith(test, "companion")]; scores <- fread("results/cluster_responses/companion_sample_scores.tsv", colClasses = c(sample = "character", level = "character"))[genes == "all clique genes"]
labels <- response_labels(); DIFFERENCE <- "translation - cell_division"; columns <- c(setNames(labels$strip, labels$cluster), setNames("Translation minus\ncell division", DIFFERENCE))
scores[, (DIFFERENCE) := translation - cell_division]; points <- melt(scores, id.vars = c("genes", "object", "sample", "level"), variable.name = "cluster", value.name = "y"); points[, cluster := as.character(cluster)]
CONTROL <- c("20C_0h", "80%", "FC80"); points[, change := y - mean(y[level %in% CONTROL]), by = .(object, cluster)]; points <- points[!startsWith(level, "Rehyd")]      # samples taken after rewatering are not part of a series
points[, tissue := c(SCR = "spruce root", SCN = "spruce needle", SDR = "spruce root", SDN = "spruce needle", PCR = "pine root", PCN = "pine needle", PDR = "pine root", PDN = "pine needle")[object]]
is_cold <- substr(points$object, 2, 2) == "C"; is_freezing <- startsWith(points$level, "neg"); is_control <- points$level %in% CONTROL
points <- rbind(points[is_cold & !is_freezing][, stress := "5C"], points[is_cold & (is_freezing | is_control)][, stress := "-5C"], points[!is_cold][, stress := "drought"]); points[, kind := ifelse(level %in% CONTROL, "control", "stress")]
tests[, c("species", "organ", "stress") := tstrsplit(group, " ")]; tests[, tissue := paste(species, organ)]; tests[, significant := P_adj < 0.05]
tissues <- c("spruce root" = "Norway spruce root", "spruce needle" = "Norway spruce needle", "pine root" = "Scots pine root", "pine needle" = "Scots pine needle"); stresses <- c("5C" = "5*degree*C", "-5C" = "-5*degree*C", "drought" = "Drought")
as_factors <- function(d) { d[, R := factor(tissues[tissue], tissues)]; d[, W := factor(stresses[stress], stresses)]; d[, C := factor(columns[cluster], columns)]; d }; as_factors(points); as_factors(tests)
shared <- unique(tests[samples_shared != "none", .(R, W, note = c(all = "samples of this study", `control samples` = "controls of this study")[samples_shared])])
p <- ggplot(points, aes(C, change)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(aes(colour = kind), size = 0.5, alpha = 0.5, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5, seed = 1)) +
  geom_linerange(data = tests, aes(C, ymin = lower, ymax = upper), inherit.aes = FALSE, linewidth = 0.6) + geom_point(data = tests, aes(C, estimate, shape = significant), inherit.aes = FALSE, size = 1.8, fill = "white") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) + scale_colour_manual(values = c(control = "#0072B2", stress = "#D55E00")) +
  geom_text(data = shared, aes(x = 0.5, y = Inf, label = note), inherit.aes = FALSE, size = 2, hjust = 0, vjust = 1.4, colour = "grey30") + facet_grid(R ~ W, labeller = labeller(W = label_parsed)) +
  labs(x = NULL, y = expression("Change against the control (" * log[2] * ")")) + theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.3), axis.text.x = element_text(angle = 45, hjust = 1, size = 6), legend.position = "none", strip.text.y = element_text(angle = 0, hjust = 0))
ggsave("Figure_S5.pdf", p, width = 180, height = 170, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
ggsave("Figure_S5.png", p, width = 180, height = 170, units = "mm", dpi = 300, bg = "white"); cat("Fig. S5:", nrow(tests), "changes\n")
