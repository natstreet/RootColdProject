#!/usr/bin/env Rscript
# make_Fig2.R — Figure 2: per-timepoint numbers of up- and down-regulated DEGs per species.
#
# Reproduces Figure 2 of Aro et al. from the deposited differential-expression results.
#
# DEG definition: adjusted P <= 0.05 AND |log2 fold change| >= 1 (a two-fold change). The
# `..._p0.05_lfc0.txt` per-timepoint lists used here are the DESeq2 Wald-test contrasts of each
# cold timepoint against the pooled control; every gene in them satisfies |log2FC| >= 1.
# Direction (up/down) is the sign of the log2 fold change.
#
# Inputs  (unpack data.tar.gz from the figshare deposit into ./data):
#   data/DEGs/per_timepoint_DEG_lists/<species>/DEGs_<sp>_C_vs_<tp>_p0.05_lfc0.txt
#   data/DEGs/log2FoldChange_<code>.RData   (per-timepoint log2FC matrices; for direction)
# Output:
#   figures/Figure2.png, figures/Figure2.pdf
#   figures/Fig2_perTimepoint_lfc0.csv  the plotted counts (species, timepoint, up, down); the deposit's
#                                       data/figure_source_values/ copy
#
# All six panels share one y-axis, from 0 to the tallest stacked bar x 1.18 rounded up to the next 1,000. The up and down
# counts are printed above each bar (upper line up, lower line down), because on the shared axis the smallest bars are
# too short to read.
#
# Usage:  Rscript scripts/figures/make_Fig2.R

suppressMessages(library(ggplot2))

tps  <- c("6h", "24h", "3d", "10d")
# species -> (DEG-list filename code, log2FoldChange matrix code)
sp <- list(
  "Col-0 roots"  = c(list = "col0", lfc = "col0"),
  "Ost-0 roots"  = c(list = "ost0", lfc = "ost0"),
  "Aspen roots"  = c(list = "pt",   lfc = "pt"),
  "Birch roots"  = c(list = "bp",   lfc = "bp"),
  "Spruce roots" = c(list = "pa",   lfc = "pa"),
  "Pine roots"   = c(list = "ps",   lfc = "ps"))
dirs <- c("Col-0 roots" = "col0", "Ost-0 roots" = "ost0", "Aspen roots" = "aspen",
          "Birch roots" = "birch", "Spruce roots" = "spruce", "Pine roots" = "pine")

getobj <- function(f) { e <- new.env(); load(f, envir = e); get(ls(e)[1], envir = e) }

rows <- list()
for (lab in names(sp)) {
  code <- sp[[lab]]["list"]; lfc <- getobj(sprintf("data/DEGs/log2FoldChange_%s.RData", sp[[lab]]["lfc"]))
  rn <- rownames(lfc)
  for (tp in tps) {
    f <- Sys.glob(sprintf("data/DEGs/per_timepoint_DEG_lists/%s/DEGs_%s_C_vs_%s_p0.05_lfc0.txt",
                          dirs[lab], code, tp))
    genes <- readLines(f[1]); genes <- genes[nzchar(genes)]
    v <- setNames(lfc[[paste0("log2FoldChange_", tp)]], rn)[genes]; v <- v[!is.na(v)]
    rows[[length(rows) + 1]] <- data.frame(species = lab, tp = tp,
      Direction = c("Up", "Down"), Count = c(sum(v > 0), sum(v < 0)))
  }
}
d <- do.call(rbind, rows)
dir.create("figures", showWarnings = FALSE)
w <- reshape(d, idvar = c("species", "tp"), timevar = "Direction", direction = "wide")
write.csv(data.frame(species = sub(" roots$", "", w$species), timepoint = w$tp, up = w$Count.Up, down = w$Count.Down),
          "figures/Fig2_perTimepoint_lfc0.csv", row.names = FALSE, quote = FALSE)
d$species   <- factor(d$species, levels = names(sp))
d$tp        <- factor(d$tp, levels = tps)
d$Direction <- factor(d$Direction, levels = c("Up", "Down"))
# tag panels (A)-(F)
levels(d$species) <- paste0("(", letters[seq_along(levels(d$species))], ") ", levels(d$species))

# count labels: one row per bar, placed above the stacked bar
lab <- data.frame(species = factor(levels(d$species)[as.integer(factor(paste(w$species), levels = names(sp)))],
                                   levels = levels(d$species)),
                  tp = factor(w$tp, levels = tps), total = w$Count.Up + w$Count.Down,
                  up = trimws(format(w$Count.Up, big.mark = ",")), down = trimws(format(w$Count.Down, big.mark = ",")))
stopifnot(nrow(lab) == length(sp) * length(tps), sum(lab$total) == sum(d$Count))
ymax <- ceiling(max(lab$total) * 1.18 / 1000) * 1000   # headroom for the two label lines above the tallest bar
gap <- ymax * 0.012; line <- ymax * 0.055

p <- ggplot(d, aes(tp, Count, fill = Direction)) +
  geom_col(width = 0.8) +
  geom_text(data = lab, aes(tp, total + gap + line, label = up), inherit.aes = FALSE,
            vjust = 0, size = 4.6, colour = "#C03000") +
  geom_text(data = lab, aes(tp, total + gap, label = down), inherit.aes = FALSE,
            vjust = 0, size = 4.6, colour = "#0077A8") +
  facet_wrap(~species, scales = "fixed", ncol = 3) +
  scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, 0.01)),
                     labels = function(b) format(b, big.mark = ",", scientific = FALSE, trim = TRUE)) +
  scale_fill_manual(values = c(Up = "#C03000", Down = "#00B0F0")) +
  labs(x = "Timepoint", y = "Number of DEGs") +
  theme_bw(base_size = 16) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(size = 15, hjust = 0),
        axis.text = element_text(colour = "black"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/Figure2.pdf", p, width = 12.54, height = 12.54, bg = "white")
ggsave("figures/Figure2.png", p, width = 12.54, height = 12.54, dpi = 300, bg = "white")
cat("Wrote figures/Figure2.pdf and figures/Figure2.png\n")
