#!/usr/bin/env Rscript
# Clique map, step 1 of 5.
# Puts the 15 published pairwise comparison tables into the run object that RComPlEx's find_cliques() reads, and checks
# that no pair is lost, added or altered.
#
# Inputs (run directory): data/ComPlEx/PairwiseComparisons/comparison-<a>-<b>-abspearsonMR0.03-table.RData (15);
#   data/open/co_expressologs.tsv (the published co-expressologs); data/ComPlEx/Orthogroups_20240613.tsv;
#   data/expression/<genotype>_root_cold_stress_expression.txt (VST, all samples)
# Outputs: run.rds; pairs_before_after.tsv (15 rows)
# States: every gene of a tested pair is "patterned". A pair is "tested" when both directions have overlap, else
#   "zero_overlap". The published tables hold no zero-overlap pairs: ComPlEx.R removes them before the FDR correction.
# Usage: Rscript scripts/clique_map/01_convert_to_rcomplex.R . results/clique_map
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE); f <- function(p) file.path(run, p)
SP <- c("col0", "ost0", "aspen", "birch", "spruce", "pine")
GENOME <- c(col0 = "Arabidopsis_thaliana", ost0 = "Arabidopsis_thaliana", aspen = "Populus_tremula",
            birch = "Betula_pendula", spruce = "Picea_abies", pine = "Pinus_sylvestris")
fs <- list.files(f("data/ComPlEx/PairwiseComparisons"), "table\\.RData$", full.names = TRUE); stopifnot(length(fs) == 15)
raw <- lapply(fs, function(p) { e <- new.env(); load(p, e); as.data.table(as.data.frame(e$comparison_table)) })
# the published tables store P values and effect sizes as text (3 significant figures); compared as text, "8e-10" < 0.1 is FALSE
NUM <- c("Species1.neigh.overlap", "Species1.p.val", "Species1.effect.size", "Species2.neigh.overlap", "Species2.p.val", "Species2.effect.size", "Max.p.val", "Min.effect.size")
cat("column types as published:", paste(NUM, sapply(raw[[1]][, ..NUM], class), sep = "=", collapse = ", "), "\n")
for (d in raw) { d[, (NUM) := lapply(.SD, as.numeric), .SDcols = NUM]; stopifnot(!anyNA(d[, ..NUM]), all(d$Max.p.val >= 0 & d$Max.p.val <= 1)) }
nm <- tstrsplit(sub("^comparison-(.*)-abspearson.*$", "\\1", basename(fs)), "-", fixed = TRUE)
cx <- rbindlist(lapply(seq_along(raw), function(i) { d <- copy(raw[[i]])
  d[, `:=`(Species1.name = nm[[1]][i], Species2.name = nm[[2]][i])]; d }), use.names = TRUE)
ID <- c("Species1", "Species2", "OrthoGroup")
for (k in ID) { bad <- cx[is.na(get(k)) | get(k) %in% c("", "-", "NA", "No orthogroup", "unassigned"), .N]
  cat("placeholder values in", k, ":", bad, "\n"); stopifnot(bad == 0) }
stopifnot(setequal(c(cx$Species1.name, cx$Species2.name), SP), !anyNA(cx$Max.p.val),
          !anyDuplicated(cx, by = c("Species1.name", "Species2.name", "Species1", "Species2", "OrthoGroup")))
cx[, status := fifelse(Species1.neigh.overlap > 0 & Species2.neigh.overlap > 0, "tested", "zero_overlap")]
cx[, `:=`(Species1.state = "patterned", Species2.state = "patterned", conserved = Max.p.val < 0.1)]
# RComPlEx names an orthogroup from these columns; labels are made per node later
cx[, `:=`(Ortho.Name = NA_character_, Ortho.Symbol = Symbol, Ortho.Description = Name)]

genes <- rbindlist(lapply(SP, function(s) {
  m <- fread(f(sprintf("data/expression/%s_root_cold_stress_expression.txt", s)), sep = "\t")
  g <- unique(c(cx[Species1.name == s, Species1], cx[Species2.name == s, Species2])); stopifnot(all(g %in% m[[1]]), !anyDuplicated(m[[1]]))
  x <- as.matrix(m[match(g, m[[1]]), -1]); data.table(dataset = s, gene = g, mean = rowMeans(x), sd = matrixStats::rowSds(x), state = "patterned") }))
og <- read.delim(f("data/ComPlEx/Orthogroups_20240613.tsv"), check.names = FALSE, row.names = 1)
ortho_long <- rbindlist(lapply(unique(GENOME), function(s) { v <- strsplit(og[[s]], ", ", fixed = TRUE)
  data.table(OrthoGroup = rep(og$Ortholog_Group, lengths(v)), Species = s, Gene = unlist(v)) }))[!is.na(Gene) & Gene != ""]
stopifnot(all(cx$OrthoGroup %in% ortho_long$OrthoGroup))

# before and after, as sets of pairs with their values
key <- function(d) d[, paste(Species1.name, Species2.name, Species1, Species2, OrthoGroup, format(Max.p.val, digits = 17), format(Min.effect.size, digits = 17))]
pub <- fread(f("data/open/co_expressologs.tsv"))
u <- function(s1, g1, s2, g2, o) fifelse(s1 < s2, paste(s1, g1, s2, g2, o), paste(s2, g2, s1, g1, o))
pk <- pub[, u(Species1, GeneSpecies1, Species2, GeneSpecies2, OrthologGroup)]; pl <- pub[, u(Species1, "", Species2, "", "")]
read1 <- function(p) { e <- new.env(); load(p, e); as.data.table(as.data.frame(e$comparison_table))[, (NUM) := lapply(.SD, as.numeric), .SDcols = NUM][] }   # read again from the deposit
tab <- rbindlist(lapply(seq_along(raw), function(i) { b <- read1(fs[i])[, `:=`(Species1.name = nm[[1]][i], Species2.name = nm[[2]][i])]
  y <- cx[Species1.name == nm[[1]][i] & Species2.name == nm[[2]][i]]; kb <- key(b); ka <- key(y); L <- y[status == "tested" & Max.p.val < 0.1]
  la <- L[, u(Species1.name, Species1, Species2.name, Species2, OrthoGroup)]; lb <- pk[pl == u(nm[[1]][i], "", nm[[2]][i], "", "")]
  data.table(comparison = paste(nm[[1]][i], nm[[2]][i], sep = "-"), pairs_published = length(kb), pairs_converted = length(ka),
    only_published = length(setdiff(kb, ka)), only_converted = length(setdiff(ka, kb)), links_published = length(lb), links_converted = length(la),
    links_only_published = length(setdiff(lb, la)), links_only_converted = length(setdiff(la, lb))) }))
fwrite(tab, file.path(out, "pairs_before_after.tsv"), sep = "\t"); print(tab)
cat("total pairs", nrow(cx), " links", cx[status == "tested" & Max.p.val < 0.1, .N], " published links", nrow(pub), " zero_overlap", cx[status == "zero_overlap", .N], "\n")
diffs <- unlist(tab[, .(only_published, only_converted, links_only_published, links_only_converted)])
saveRDS(list(coexpressologs = as.data.frame(cx), genes = as.data.frame(genes), ortho_long = as.data.frame(ortho_long),
             species_map = GENOME, params = list(pval_thr = 0.1)), file.path(out, "run.rds"), compress = FALSE)
if (any(diffs > 0)) stop("the converted pairs differ from the published pairs")
cat("PAIR SETS IDENTICAL in", nrow(tab), "comparisons\n")
