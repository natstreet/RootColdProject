#!/usr/bin/env Rscript
# Clique map, step 2 of 5.
# Finds cross-genotype cliques with RComPlEx find_cliques(): angiosperms (Col-0, Ost-0, aspen, birch) against conifers
# (spruce, pine), FDR < 0.1, orthogroups up to 300 genes (counted per genotype), all other parameters at their defaults.
# The search works on one orthogroup at a time, so orthogroups are run in parallel and the rows put back in order.
# Input: run.rds (01_convert_to_rcomplex.R). Outputs: cliques.rds, clique_search_log.tsv, clique_parameters.txt
# Usage: Rscript scripts/clique_map/02_find_cliques.R results/clique_map <R library holding RComPlEx> [cores]
a <- commandArgs(TRUE); out <- a[1]; .libPaths(c(a[2], .libPaths())); cores <- if (length(a) > 2) as.integer(a[3]) else 8L
suppressPackageStartupMessages({ library(RComPlEx); library(parallel) })
CL <- list(angiosperm = c("col0", "ost0", "aspen", "birch"), conifer = c("spruce", "pine")); SP <- unlist(CL, use.names = FALSE)
P <- clique_params(max_group_genes = 300L, verbose = FALSE)

# ---- known answers on toy orthogroups ----
toy <- function(og, miss = NULL, sp = SP, genes = setNames(paste0("g_", sp), sp)) { p <- t(combn(sp, 2)); k <- paste(p[, 1], p[, 2])
  data.frame(Species1.name = p[, 1], Species2.name = p[, 2], Species1 = paste0(og, genes[p[, 1]]), Species2 = paste0(og, genes[p[, 2]]), OrthoGroup = og,
    Species1.state = "patterned", Species2.state = "patterned", status = "tested", Max.p.val = ifelse(k %in% miss, 0.5, 0.01), Min.effect.size = 1,
    Ortho.Name = NA_character_, Ortho.Symbol = NA_character_, Ortho.Description = NA_character_) }
btw <- as.vector(outer(CL[[1]], CL[[2]], paste))
tx <- rbind(toy("A"), toy("B", "col0 ost0"), toy("C", btw), toy("D", c(btw, "spruce pine")), toy("E", c(btw, "col0 ost0")))
tr <- list(coexpressologs = tx, ortho_long = data.frame(OrthoGroup = rep(LETTERS[1:5], each = 6), Species = SP),
           species_map = setNames(SP, SP), genes = unique(data.frame(dataset = c(tx$Species1.name, tx$Species2.name), gene = c(tx$Species1, tx$Species2), mean = 5, sd = 1, state = "patterned")))
tt <- find_cliques(tr, CL, P); got <- sapply(LETTERS[1:5], function(o) paste(unique(paste(tt$class, tt$subclass)[tt$orthogroup == o]), collapse = "+"))
want <- c(A = "conserved complete", B = "conserved partial", C = "differentiated rewired", D = "angiosperm.specific no_clique", E = "conifer.specific no_clique")
print(cbind(want, got)); stopifnot(identical(got, want))

run <- readRDS(file.path(out, "run.rds")); cx <- run$coexpressologs
ogs <- levels(factor(cx$OrthoGroup))                       # the order find_cliques() itself uses
nodes <- unique(rbind(data.frame(o = cx$OrthoGroup, g = paste(cx$Species1.name, cx$Species1)), data.frame(o = cx$OrthoGroup, g = paste(cx$Species2.name, cx$Species2))))
nn <- table(factor(nodes$o, ogs)); skipped <- names(nn)[nn > P$max_group_genes]
cat("orthogroups:", length(ogs), " skipped by the size limit:", paste(skipped, nn[skipped], collapse = ", "), "\n")
# every species stays listed when an orthogroup is run alone: without this, find_cliques() cannot tell "no orthologs" apart
all_species <- data.frame(OrthoGroup = "(species list)", Species = unique(unname(run$species_map)), Gene = NA_character_)
sub <- function(o) { r <- run; r$coexpressologs <- by[o]; r$coexpressologs <- do.call(rbind, unname(r$coexpressologs)); r$ortho_long <- rbind(ol[ol$OrthoGroup %in% o, ], all_species); r }
by <- split(cx, factor(cx$OrthoGroup, ogs)); ol <- run$ortho_long[run$ortho_long$OrthoGroup %in% ogs, ]
quiet <- function(e, w) withCallingHandlers(e, warning = function(x) { w(conditionMessage(x)); invokeRestart("muffleWarning") })
one <- function(o) { t0 <- proc.time()[3]; msg <- character(0)
  x <- quiet(find_cliques(sub(o), CL, P), function(m) msg <<- c(msg, m))
  list(tab = x, log = data.frame(first = o[1], orthogroups = length(o), genes = max(nn[o]), rows = nrow(x), sec = round(proc.time()[3] - t0, 1), warning = paste(msg, collapse = " | "))) }
# parallel by orthogroup gives the same table as one call
set.seed(1); s <- sort(sample(ogs[nn <= 20], 400)); drop <- function(x) { x$clique_id <- NULL; rownames(x) <- NULL; x }
parts <- do.call(rbind, lapply(split(s, rep(1:4, each = 100)), function(o) find_cliques(sub(o), CL, P)))
stopifnot(identical(drop(find_cliques(sub(s), CL, P)), drop(parts))); cat("split-by-orthogroup test: identical on 400 orthogroups\n")
s1 <- unique(c(sort(sample(ogs[nn <= 60 & nn > 20], 60)), sample(s, 60))); s1 <- s1[order(match(s1, ogs))]
alone <- do.call(rbind, Filter(nrow, lapply(s1, function(o) find_cliques(sub(o), CL, P)))); whole <- find_cliques(within(sub(s1), ortho_long <- run$ortho_long), CL, P)
stopifnot(identical(drop(alone), drop(whole))); cat("one-orthogroup-at-a-time test against the whole species list: identical on", length(s1), "orthogroups,", nrow(whole), "rows\n")

run$coexpressologs <- NULL; rm(cx, nodes); gc() -> z
todo <- setdiff(ogs, skipped); big <- todo[nn[todo] > 60]; small <- setdiff(todo, big)
jobs <- c(as.list(big[order(-nn[big])]), split(small, cut(seq_along(small), 40, labels = FALSE)))
t0 <- Sys.time(); res <- mclapply(jobs, one, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), TRUE); if (any(bad)) { print(res[bad]); stop("failed jobs: ", sum(bad)) }
log <- do.call(rbind, lapply(res, `[[`, "log")); write.table(log, file.path(out, "clique_search_log.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(log$orthogroups[log$warning != ""] == 1))   # the page counts the orthogroups that reached the clique limit, one per job
tab <- do.call(rbind, Filter(nrow, lapply(res, `[[`, "tab"))); tab <- tab[order(match(tab$orthogroup, ogs)), ]
tab$clique_id <- sprintf("clq_%06d", seq_len(nrow(tab))); rownames(tab) <- NULL
saveRDS(tab, file.path(out, "cliques.rds"))
writeLines(c(paste("RComPlEx", packageVersion("RComPlEx"), "commit 5333478"), paste("clades:", names(CL), sapply(CL, paste, collapse = ",")),
             capture.output(str(P)), paste("skipped:", skipped, nn[skipped])), file.path(out, "clique_parameters.txt"))
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); print(clique_summary(tab))
print(log[log$warning != "", c("first", "genes", "rows", "sec", "warning")]); print(head(log[order(-log$sec), 1:5], 5))
