#!/usr/bin/env Rscript
# Lists each GO term used by cluster_response_tests.R with its more specific terms (is_a and part_of), read from QuickGO.
# Usage: Rscript scripts/analysis/go_terms_with_descendants.R <output file>   (default data/annotation/go_terms_with_descendants.tsv)
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
a <- commandArgs(TRUE); out <- if (length(a)) a[1] else "data/annotation/go_terms_with_descendants.tsv"; terms <- c("GO:0003735", "GO:0048765", "GO:0051301"); base <- "https://www.ebi.ac.uk/QuickGO/services/ontology/go/"
get <- function(u) { f <- tempfile(); on.exit(unlink(f)); download.file(u, f, quiet = TRUE, headers = c(Accept = "application/json")); fromJSON(f, simplifyVector = FALSE) }
r <- get(paste0(base, "terms/", paste(terms, collapse = ","), "/descendants?relations=is_a,part_of"))$results; stopifnot(setequal(sapply(r, `[[`, "id"), terms))
x <- rbindlist(lapply(r, function(t) data.table(term = t$id, term_or_more_specific = sort(unique(c(t$id, unlist(t$descendants))))))); setorder(x, term, term_or_more_specific); fwrite(x, out, sep = "\t")
cat("GO release", get(paste0(base, "about"))$go$timestamp, ":", nrow(x), "rows\n")
