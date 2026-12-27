#!/usr/bin/env Rscript
# Installs RComPlEx 0.7.1 (Hvidsten lab, https://gitlab.com/hvidsten-lab/rcomplex), which finds the cliques of the clique map
# and links them into a network. The version is fixed by its commit, since the repository has no version tags.
# Usage: Rscript scripts/clique_map/install_rcomplex.R <R library to install into>
COMMIT <- "5333478a0f550b7790845ca02547438eb6b56dc1"
lib <- commandArgs(TRUE)[1]; stopifnot(!is.na(lib)); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
tmp <- tempfile("rcomplex"); dir.create(tmp); tar <- file.path(tmp, "rcomplex.tar.gz")
download.file(sprintf("https://gitlab.com/hvidsten-lab/rcomplex/-/archive/%s/rcomplex-%s.tar.gz", COMMIT, COMMIT), tar, mode = "wb")
untar(tar, exdir = tmp); install.packages(file.path(tmp, paste0("rcomplex-", COMMIT)), lib = lib, repos = NULL, type = "source")
stopifnot(packageVersion("RComPlEx", lib.loc = lib) == "0.7.1"); cat("RComPlEx 0.7.1 installed in", lib, "\n")
