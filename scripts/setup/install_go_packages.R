# install_go_packages.R: install AnnotationDbi 1.74.0, GO.db 3.23.1 (Gene Ontology source release 2026-01-23) and
# topGO 2.64.0, the GO annotation and enrichment packages behind the GO tables of the article (Tables S1-S3, Fig. 3b,
# Fig. S1). Conda channels carry older GO.db releases, which give different GO results; GO.db 3.23.1 needs
# AnnotationDbi >= 1.73.0, which conda offers only for a Bioconductor release that its DESeq2 build does not match.
# Downloads each Bioconductor 3.23 source package, checks its md5 against the value below (from the Bioconductor package
# index) and installs it into the active R library. A package already installed at the stated version is left as it is.
# Usage: Rscript scripts/setup/install_go_packages.R   (run by `pixi run reproduce` before the other scripts)
pkgs <- data.frame(
  name    = c("AnnotationDbi", "GO.db", "topGO"),
  version = c("1.74.0", "3.23.1", "2.64.0"),
  md5     = c("65b70a0537974d127d44e98225de05ef", "b9848764614f05b19038754dc6baa78d", "ec075c4f96d87736f8588d3424c21743"),
  url     = c("https://bioconductor.org/packages/3.23/bioc/src/contrib/AnnotationDbi_1.74.0.tar.gz",
              "https://bioconductor.org/packages/3.23/data/annotation/src/contrib/GO.db_3.23.1.tar.gz",
              "https://bioconductor.org/packages/3.23/bioc/src/contrib/topGO_2.64.0.tar.gz"))
options(timeout = max(600, getOption("timeout")))
lib <- .libPaths()[1]
for (i in seq_len(nrow(pkgs))) {
  p <- pkgs[i, ]
  have <- tryCatch(as.character(packageVersion(p$name, lib.loc = lib)), error = function(e) NA_character_)
  if (identical(have, p$version)) { cat(p$name, p$version, "already installed\n"); next }
  tmp <- file.path(tempdir(), basename(p$url))
  if (download.file(p$url, tmp, mode = "wb", quiet = TRUE) != 0) stop("download failed: ", p$url)
  got <- unname(tools::md5sum(tmp))
  if (!identical(got, p$md5)) stop("md5 of ", basename(p$url), " is ", got, ", expected ", p$md5)
  install.packages(tmp, repos = NULL, type = "source", lib = lib)
  now <- as.character(packageVersion(p$name, lib.loc = lib))
  if (!identical(now, p$version)) stop(p$name, " ", now, " installed, expected ", p$version)
  cat(p$name, now, "installed in", lib, "\n")
}
