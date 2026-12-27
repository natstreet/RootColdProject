# cluster_labels.R: display names of core clusters. chosen_labels() returns scripts/figures/cluster_labels.tsv (one row per named cluster, with a note on
# the choice), used by fig4_captions_family_level.R and the Table S3 legend. response_labels() gives the names used in Fig. 5, Fig. S5 and Table S4
# for the three clusters whose cold response is tested, with their manuscript numbers (scripts/ComPlEx/cluster_roles.R).
chosen_labels <- function(file = "scripts/figures/cluster_labels.tsv")
  if (file.exists(file)) utils::read.delim(file, stringsAsFactors = FALSE, colClasses = c(cluster = "integer")) else
    data.frame(cluster = integer(0), go_id = character(0), label = character(0), note = character(0))
response_labels <- function() {
  roles <- c("translation", "cell_division", "epidermal_root_hair"); number <- vapply(roles, cluster_of, 1)
  data.frame(cluster = roles, number = number, name = c("Translation", "Cell division", "Epidermal and root hair"),
             strip = sprintf(c("Translation\n(Cluster %d)", "Cell division\n(Cluster %d)", "Epidermal, root hair\n(Cluster %d)"), number), stringsAsFactors = FALSE)
}
