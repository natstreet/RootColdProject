# RootColdProject

Analysis code for:

**A comparative transcriptomic resource for the root cold response of boreal trees across the angiosperm–gymnosperm divide**
Norway spruce (*Picea abies*), Scots pine (*Pinus sylvestris*), silver birch (*Betula pendula*),
aspen (*Populus tremula*) and two *Arabidopsis thaliana* ecotypes (Col-0, Ost-0).

Repository: https://github.com/natstreet/RootColdProject. Archived releases: Zenodo, doi:10.5281/zenodo.21628010
(the concept DOI, which resolves to the latest release).

This repository holds the scripts that reproduce the figures, supplementary tables and quoted values of the article.
The processed data they read are archived separately (see **Data**). `REPRODUCE.md` gives the steps and lists every
script with its inputs and outputs.

## Overview
Fine-root transcriptomes of four boreal trees and two *Arabidopsis* ecotypes were profiled over a
ten-day 5 °C (chilling) treatment. Differential expression is largely lineage-specific. Comparative
co-expression (ComPlEx) identifies orthogroups whose co-expression is conserved in all 15 pairwise genotype
comparisons, and a conserved core in which one gene per genotype forms a complete clique of co-expressologs.
Supporting analyses compare the core with an unrelated-partner null, test the coherence of its clusters in an
independent co-expression resource (STRING), label each core orthogroup by its sensitivity to single samples, and test
the cold response of the translation, cell-division and epidermal clusters with samples as replicates.
The numbers quoted in the article are collected, each with its source file, by `scripts/analysis/manuscript_values.R`.

## Data
The scripts read their inputs from a local `data/` directory. Most of it is not held in this
repository and is obtained as follows:

- **Processed data** (version 7): SciLifeLab figshare, doi:10.17044/scilifelab.32747586. Download `data.tar.gz`
  and unpack its `data/` folder in the repository root (`tar xzf data.tar.gz ./data`). It holds `expression/`,
  `dds/`, `quantification/`, `metadata/`, `DEGs/`, `TranscriptionFactors/`, `annotation/`, `orthologs/`, `ComPlEx/`,
  `networks/`, `open/` (the tables in open formats), `orthofinder/` (the N1 hierarchical orthogroups and gene trees
  behind the orthology class), `loo_run/` (the leave-one-sample-out runs), `cbf_check/` (promoter sequences),
  `stability/` and `figure_source_values/`.
  The `ComPlEx/` step can be re-run either from the cached per-pair orthologue
  tables (`ComPlEx/orthologs-*.RData`) or, from scratch, from `orthologs/orthologs.parquet`
  together with `annotation/gene_aliases_20140331.txt`. *Arabidopsis* annotation is derived
  from `orthologs.parquet` itself, so that it cannot disagree with the orthology used for the
  comparisons. The variance-stabilised
  `expression/` matrices are the starting point for network construction; the per-species
  `DESeqDataSet` objects (`dds/`) are included and are the input to
  `scripts/DE/differential_expression.R`.
- **Raw sequencing reads:** ENA umbrella BioProject **PRJEB104158** (components PRJEB104117
  Arabidopsis, PRJEB104118 birch, PRJEB104119 aspen, PRJEB104120 Scots pine, PRJEB26918 Norway
  spruce roots).
- **Genome assemblies and annotation releases:** *Picea abies* v2.0 and *Pinus sylvestris* v1.0
  (Kalman et al. 2025), *Populus tremula* v2.2, *Betula pendula* v1.4, and for *A. thaliana* the
  Araport11 June 2016 release (Cheng et al. 2017), quantified against the `Araport11_all.201606.cdna`
  transcript fasta. The Arabidopsis release was established by matching the transcript identifiers in
  the deposited Salmon output against candidate references: the 53,467 quantified transcripts are
  exactly that fasta's 54,013 minus 546 exact-sequence duplicates collapsed at index time. Gene
  identifiers in the deposited tables belong to these releases; joining them to a resource built on a
  different release will silently fail to match rather than error.

## Repository layout
```
scripts/ComPlEx/     Comparative co-expression pipeline and conserved-core analysis
scripts/networks/    Per-species whole-genome co-expression networks of the resource
scripts/DE/          Differential expression
scripts/GO/          GO enrichment (Tables S1, S2, S3)
scripts/annotation/  GO-enrichment backgrounds (expressed genes per species)
scripts/figures/     Figure scripts
scripts/validation/  Analyses supporting the conserved core
scripts/analysis/    Cold responses of the clusters (Fig. 5, Table S4), counts and tests quoted in the text; the value list (manuscript_values.R)
scripts/companion/   The companion conifer experiment (Fig. S5)
scripts/deposit/     Builders of the deposited tables
scripts/expression/  DESeq2 objects, expression matrices and per-timepoint medians
scripts/motifs/      Promoter sequences and the cold-motif check
scripts/clique_map/  The interactive clique map of the resource
docs/                Method of the species co-expression networks
results/             Outputs of a run on the version 7 deposit, for checking a run
data/                Small inputs held here (see REPRODUCE.md); unpack the deposit's data/ here
```

`scripts/ComPlEx/` -- the ComPlEx co-expression workflow (Netotea et al. 2014): variance-stabilising
data preparation (`Network_Generation_setup.R`), the 15 pairwise co-expressolog comparisons
(`ComPlEx.R`, run once per species pair; for each pair it builds mutual-rank networks from absolute
Pearson correlation on the genes with an orthologue in that pair and keeps the top 3 % of edges), extraction of the complete cliques and the conserved core (`complete_cliques.R`, `size_rule.R`, `core_cliques.R`, `clique_clusters.R`),
and the co-expressolog tables (`coexpressolog_tables.R`). `submit_ComPlEx_cold.sh` submits `ComPlEx.R` through
`RunR.sh` on a Slurm cluster; adapt both to your environment.

`scripts/networks/build_coexpression_network.R` -- the per-species whole-genome co-expression networks
provided with the resource (`data/networks/network_<species>_hrr100.tsv`), built from raw counts
(`export_network_inputs.R`): genes with at least 1 CPM in at least k samples (k = the smallest replicated
group, at least 3), TMM normalisation, jackknifed Pearson correlation ranked per gene, and an edge kept where
the highest reciprocal rank is at most 100. The method and its R commands are described in
`docs/coexpression_networks.md`. These networks are for exploring a gene's co-expression neighbourhood and are
separate from the pairwise ComPlEx networks.

`scripts/validation/` -- the tests and counts behind the conserved-core results: the unrelated-partner null
(Fig. S4a), the STRING cluster-coherence test (Fig. S4b), the sample-stability test and the counts quoted in the Results. Each is
listed with its inputs and outputs in `REPRODUCE.md`.

`scripts/clique_map/` -- the interactive map of co-expressed cliques at https://excompare.plantgenie.se/root-cold/clique_map.html.
Cliques of co-expressologs, including partial and lineage-specific ones, are found with RComPlEx 0.7.1 (Hvidsten lab,
https://gitlab.com/hvidsten-lab/rcomplex) from the published co-expressologs, and linked by the similarity of their expression
profiles. The map is for exploring the data; the conserved core and its clusters come from `scripts/ComPlEx/`. The page builds on
the clique network page of RComPlEx, whose MIT licence is in `scripts/clique_map/RCOMPLEX_LICENSE.md`. The steps are listed in `REPRODUCE.md`.

## Reproducing the analysis
1. Quantify reads (Salmon) against each species assembly, import with tximport, and VST-normalise
   (DESeq2). Call differential expression (DESeq2) per species and define orthogroups with
   OrthoFinder (as in Rodriguez et al. 2026, *Nat. Commun.* 17, doi:10.1038/s41467-026-75624-2).
2. Compute the 15 pairwise co-expressolog comparisons (`scripts/ComPlEx/ComPlEx.R`), which build
   each pair's mutual-rank networks (top 3 % of edges), and the per-species whole-genome networks of
   the resource (`scripts/networks/export_network_inputs.R`, then `build_coexpression_network.R`).
3. Extract the complete cliques and the conserved core (`complete_cliques.R`, `size_rule.R`, `core_cliques.R`,
   `clique_clusters.R`), and classify each core orthogroup as orthologous or paralogous (`orthology_class.R`).
4. Produce the figures, tables and numbers of the article from the deposited data: `REPRODUCE.md` lists every
   script with its inputs and outputs.

Paths in the scripts are relative to the repository root and expect the deposit's data under `data/`.

## Software
`pixi.toml` defines the environment (R with Bioconductor, Python and HMMER); `pixi install`, then `pixi run reproduce`.
The GO enrichment uses GO.db 3.23.1 (Gene Ontology release of 2026-01-23), topGO 2.64.0 and AnnotationDbi 1.74.0, installed from Bioconductor by
`scripts/setup/install_go_packages.R`.
OrthoFinder and Salmon are needed only for the upstream steps.

## How to cite
Please cite the article (Aro et al.), this code (doi:10.5281/zenodo.21628010) and the data deposit
(doi:10.17044/scilifelab.32747586). `CITATION.cff` gives the code citation in machine-readable form.

## Licence
The code is released under the MIT licence (`LICENSE`). Parts of `scripts/clique_map/clique_map_template.html` are from RComPlEx
(copyright Torgeir R. Hvidsten, MIT licence, `scripts/clique_map/RCOMPLEX_LICENSE.md`). The data deposit is released under CC BY 4.0.
