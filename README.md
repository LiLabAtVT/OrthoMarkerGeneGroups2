# OMG2: cross-species single-cell cluster annotation in plants

The `omg` R package annotates cell types in plant scRNA-seq and snRNA-seq data. It tests how much a cluster's marker genes overlap, through orthologs, with a reference panel of plant species and tissues.

## Install

```r
install.packages(c("dplyr", "tidyr", "tibble", "ggplot2", "reshape2", "magrittr"))
# install.packages("devtools")
devtools::install_github("LiLabAtVT/OrthoMarkerGeneGroups2")
```

## Example

The package includes a small example marker file (Arabidopsis genes), so you can try it without your own data.

```r
library(omg)

# Species in the bundled reference data
omg_list_species()

# Example input: one row per marker gene, with columns gene, cluster, avg_log2FC
markers <- system.file("extdata", "example_markers.csv", package = "omg")

# Check how many marker genes are found in the orthogroup table
omg_check_reference(markers)

# Predict cell types
omg(markers)
```

`omg()` writes a timestamped `output_YYYYMMDD_HHMMSS/` folder with `cell_type_predictions.csv`, `compare_15species_all.csv`, heatmaps, and a `pairwise/` folder.

To use your own data, pass your marker CSV instead: `omg("my_cluster_markers.csv", fdr = 0.05, top_n = 500)`.

## Main functions

| Function | What it does |
|---|---|
| `omg()` | Predicts cell types from cluster marker genes |
| `omg_check_reference()` | Checks how well a marker set maps to orthogroups |
| `omg_list_species()` | Lists the species in the reference data |
| `omg_paper_15species()` | Reference filter that reproduces the published 15-species figure |
| `omg_cell_type_groups()` | Default map that groups cell types |
| `omg_default_markers()`, `omg_default_orthogroups()` | Paths to the bundled reference data |

## To do

- [ ] Convert the existing scripts into a Bioconductor package
- [ ] BLAST2OMG: map genes from a new species to the existing OMG groups
- [ ] Add high-quality marker genes published through the end of 2026
- [ ] Single-cell quality control (QC) reports for the marker genes in the package
- [ ] Updated plant gene annotations based on 3′ UTR extensions found with single-cell data
- [ ] A function for large cross-species OMG heatmaps
- [ ] Update the R Shiny website
- [ ] Spatially validated marker genes
- [ ] Other features to be decided

## Citation

> Chau, T.N., Timilsena, P.R., Bathala, S.P., Kundu, S., Bargmann, B.O.R. & Li, S.
> Orthologous marker groups reveal broad cell identity conservation across plant
> single-cell transcriptomes. *Nature Communications* 16, 201 (2025).
> https://doi.org/10.1038/s41467-024-55755-0
