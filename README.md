# OMG2: cross-species single-cell cluster annotation in plants

The `omg` R package annotates cell types in plant scRNA-seq and snRNA-seq data. It tests how much a cluster's marker genes overlap, through orthologs, with a reference panel of plant species and tissues.

## Install

```r
install.packages(c("dplyr", "tidyr", "tibble", "ggplot2", "gridExtra", "reshape2", "magrittr"))
# install.packages("devtools")
devtools::install_github("LiLabAtVT/OrthoMarkerGeneGroups2")
```

## Example: tomato root

We include marker genes from tomato root from our published paper ([*Nature Plants*](https://doi.org/10.1038/s41477-023-01567-x); GEO: GSE212405) as a test dataset.

```r
library(omg)

# Example input: one row per marker gene, with columns gene, clusterName, avg_log2FC
markers <- system.file("extdata", "tomato_root_markers.csv.gz", package = "omg")

# Check how many marker genes are found in the orthogroup table
omg_check_reference(markers)

# Reference: the published 15-species panel, without tomato root
ref <- subset(omg_paper_15species(),
              !(species == "solanum_lycopersicum" & tissue == "Root"))

# Predict cell types and draw the heatmaps
res <- omg(markers, reference_filter = ref)
```

`omg()` writes a timestamped `output_YYYYMMDD_HHMMSS/` folder with:

| File | What it holds |
|---|---|
| `cell_type_predictions.csv` | Predicted cell type and confidence for each cluster |
| `compare_15species_all.csv` | Every cluster against every reference cell type: shared OMGs, p-value, significant or not |
| `extract_table_significant.csv` | Significant matches only, sorted by FDR (open it in Excel to explore) |
| `compare_15species_heatmap.pdf` | Overview of all significant matches plus a zoom on the top 3 per cluster (below) |
| `compare_15species_heatmap_significant.pdf` | All significant matches with labels |
| `pairwise/` | One comparison table and heatmap per reference species and tissue |

![Overview of all significant matches and the top 3 matches per tomato root cluster](man/figures/README-heatmap.png)

**A. Overview:** every reference cell type with a significant match, sorted cluster by cluster and then by p-value. Red boxes mark each cluster's top 3 matches. **B. Zoom:** those top matches, with the number of shared OMGs. For example, cluster 9 matches root hair in *Arabidopsis*, *Medicago* and maize, and cluster 10 matches xylem.

To redraw the heatmap with a different number of top matches, or with every significant match labelled:

```r
omg_heatmap(res, top_n = 5, file = "heatmap_top5.pdf")
omg_heatmap(res, top_n = NULL, file = "heatmap_significant.pdf")
```

To use your own data, pass your marker CSV instead: `omg("my_cluster_markers.csv", fdr = 0.05, top_n = 500)`.

## Main functions

| Function | What it does |
|---|---|
| `omg()` | Predicts cell types from cluster marker genes |
| `omg_heatmap()` | Redraws the cross-species heatmap: overview plus top matches, or all significant matches |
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
