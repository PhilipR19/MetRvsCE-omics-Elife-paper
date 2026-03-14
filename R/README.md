# R folder overview

This folder contains the analysis code needed for the Zenodo publication snapshot.

## Included files

- `Publication-analysis.Rmd`: publication-facing workflow for DEG lists, GSEA, volcano/PCA/UpSet plots, top-30 heatmaps, and SLR plots.
- `Cross-tissue analysis.Rmd`: cross-tissue overlap analysis workflow.
- `functions_new.R`: reusable analysis and plotting functions used by `Publication-analysis.Rmd`.
- `functions_cross.R`: supporting utilities used by `Cross-tissue analysis.Rmd`.
- `package-loading.R`: centralized package loading.
