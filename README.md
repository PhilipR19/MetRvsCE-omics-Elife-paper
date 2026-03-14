# MetRvsCE-transcriptomics

Reproducibility repository for transcriptomics analyses and figure generation.

## Repository structure

- `R/`: analysis scripts and reusable helper functions.
- `data/`: processed count matrices, metadata, and annotation resources required to run the analyses.
- `README.md`: repository overview and reproducibility instructions.
- `renv.lock`: pinned R package environment.
- `.gitignore`: local/generated files excluded from version control.
- `DESCRIPTION`: project metadata and dependency declarations.

## Scope of analyses in this release

This cleaned repository retains the RNA-seq workflows needed for:

- Differential expression gene (DEG) lists
- GSEA input/ranked lists
- GSEA analysis
- Volcano plots
- PCA plots
- UpSet plots
- Gene-regulation classification
- Top-30 heatmaps for DEGs
- Signal log-ratio (SLR) plots

## Reproducibility

1. Install R and `renv`.
2. Open an R session from the repository root and restore dependencies:

```r
install.packages("renv")
renv::restore()
renv::status()
```

3. For subsequent sessions, load the project library before running analyses:

```r
renv::load()
```

4. Run the main analysis workflows:
   - `R/Publication-analysis.Rmd`
   - `R/Cross-tissue analysis.Rmd`

## Citation and licensing

Please see `CITATION.cff` for citation metadata and `LICENSE` for reuse terms.
