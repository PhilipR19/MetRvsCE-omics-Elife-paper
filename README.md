# MetRvsCE-transcriptomics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19024718.svg)](https://doi.org/10.5281/zenodo.19024718)

This repository contains the code and processed data required to reproduce the transcriptomic analyses and figures associated with the manuscript.

A citable archived snapshot of this repository is available on Zenodo:  
https://doi.org/10.5281/zenodo.19024718

---

## Repository structure

- `R/` – analysis scripts and reusable helper functions  
- `data/` – processed count matrices, metadata, and annotation resources required to run the analyses  
- `README.md` – repository overview and reproducibility instructions  
- `renv.lock` – pinned R package environment for reproducible package versions  
- `.gitignore` – files excluded from version control  
- `DESCRIPTION` – project metadata and dependency declarations  

---

## Scope of analyses in this release

This cleaned repository retains the RNA-seq workflows required to reproduce the main transcriptomic analyses, including:

- Differential expression gene (DEG) analysis  
- Generation of ranked gene lists for enrichment analysis  
- Gene Set Enrichment Analysis (GSEA)  
- Volcano plots  
- Principal component analysis (PCA) plots  
- UpSet plots for DEG overlap  
- Gene-regulation classification  
- Top-30 DEG heatmaps  
- Signal log-ratio (SLR) plots  

---

## Reproducibility

The analysis environment is managed using **renv**.

### 1. Install dependencies

1. Open an R session in the repository root and run:

```r
install.packages("renv")
renv::restore()
renv::status()
```

2. For subsequent sessions, load the project library before running analyses:

```r
renv::load()
```

3. Run the main analysis workflows:
   - `R/Publication-analysis.Rmd`
   - `R/Cross-tissue analysis.Rmd`

## Citation and licensing

Please see `CITATION.cff` for citation metadata and `LICENSE` for reuse terms.
