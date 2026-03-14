# Core packages
library(tidyverse)
library(here)
library(conflicted)

# Parallel processing
library(BiocParallel)
BPPARAM <- MulticoreParam(workers = 7)
register(BPPARAM)

# Bioconductor packages
library(DESeq2)
library(apeglm)
library(clusterProfiler)
library(DOSE)
library(pathview)
library(org.Mm.eg.db)

# Visualization packages
library(ggprism)
library(ggfortify)
library(dendextend)
library(ggrepel)
library(ggchicklet)
library(PCAtools)
library(factoextra)
library(ggalt)
library(ggh4x)
library(ComplexHeatmap)

# Additional utility packages
library(magick)
library(circlize)
library(cowplot)
library(pheatmap)
library(vroom)
library(fs)
library(Hmisc)
library(remotes)
library(biomaRt)
library(writexl)
library(readxl)
library(data.table)
library(patchwork)
library(scales)
library(broom)
