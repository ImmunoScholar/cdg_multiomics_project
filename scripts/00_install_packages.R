# Install BiocManager if needed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# CRAN packages
install.packages(c(
  "tidyverse",
  "pheatmap",
  "EnhancedVolcano",
  "ggplot2",
  "patchwork",
  "readxl",
  "writexl",
  "janitor",
  "here",
  "renv"
))

# Bioconductor packages
BiocManager::install(c(
  "GEOquery",
  "DESeq2",
  "edgeR",
  "limma",
  "clusterProfiler",
  "ReactomePA",
  "org.Hs.eg.db",
  "STRINGdb",
  "Biobase"
))


#additional installations
BiocManager::install(c(
  "EnhancedVolcano",
  "ComplexHeatmap",
  "fgsea",
  "msigdbr",
  "biomaRt",
  "AnnotationDbi",
  "GSVA"
))

BiocManager::install("clusterProfiler")
BiocManager::install("ReactomePA")
BiocManager::install("enrichplot")
