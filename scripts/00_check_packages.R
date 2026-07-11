packages <- c(
  "tidyverse",
  "GEOquery",
  "limma",
  "edgeR",
  "DESeq2",
  "clusterProfiler",
  "ReactomePA",
  "STRINGdb",
  "org.Hs.eg.db",
  "EnhancedVolcano",
  "pheatmap",
  "here",
  "renv"
)

installed <- sapply(packages, requireNamespace, quietly = TRUE)

data.frame(
  Package = packages,
  Installed = installed
)

packageVersion("clusterProfiler")
packageVersion("ReactomePA")
library(clusterProfiler)
library(ReactomePA)
library(enrichplot)
library(clusterProfiler)
library(ReactomePA)
