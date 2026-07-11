#load packages 
library(tidyverse)
library(here)

library(AnnotationDbi)
library(hgu133a.db)

library(EnhancedVolcano)

BiocManager::install("hgu133a.db")
library(hgu133a.db)

packageVersion("hgu133a.db")

#read DEG table
deg_all <- read.csv(
  here(
    "results",
    "tables",
    "DEG_all.csv"
  ),
  row.names = 1
)
deg_all$ProbeID <- rownames(deg_all)
annotation <- AnnotationDbi::select(
  hgu133a.db,
  keys = deg_all$ProbeID,
  columns = c(
    "SYMBOL",
    "GENENAME",
    "ENTREZID"
  ),
  keytype = "PROBEID"
)
deg_annotated <-
  left_join(
    deg_all,
    annotation,
    by = c(
      "ProbeID" = "PROBEID"
    )
  )
dim(deg_annotated)

sum(is.na(deg_annotated$SYMBOL))

sum(duplicated(deg_annotated$ProbeID))

sum(duplicated(deg_annotated$SYMBOL))

head(deg_annotated)
write.csv(
  deg_annotated,
  here(
    "results",
    "tables",
    "DEG_annotated.csv"
  ),
  row.names = FALSE
)
deg_sig <-
  deg_annotated %>%
  filter(adj.P.Val < 0.05)
write.csv(
  deg_sig,
  here(
    "results",
    "tables",
    "DEG_significant_annotated.csv"
  ),
  row.names = FALSE
)


#volcano plot
dir.create(
  here("results", "figures"),
  recursive = TRUE,
  showWarnings = FALSE
)
#generate plot
pdf(
  here(
    "results",
    "figures",
    "Volcano_CDG_vs_Control.pdf"
  ),
  width = 8,
  height = 7
)

EnhancedVolcano(
  deg_annotated,
  lab = deg_annotated$SYMBOL,
  x = "logFC",
  y = "adj.P.Val",
  pCutoff = 0.05,
  FCcutoff = 1,
  pointSize = 2,
  labSize = 3,
  title = "CDG vs Control",
  subtitle = "Affymetrix HG-U133A",
  caption = paste(
    "Significant genes:",
    sum(deg_annotated$adj.P.Val < 0.05)
  )
)

dev.off()