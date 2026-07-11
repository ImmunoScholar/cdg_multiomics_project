###############################################################
# Project:
# Integrative Multi-Omics Analysis for Candidate Biomarker
# Prioritization Across Congenital Disorders of Glycosylation
#
# Script:
# 01_download_GEO.R
#
# Purpose:
# Download and inspect transcriptomic datasets from GEO.
#
# Author:
# Priya Dharshani V 
#
# Date:
# 10/07/2026
###############################################################
#Load Packages 
library(GEOquery)
library(Biobase)
library(tidyverse)
library(here)
#Create Directories
dirs <- c(
  here("data", "raw", "transcriptomics"),
  here("logs")
)

for (d in dirs) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
}
#Define the GEO Accession
geo_id <- "GSE8440"
#download dataset
gse <- getGEO(
  geo_id,
  GSEMatrix = TRUE,
  AnnotGPL = TRUE
)
#handle multiple platforms 
length(gse)
if (length(gse) > 1) {
  message("Multiple platforms detected.")
}

eset <- gse[[1]]
#extract data
expr_matrix <- exprs(eset)
pheno_data <- pData(eset)
feature_data <- fData(eset)
#save everything 
saveRDS(
  eset,
  here("data", "raw", "transcriptomics",
       paste0(geo_id, ".rds"))
)

write.csv(
  expr_matrix,
  here("data", "raw", "transcriptomics",
       paste0(geo_id, "_expression.csv")),
  row.names = TRUE
)

write.csv(
  pheno_data,
  here("data", "raw", "transcriptomics",
       paste0(geo_id, "_pheno.csv")),
  row.names = TRUE
)

write.csv(
  feature_data,
  here("data", "raw", "transcriptomics",
       paste0(geo_id, "_feature.csv")),
  row.names = TRUE
)
#dataset summary 
cat("=====================================\n")
cat("Dataset:", geo_id, "\n")
cat("Platform:", annotation(eset), "\n")
cat("Samples:", ncol(expr_matrix), "\n")
cat("Features:", nrow(expr_matrix), "\n")
cat("=====================================\n")
#session information 
sessionInfo()






dim(expr_matrix)
dim(pheno_data)
dim(feature_data)
colnames(pheno_data)

# View sample information
pheno_summary <- pheno_data[, c("title", "characteristics_ch1", "description")]

# Display in console
print(pheno_summary)

# Save for inspection
write.csv(
  pheno_summary,
  here("data", "raw", "transcriptomics", "GSE8440_sample_metadata.csv"),
  row.names = FALSE
)
#save expressionset
saveRDS(
  eset,
  here("data", "raw", "transcriptomics", "GSE8440.rds")
)
#save expression matrix
write.csv(
  expr_matrix,
  here("data", "raw", "transcriptomics", "GSE8440_expression.csv"),
  row.names = TRUE
)
#save phenotype data 
write.csv(
  pheno_data,
  here("data", "raw", "transcriptomics", "GSE8440_pheno.csv"),
  row.names = TRUE
)
#save feature annotation
write.csv(
  feature_data,
  here("data", "raw", "transcriptomics", "GSE8440_feature.csv"),
  row.names = TRUE
)
source("01_download_GEO.R")
#verify
list.files(
  here("data", "raw", "transcriptomics"),
  full.names = FALSE
)