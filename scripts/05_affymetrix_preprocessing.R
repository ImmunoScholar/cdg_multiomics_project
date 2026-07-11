###############################################################
# Project:
# Integrative Multi-Omics Analysis Across CDGs
#
# Script:
# 05_affymetrix_preprocessing.R
#
# Purpose:
# Perform Robust Multi-array Average (RMA) normalization
# on raw Affymetrix CEL files.
###############################################################
#load packages
library(affy)
library(Biobase)
library(here)
#read CEL files
cel_files <- list.files(
  here("data", "raw", "CEL"),
  pattern = "\\.CEL\\.gz$",
  full.names = TRUE
)

raw_affy <- ReadAffy(
  filenames = cel_files
)
###############################################################
# RMA Normalization
###############################################################

norm_eset <- rma(raw_affy)
#inspect normalised object
norm_eset
expr_matrix_norm <- exprs(norm_eset)

summary(as.vector(expr_matrix_norm))
#save the normalised object
dir.create(
  here("data", "processed"),
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  norm_eset,
  here(
    "data",
    "processed",
    "GSE8440_RMA.rds"
  )
)
#export the normalised matrix
write.csv(
  expr_matrix_norm,
  here(
    "data",
    "processed",
    "GSE8440_RMA_expression.csv"
  ),
  row.names = TRUE
)