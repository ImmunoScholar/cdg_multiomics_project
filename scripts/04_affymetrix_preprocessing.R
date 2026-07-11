###############################################################
# Project:
# Integrative Multi-Omics Analysis Across CDGs
#
# Script:
# 04_affymetrix_preprocessing.R
#
# Purpose:
# Read raw Affymetrix CEL files and perform
# Robust Multi-array Average (RMA) normalization.
###############################################################
#load packages
library(affy)
library(here)
library(Biobase)
#create directory
dir.create(
  here(
    "data",
    "processed",
    "normalized"
  ),
  recursive = TRUE,
  showWarnings = FALSE
)
#locate CEL files
cel_files <- list.files(
  here(
    "data",
    "raw",
    "CEL"
  ),
  pattern = "\\.CEL\\.gz$",
  full.names = TRUE
)

length(cel_files)
#read CEL files 
raw_affy <- ReadAffy(
  filenames = cel_files
)
#inspect object 
raw_affy
sampleNames(raw_affy)





if (!requireNamespace("affyPLM", quietly = TRUE)) {
  BiocManager::install("affyPLM")
}

library(affyPLM)

packageVersion("affyPLM")