###############################################################
# Project:
# Integrative Multi-Omics Analysis Across CDGs
#
# Script:
# 04_raw_array_QC.R
#
# Purpose:
# Assess the quality of raw Affymetrix CEL files before
# normalization.
###############################################################
#load packages 
library(affy)
library(affyPLM)
library(here)
#create output folders
dir.create(
  here("results", "figures", "raw_qc"),
  recursive = TRUE,
  showWarnings = FALSE
)
# Locate all CEL files
cel_files <- list.files(
  here("data", "raw", "CEL"),
  pattern = "\\.CEL\\.gz$",
  full.names = TRUE
)

# Read CEL files into an AffyBatch object
raw_affy <- ReadAffy(
  filenames = cel_files
)
raw_affy
length(cel_files)

#generate the boxplot
png(
  here(
    "results",
    "figures",
    "raw_qc",
    "01_raw_boxplot.png"
  ),
  width = 2200,
  height = 1800,
  res = 300
)

boxplot(
  raw_affy,
  col = "lightblue",
  las = 2,
  main = "Raw Affymetrix Probe Intensities"
)

dev.off()

#generate density plot
png(
  here(
    "results",
    "figures",
    "raw_qc",
    "02_raw_density.png"
  ),
  width = 2200,
  height = 1800,
  res = 300
)

hist(
  raw_affy,
  main = "Density of Raw Probe Intensities",
  col = "lightblue",
  lwd = 2
)

dev.off()

###############################################################
# Fit Probe Level Model (PLM)
###############################################################

plm_fit <- fitPLM(raw_affy)
###############################################################
# Relative Log Expression (RLE)
###############################################################

png(
  here(
    "results",
    "figures",
    "raw_qc",
    "03_RLE_plot.png"
  ),
  width = 2200,
  height = 1800,
  res = 300
)

RLE(plm_fit,
    main = "Relative Log Expression (RLE)",
    col = "lightblue")

dev.off()
###############################################################
# Normalized Unscaled Standard Error (NUSE)
###############################################################

png(
  here(
    "results",
    "figures",
    "raw_qc",
    "04_NUSE_plot.png"
  ),
  width = 2200,
  height = 1800,
  res = 300
)

NUSE(plm_fit,
     main = "Normalized Unscaled Standard Error (NUSE)",
     col = "lightblue")

dev.off()
#Save PLM object
saveRDS(
  plm_fit,
  here(
    "data",
    "processed",
    "plm_fit.rds"
  )
)
