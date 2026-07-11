###############################################################
# Project:
# Integrative Multi-Omics Analysis for Candidate Biomarker
# Prioritization Across Congenital Disorders of Glycosylation
#
# Script:
# 02_metadata_preparation.R
#
# Purpose:
# Prepare a clean sample annotation table for downstream analyses.
###############################################################
#load packages 
library(tidyverse)
library(here)
#read the metadata
metadata <- read.csv(
  here(
    "data",
    "raw",
    "transcriptomics",
    "GSE8440_sample_metadata.csv"
  ),
  stringsAsFactors = FALSE
)
#inspect the metadata 
glimpse(metadata)

colnames(metadata)
#create a working table 
annotation <- metadata %>%
  dplyr::select(
    title,
    characteristics_ch1,
    description
  )
#explore the sample labels
unique(annotation$title)
unique(annotation$characteristics_ch1)

###############################################################
# Create clean sample annotation table
###############################################################

library(stringr)

sample_annotation <- annotation %>%
  mutate(
    
    # Assign analysis group
    Group = if_else(
      str_detect(title, "healthy control"),
      "Control",
      "CDG"
    ),
    
    # Extract CDG subtype (Ic, Ie, Ig)
    Subtype = if_else(
      Group == "CDG",
      str_extract(title, "Ic|Ie|Ig"),
      "Control"
    ),
    
    # Extract patient identifier
    Patient = case_when(
      
      Group == "CDG" ~
        str_extract(title, "(?<=patient )[A-Z]{2}"),
      
      TRUE ~
        str_extract(title, "(?<=Individual )[A-Z]{2}")
    ),
    
    # Extract replicate number
    Replicate = as.integer(
      str_extract(title, "[123]$")
    )
    
  ) %>%
  
  select(
    title,
    Group,
    Subtype,
    Patient,
    Replicate
  )
#verify the parsing
print(sample_annotation)

table(sample_annotation$Group)

table(sample_annotation$Subtype)

table(sample_annotation$Patient)
#save annotation 
write.csv(
  sample_annotation,
  here(
    "data",
    "processed",
    "sample_annotation.csv"
  ),
  row.names = FALSE
)