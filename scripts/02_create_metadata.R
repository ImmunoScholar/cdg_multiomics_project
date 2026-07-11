###############################################################
# Build canonical sample metadata for GSE8440
###############################################################

library(Biobase)
library(tidyverse)
library(here)

#--------------------------------------------------------------
# Load ExpressionSet
#--------------------------------------------------------------

eset <- readRDS(
  here(
    "data",
    "raw",
    "transcriptomics",
    "GSE8440.rds"
  )
)

#--------------------------------------------------------------
# Extract phenotype data
#--------------------------------------------------------------

metadata <- pData(eset)

#--------------------------------------------------------------
# Keep useful variables
#--------------------------------------------------------------

sample_annotation <- metadata %>%
  dplyr::select(
    geo_accession,
    title,
    characteristics_ch1,
    description
  )
#create biological variables
sample_annotation <- sample_annotation %>%
  
  mutate(
    
    Group = ifelse(
      grepl("healthy", title, ignore.case = TRUE),
      "Control",
      "CDG"
    ),
    
    Subtype = case_when(
      
      grepl("Ic", title) ~ "Ic",
      
      grepl("Ie", title) ~ "Ie",
      
      grepl("Ig", title) ~ "Ig",
      
      TRUE ~ "Control"
      
    ),
    
    Patient = stringr::str_extract(
      title,
      "(ME|BO|AE|VB|CA|YU|OR|MA|HA|HK|MG|PT)"
    )
  )
#set row names 
rownames(sample_annotation) <-
  sample_annotation$geo_accession
#save
write.csv(
  
  sample_annotation,
  
  here(
    "data",
    "processed",
    "sample_annotation.csv"
  ),
  
  row.names = TRUE
  
)
#verify
head(sample_annotation)

table(sample_annotation$Group)

table(sample_annotation$Subtype)

table(sample_annotation$Patient)