###############################################################
# Project:
# Integrative Multi-Omics Analysis Across CDGs
#
# Script:
# 06_exploratory_analysis.R
#
# Purpose:
# Exploratory analysis of normalized Affymetrix data
# before differential expression analysis.
###############################################################
#load packages
library(Biobase)
library(tidyverse)
library(here)
library(pheatmap)
#create folders
dir.create(
  here("results", "figures", "exploratory"),
  recursive = TRUE,
  showWarnings = FALSE
)
#load normalised dataset
norm_eset <- readRDS(
  here(
    "data",
    "processed",
    "GSE8440_RMA.rds"
  )
)

expr_matrix <- exprs(norm_eset)
#load sample annotation

head(colnames(expr_matrix))

head(sample_annotation$title)
sample_annotation <- read.csv(
  here(
    "data",
    "processed",
    "sample_annotation.csv"
  ),
  row.names = 1
)
all(
  gsub("\\.CEL\\.gz", "", colnames(expr_matrix)) ==
    rownames(sample_annotation)
)

head(colnames(expr_matrix))

head(sample_annotation)

rownames(sample_annotation)




ncol(expr_matrix)

nrow(sample_annotation)

colnames(sample_annotation)





###############################################################
# Principal Component Analysis
###############################################################

# Transpose expression matrix:
# prcomp() expects samples in rows and genes in columns
pca <- prcomp(
  t(expr_matrix),
  scale. = TRUE
)

# Percentage of variance explained
percentVar <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

# Build PCA dataframe
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = sample_annotation$Group,
  Subtype = sample_annotation$Subtype,
  Patient = sample_annotation$Patient
)
#PCA colored by group
library(ggplot2)

ggplot(
  pca_df,
  aes(
    PC1,
    PC2,
    colour = Group
  )
) +
  
  geom_point(size = 4) +
  
  theme_classic(base_size = 14) +
  
  labs(
    title = "Principal Component Analysis",
    x = paste0(
      "PC1 (",
      round(percentVar[1], 1),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      round(percentVar[2], 1),
      "%)"
    )
  )

ggsave(
  
  here(
    "results",
    "figures",
    "exploratory",
    "03_PCA_Group.png"
  ),
  
  width = 8,
  height = 6,
  dpi = 300
  
)
#PCA colored by CDG subtype
ggplot(
  pca_df,
  aes(
    PC1,
    PC2,
    colour = Subtype
  )
) +
  
  geom_point(size = 4) +
  
  theme_classic(base_size = 14) +
  
  labs(
    title = "PCA by CDG Subtype",
    x = paste0(
      "PC1 (",
      round(percentVar[1], 1),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      round(percentVar[2], 1),
      "%)"
    )
  )

ggsave(
  
  here(
    "results",
    "figures",
    "exploratory",
    "04_PCA_Subtype.png"
  ),
  
  width = 8,
  height = 6,
  dpi = 300
  
)
#inspect variance explained
round(percentVar[1:10], 2)





###############################################################
# Hierarchical clustering of samples
###############################################################

sample_dist <- dist(
  t(expr_matrix),
  method = "euclidean"
)

sample_hclust <- hclust(
  sample_dist,
  method = "complete"
)

png(
  here(
    "results",
    "figures",
    "exploratory",
    "05_Hierarchical_Clustering.png"
  ),
  width = 1800,
  height = 1400,
  res = 300
)

plot(
  
  sample_hclust,
  
  labels = sample_annotation$Patient,
  
  main = "Hierarchical Clustering of Samples",
  
  xlab = "",
  
  sub = "",
  
  cex = 0.8
  
)

dev.off()
plot(sample_hclust)