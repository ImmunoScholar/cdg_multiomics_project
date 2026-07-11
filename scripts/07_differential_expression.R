###############################################################
## Differential Expression Analysis using limma
###############################################################

library(Biobase)
library(limma)
library(tidyverse)
library(here)
library(EnhancedVolcano)
#Create output folder
dir.create(
  here("results", "differential_expression"),
  recursive = TRUE,
  showWarnings = FALSE
)
###############################################################
# Load normalized ExpressionSet
###############################################################

eset <- readRDS(
  here(
    "data",
    "processed",
    "GSE8440_RMA.rds"
  )
)
expr_matrix <- exprs(eset)
sample_annotation <- read.csv(
  here(
    "data",
    "processed",
    "sample_annotation.csv"
  )
)





eset <- readRDS(
  here("data", "processed", "GSE8440_RMA.rds")
)

expr_matrix <- exprs(eset)

dim(expr_matrix)

head(colnames(expr_matrix))

#load sample annotations
sample_annotation <- read.csv(
  here(
    "data",
    "processed",
    "sample_annotation.csv"
  ),
  stringsAsFactors = FALSE
)

head(sample_annotation)

colnames(sample_annotation)
#verify sample order
all(
  colnames(expr_matrix) ==
    sample_annotation$SampleID
)

sample_annotation <- sample_annotation %>%
  dplyr::select(-X)




###############################################################
## Convert Group into a factor
###############################################################

sample_annotation$Group <-
  factor(
    sample_annotation$Group,
    levels = c(
      "Control",
      "CDG"
    )
  )

levels(sample_annotation$Group)
###############################################################
## Build design matrix
###############################################################

design <- model.matrix(
  ~ Group,
  data = sample_annotation
)

design
dim(design)
head(design)


levels(sample_annotation$Group)
dim(design)
colnames(design)
head(design)

###############################################################
## Fit linear model
###############################################################

fit <- lmFit(
  expr_matrix,
  design
)
###############################################################
## Empirical Bayes moderation
###############################################################

fit <- eBayes(fit)
###############################################################
## Extract all differential expression results
###############################################################

deg_all <- topTable(
  fit,
  coef = "GroupCDG",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)
#inspect results
head(deg_all)

dim(deg_all)

colnames(deg_all)


###############################################################
## Save all differential expression results
###############################################################

write.csv(
  deg_all,
  here(
    "results",
    "differential_expression",
    "DEG_all.csv"
  ),
  row.names = TRUE
)
###############################################################
## Significant probes
###############################################################

deg_sig <- deg_all %>%
  filter(adj.P.Val < 0.05)
#count significant probes
nrow(deg_sig)
#count-up and down-regulated probes
upregulated <- sum(deg_sig$logFC > 0)

downregulated <- sum(deg_sig$logFC < 0)

summary_table <- tibble(
  Total_Probes = nrow(deg_all),
  Significant = nrow(deg_sig),
  Upregulated = upregulated,
  Downregulated = downregulated
)

summary_table
#save outputs
write.csv(
  deg_sig,
  here(
    "results",
    "differential_expression",
    "DEG_significant.csv"
  ),
  row.names = TRUE
)

write.csv(
  summary_table,
  here(
    "results",
    "differential_expression",
    "DEG_summary.csv"
  ),
  row.names = FALSE
)


#add
dir.create(
  here("results", "tables"),
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  deg_all,
  here("results", "tables", "DEG_all.csv")
)

write.csv(
  deg_sig,
  here("results", "tables", "DEG_significant.csv")
)

write.csv(
  summary_table,
  here("results", "tables", "DEG_summary.csv"),
  row.names = FALSE
)
#verify
list.files(
  here("results", "tables"),
  full.names = TRUE
)