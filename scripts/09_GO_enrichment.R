#load packages
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(here)
#read annotated DEGs
deg <- read.csv(
  here(
    "results",
    "tables",
    "DEG_significant_annotated.csv"
  )
)
#remove genes without symbols
deg <- read.csv(
  here(
    "results",
    "tables",
    "DEG_significant_annotated.csv"
  )
)
#collapse duplicate probes
deg_gene <- deg %>%
  dplyr::filter(
    !is.na(SYMBOL),
    SYMBOL != ""
  ) %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::distinct(
    SYMBOL,
    .keep_all = TRUE
  )
#verify
nrow(deg)
nrow(deg_gene)

sum(duplicated(deg_gene$SYMBOL))


#convert gene symbols to Entrez IDs
gene_ids <- bitr(
  deg_gene$SYMBOL,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
#inspect conversion
head(gene_ids)

dim(gene_ids)

sum(duplicated(gene_ids$ENTREZID))
#check
length(unique(gene_ids$SYMBOL))

#GO biological process enrichment
ego_bp <- enrichGO(
  gene          = gene_ids$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)
#inspect enrichment object
ego_bp

head(as.data.frame(ego_bp))
#save
dir.create(
  here("results", "GO"),
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  as.data.frame(ego_bp),
  here("results", "GO", "GO_BP_results.csv"),
  row.names = FALSE
)


#dotplot
pdf(
  here("results", "GO", "GO_BP_dotplot.pdf"),
  width = 10,
  height = 8
)

dotplot(
  ego_bp,
  showCategory = 20
)

dev.off()
#barplot
pdf(
  here("results", "GO", "GO_BP_barplot.pdf"),
  width = 10,
  height = 8
)

barplot(
  ego_bp,
  showCategory = 20
)

dev.off()


#save the GO table
dir.create(
  here("results","tables"),
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  as.data.frame(ego_bp),
  here(
    "results",
    "tables",
    "GO_BP_results.csv"
  ),
  row.names = FALSE
)

#enrichment map
ego_bp <- pairwise_termsim(ego_bp)

pdf(
  here(
    "results",
    "figures",
    "GO_BP_emap.pdf"
  ),
  width = 12,
  height = 10
)

emapplot(
  ego_bp,
  showCategory = 40
)

dev.off()
#gene-concept network
pdf(
  here(
    "results",
    "figures",
    "GO_BP_cnetplot.pdf"
  ),
  width = 14,
  height = 10
)

cnetplot(
  ego_bp,
  showCategory = 10,
  circular = FALSE,
  colorEdge = TRUE
)

dev.off()
#verify
args(cnetplot)

#simpler
pdf(
  here(
    "results",
    "figures",
    "GO_BP_cnetplot.pdf"
  ),
  width = 14,
  height = 10
)

cnetplot(
  ego_bp,
  showCategory = 10
)

dev.off()