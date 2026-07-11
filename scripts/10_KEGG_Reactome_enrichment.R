#load packages
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(tidyverse)
library(here)
library(enrichplot)
#load annotated DEG table 
deg <- read.csv(
  here(
    "results",
    "tables",
    "DEG_annotated.csv"
  )
)
#remove genes without Entrez IDs
gene_ids <- deg %>%
  dplyr::filter(!is.na(ENTREZID)) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)
#verify
nrow(gene_ids)

length(unique(gene_ids$ENTREZID))
#KEGG Enrichment
ekegg <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)
#check
ekegg

head(as.data.frame(ekegg))
#convert IDs to gene symbols
ekegg <- setReadable(
  ekegg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)
#save KEGG table
write.csv(
  as.data.frame(ekegg),
  here(
    "results",
    "tables",
    "KEGG_results.csv"
  ),
  row.names = FALSE
)



#KEGG Dotplot
pdf(
  here(
    "results",
    "figures",
    "KEGG_dotplot.pdf"
  ),
  width = 10,
  height = 8
)

dotplot(
  ekegg,
  showCategory = 20
)

dev.off()
#KEGG Barplot
pdf(
  here(
    "results",
    "figures",
    "KEGG_barplot.pdf"
  ),
  width = 10,
  height = 8
)

barplot(
  ekegg,
  showCategory = 20
)

dev.off()
#reactome enrichment
ereact <- enrichPathway(
  gene = gene_ids$ENTREZID,
  organism = "human",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)
#check
ereact

head(as.data.frame(ereact))
#save reactome table
write.csv(
  as.data.frame(ereact),
  here(
    "results",
    "tables",
    "Reactome_results.csv"
  ),
  row.names = FALSE
)
#reactome dotplot
pdf(
  here(
    "results",
    "figures",
    "Reactome_dotplot.pdf"
  ),
  width = 10,
  height = 8
)

dotplot(
  ereact,
  showCategory = 20
)

dev.off()
#reactome barplot
pdf(
  here(
    "results",
    "figures",
    "Reactome_barplot.pdf"
  ),
  width = 10,
  height = 8
)

barplot(
  ereact,
  showCategory = 20
)

dev.off()