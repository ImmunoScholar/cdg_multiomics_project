###############################################################
## 12_GSEA.R
## Gene Set Enrichment Analysis (GSEA)
###############################################################

library(here)
library(dplyr)

library(clusterProfiler)
library(org.Hs.eg.db)

library(enrichplot)
library(ggplot2)
#create output folders
dir.create(
  here("results", "tables"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  here("results", "figures"),
  recursive = TRUE,
  showWarnings = FALSE
)
#load differential expression table
deg_all <- read.csv(
  here(
    "results",
    "tables",
    "DEG_annotated.csv"
  )
)
head(deg_annotated)
colnames(deg_annotated)

deg_all <- deg_all %>%
  dplyr::filter(
    !is.na(ENTREZID)
  )
deg_ranked <- deg_all %>%
  dplyr::group_by(ENTREZID) %>%
  dplyr::slice_max(
    order_by = abs(logFC),
    n = 1,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()
nrow(deg_ranked)

sum(duplicated(deg_ranked$ENTREZID))
geneList <- deg_ranked$logFC

names(geneList) <- deg_ranked$ENTREZID

geneList <- sort(
  geneList,
  decreasing = TRUE
)
length(geneList)

head(geneList)

tail(geneList)

sum(is.na(geneList))

#Run GO GESA
gsea_go <- gseGO(
  geneList = geneList,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)
#inspect 
gsea_go

head(as.data.frame(gsea_go))

#save GO GESA table 
write.csv(
  as.data.frame(gsea_go),
  here(
    "results",
    "tables",
    "GSEA_GO.csv"
  ),
  row.names = FALSE
)
#GO Dotplot
pdf(
  here(
    "results",
    "figures",
    "GSEA_GO_dotplot.pdf"
  ),
  width = 10,
  height = 8
)

dotplot(
  gsea_go,
  showCategory = 20
)

dev.off()
#GO Ridgeplot
pdf(
  here(
    "results",
    "figures",
    "GSEA_GO_ridgeplot.pdf"
  ),
  width = 11,
  height = 8
)

ridgeplot(
  gsea_go,
  showCategory = 20
)

dev.off()
#GO enrichment Plot
top_go <- gsea_go@result$ID[1]

pdf(
  here(
    "results",
    "figures",
    "GSEA_GO_enrichment.pdf"
  ),
  width = 10,
  height = 8
)

gseaplot2(
  gsea_go,
  geneSetID = top_go,
  title = gsea_go@result$Description[1]
)

dev.off()
#KEGG GESA
gsea_kegg <- gseKEGG(
  geneList = geneList,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)
#inspect
gsea_kegg

head(as.data.frame(gsea_kegg))