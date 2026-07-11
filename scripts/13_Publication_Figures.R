############################################################
## 13_Publication_Figures.R
############################################################

library(here)
library(ggplot2)
library(EnhancedVolcano)
library(clusterProfiler)
library(enrichplot)
library(pheatmap)
library(viridis)
library(RColorBrewer)
library(dplyr)
library(ComplexHeatmap)
library(circlize)

dir.create(
  here("results","publication_figures"),
  recursive = TRUE,
  showWarnings = FALSE
)
#section 2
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

deg_annotated <- read.csv(
  here(
    "results",
    "tables",
    "DEG_annotated.csv"
  )
)

ego_bp <- readRDS(
  here(
    "results",
    "R_objects",
    "GO_BP.rds"
  )
)

ekegg <- readRDS(
  here(
    "results",
    "R_objects",
    "KEGG.rds"
  )
)

ereact <- readRDS(
  here(
    "results",
    "R_objects",
    "Reactome.rds"
  )
)

gsea_go <- readRDS(
  here(
    "results",
    "R_objects",
    "GSEA_GO.rds"
  )
)

gsea_kegg <- readRDS(
  here(
    "results",
    "R_objects",
    "GSEA_KEGG.rds"
  )
)
#section 3
theme_set(
  
  theme_bw(base_size = 13) +
    
    theme(
      
      panel.grid = element_blank(),
      
      axis.text = element_text(colour = "black"),
      
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      
      legend.title = element_text(
        face = "bold"
      )
      
    )
  
)
############################################################
## Figure 1: Principal Component Analysis
############################################################

pca <- prcomp(
  t(expr_matrix),
  center = TRUE,
  scale. = FALSE
)

percentVar <- round(
  100 * (pca$sdev^2 / sum(pca$sdev^2)),
  2
)
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  sample_annotation
)
pca_plot <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Group
  )
) +
  
  geom_point(
    size = 4,
    alpha = 0.9
  ) +
  
  labs(
    title = "Principal Component Analysis",
    subtitle = "RMA-normalized Affymetrix HG-U133A expression profiles",
    x = paste0(
      "PC1 (",
      percentVar[1],
      "%)"
    ),
    y = paste0(
      "PC2 (",
      percentVar[2],
      "%)"
    ),
    color = "Group"
  ) +
  
  scale_color_manual(
    values = c(
      "Control" = "#1F77B4",
      "CDG" = "#D62728"
    )
  ) +
  
  coord_equal()

pca_plot
ggsave(
  filename = here(
    "results",
    "publication_figures",
    "Figure1_PCA.pdf"
  ),
  plot = pca_plot,
  width = 7,
  height = 6
)

ggsave(
  filename = here(
    "results",
    "publication_figures",
    "Figure1_PCA.png"
  ),
  plot = pca_plot,
  width = 7,
  height = 6,
  dpi = 600
)
############################################################
## Figure 2: Volcano Plot
############################################################

volcano_plot <- EnhancedVolcano(
  
  deg_annotated,
  
  lab = deg_annotated$SYMBOL,
  
  x = "logFC",
  
  y = "adj.P.Val",
  
  pCutoff = 0.05,
  
  FCcutoff = 1,
  
  pointSize = 2.2,
  
  labSize = 3,
  
  drawConnectors = TRUE,
  
  widthConnectors = 0.4,
  
  max.overlaps = 30,
  
  boxedLabels = FALSE,
  
  legendPosition = "right",
  
  title = "Differential Gene Expression",
  
  subtitle = "CDG vs Control",
  
  caption = paste0(
    sum(deg_annotated$adj.P.Val < 0.05),
    " significant probes (FDR < 0.05)"
  )
  
)

volcano_plot

#
library(EnhancedVolcano)

volcano_plot <- EnhancedVolcano(
  deg_annotated,
  lab = deg_annotated$SYMBOL,
  x = "logFC",
  y = "adj.P.Val",
  pCutoff = 0.05,
  FCcutoff = 1,
  pointSize = 2,
  labSize = 3,
  title = "CDG vs Control",
  subtitle = "Affymetrix HG-U133A",
  caption = paste(
    "Significant genes:",
    sum(deg_annotated$adj.P.Val < 0.05)
  )
)
volcano_plot
#save
pdf(
  here(
    "results",
    "publication_figures",
    "Figure2_Volcano.pdf"
  ),
  width = 8,
  height = 7
)

print(volcano_plot)

dev.off()


#GO Biological Process Dotplot
library(enrichplot)

go_dotplot <- dotplot(
  ego_bp,
  showCategory = 20,
  font.size = 11,
  title = "GO Biological Process Enrichment"
)

go_dotplot

#
library(enrichplot)

go_dotplot <- dotplot(
  ego_bp,
  showCategory = 20,
  font.size = 11,
  title = "GO Biological Process Enrichment"
)
go_dotplot
#save
pdf(
  here(
    "results",
    "publication_figures",
    "Figure3_GO_Dotplot.pdf"
  ),
  width = 10,
  height = 8
)

print(go_dotplot)

dev.off()

class(ego_bp)


#4
library(enrichplot)

kegg_dotplot <- dotplot(
  ekegg,
  showCategory = 20,
  font.size = 11,
  title = "KEGG Pathway Enrichment"
)

kegg_dotplot

pdf(
  here(
    "results",
    "publication_figures",
    "Figure4_KEGG_Dotplot.pdf"
  ),
  width = 10,
  height = 8
)

print(kegg_dotplot)

dev.off()

#5
head(
  as.data.frame(gsea_go)[, c(
    "ID",
    "Description",
    "NES",
    "p.adjust"
  )],
  10
)

head(
  as.data.frame(gsea_kegg)[, c(
    "ID",
    "Description",
    "NES",
    "p.adjust"
  )],
  10
)

library(enrichplot)

go_gsea_plot <- gseaplot2(
  gsea_go,
  geneSetID = "GO:0030198",
  title = "Extracellular matrix organization"
)

go_gsea_plot

pdf(
  here(
    "results",
    "publication_figures",
    "Figure5A_GSEA_GO.pdf"
  ),
  width = 9,
  height = 7
)

print(go_gsea_plot)

dev.off()

kegg_gsea_plot <- gseaplot2(
  gsea_kegg,
  geneSetID = "hsa00190",
  title = "Oxidative phosphorylation"
)

kegg_gsea_plot

pdf(
  here(
    "results",
    "publication_figures",
    "Figure5B_GSEA_KEGG.pdf"
  ),
  width = 9,
  height = 7
)

print(kegg_gsea_plot)

dev.off()

#6
string_db$plot_network(
  mapped_symbol$STRING_id
)
network_genes <- mapped_symbol %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::slice(1:300)

string_db$plot_network(network_genes$STRING_id)