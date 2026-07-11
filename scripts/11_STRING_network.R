#load packages
library(STRINGdb)
library(tidyverse)
library(here)
#load annotated DEG tables 
deg <- read.csv(
  here(
    "results",
    "tables",
    "DEG_annotated.csv"
  )
)
#Keep genes with Entrez IDs 
deg_network <- deg %>%
  dplyr::filter(
    !is.na(ENTREZID)
  ) %>%
  dplyr::distinct(
    ENTREZID,
    .keep_all = TRUE
  )
#check
dim(deg_network)

head(deg_network)
#Initialise STRING database
string_db <- STRINGdb(
  version = "12",
  species = 9606,
  score_threshold = 400,
  input_directory = ""
)
#verify
string_db
#Map genes to STRING IDs 
mapped_genes <- string_db$map(
  deg_network,
  "ENTREZID",
  removeUnmappedRows = TRUE
)

#
options(timeout = 1200)
library(STRINGdb)

string_db <- STRINGdb$new(
  version = "12.0",
  species = 9606,
  score_threshold = 700,
  input_directory = ""
)
mapped_genes <- string_db$map(
  deg_network,
  "ENTREZID",
  removeUnmappedRows = TRUE
)



nrow(deg_network)

sum(is.na(deg_network$ENTREZID))

length(unique(deg_network$ENTREZID))

head(deg_network$ENTREZID)

class(deg_network$ENTREZID)
str(deg_network$ENTREZID)

deg_network <- deg_network |>
  dplyr::filter(!is.na(ENTREZID)) |>
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

deg_network$ENTREZID <- as.character(deg_network$ENTREZID)

mapped_genes <- string_db$map(
  deg_network,
  "ENTREZID",
  removeUnmappedRows = TRUE
)
nrow(mapped_genes)

nrow(mapped_genes) / nrow(deg_network)

#verify
dim(deg_network)

head(deg_network)

summary(deg_network$adj.P.Val)
#check
nrow(deg)
nrow(deg_gene)
nrow(deg_network)

#rebuild deg network
deg_network <- deg_gene %>%
  dplyr::filter(
    !is.na(ENTREZID)
  )

deg_network$ENTREZID <- as.character(
  deg_network$ENTREZID
)
nrow(deg_network)
#map
mapped_genes <- string_db$map(
  deg_network,
  "ENTREZID",
  removeUnmappedRows = TRUE
)
head(string_db$get_aliases())
colnames(string_db$get_aliases())
aliases <- string_db$get_aliases()

aliases[aliases$alias == "8549", ]
aliases[aliases$alias == "LGR5", ]
head(mapped_genes)
colnames(mapped_genes)
sum(!is.na(deg_network$STRING_id))
colnames(deg_network)
colnames(mapped_genes)

mapped_ids <- unique(mapped_genes$ENTREZID)

unmapped <- deg_network[
  !(deg_network$ENTREZID %in% mapped_ids),
]

nrow(unmapped)

head(unmapped[, c("SYMBOL", "ENTREZID")], 20)






deg_network_symbol <- deg_gene %>%
  dplyr::select(
    SYMBOL,
    logFC,
    adj.P.Val
  ) %>%
  dplyr::filter(
    !is.na(SYMBOL),
    SYMBOL != ""
  )
mapped_symbol <- string_db$map(
  deg_network_symbol,
  "SYMBOL",
  removeUnmappedRows = TRUE
)

nrow(mapped_symbol)

nrow(mapped_symbol) / nrow(deg_network_symbol)

#remove duplicate STRING Proteins
mapped_genes <- mapped_symbol %>%
  dplyr::distinct(
    STRING_id,
    .keep_all = TRUE
  )

nrow(mapped_genes)
#retrieve the interaction network
string_network <- string_db$get_interactions(
  mapped_genes$STRING_id
)

dim(string_network)
head(string_network)

#save the network
dir.create(
  here("results", "STRING"),
  recursive = TRUE,
  showWarnings = FALSE
)
#save the edge list
write.csv(
  string_network,
  here(
    "results",
    "STRING",
    "STRING_network_edges.csv"
  ),
  row.names = FALSE
)
#save the mapped nodes
write.csv(
  mapped_genes,
  here(
    "results",
    "STRING",
    "STRING_network_nodes.csv"
  ),
  row.names = FALSE
)
#basic network summary
cat("Nodes:", length(unique(c(
  string_network$from,
  string_network$to
))), "\n")

cat("Edges:", nrow(string_network), "\n")
#build an igraph object
library(igraph)

g <- graph_from_data_frame(
  string_network,
  directed = FALSE
)

g
#calculate node degree
degree_df <- data.frame(
  STRING_id = names(degree(g)),
  Degree = degree(g)
)

degree_df <- degree_df %>%
  dplyr::arrange(
    dplyr::desc(Degree)
  )

head(degree_df, 20)
#Save
write.csv(
  degree_df,
  here(
    "results",
    "STRING",
    "STRING_degree.csv"
  ),
  row.names = FALSE
)
#save graph objects
saveRDS(
  g,
  here(
    "results",
    "STRING",
    "STRING_graph.rds"
  )
)