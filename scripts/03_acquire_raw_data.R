###############################################################
# Extract GEO supplementary archive
###############################################################

untar(
  tarfile = here(
    "data",
    "raw",
    "GSE8440",
    "GSE8440_RAW.tar"
  ),
  exdir = here(
    "data",
    "raw",
    "CEL"
  )
)
list.files(
  here("data", "raw", "CEL"),
  recursive = TRUE
)
length(
  list.files(
    here("data", "raw", "CEL"),
    pattern = "\\.CEL\\.gz$",
    full.names = TRUE
  )
)

if (!requireNamespace("affy", quietly = TRUE)) {
  BiocManager::install("affy")
}

library(affy)

packageVersion("affy")