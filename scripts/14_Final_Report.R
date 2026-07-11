############################################################
## 14_Final_Report.R
## Final project summary and reproducibility report
############################################################

library(here)
library(readr)
library(dplyr)

#-----------------------------------------------------------
# Resolve Bioconductor namespace conflicts
#-----------------------------------------------------------

select   <- dplyr::select
filter   <- dplyr::filter
arrange  <- dplyr::arrange
mutate   <- dplyr::mutate
distinct <- dplyr::distinct
slice    <- dplyr::slice

#-----------------------------------------------------------
# Create report directory
#-----------------------------------------------------------

dir.create(
  here("results", "reports"),
  recursive = TRUE,
  showWarnings = FALSE
)

#-----------------------------------------------------------
# Load summary tables
#-----------------------------------------------------------

deg_summary <- read_csv(
  here(
    "results",
    "tables",
    "DEG_summary.csv"
  ),
  show_col_types = FALSE
)

go_results <- read_csv(
  here(
    "results",
    "tables",
    "GO_BP_results.csv"
  ),
  show_col_types = FALSE
)

kegg_results <- read_csv(
  here(
    "results",
    "tables",
    "KEGG_results.csv"
  ),
  show_col_types = FALSE
)

reactome_results <- read_csv(
  here(
    "results",
    "tables",
    "Reactome_results.csv"
  ),
  show_col_types = FALSE
)

#-----------------------------------------------------------
# Generate analysis report
#-----------------------------------------------------------

sink(
  here(
    "results",
    "reports",
    "Analysis_Report.txt"
  )
)

cat("====================================================\n")
cat("CDG Multi-Omics Transcriptomic Analysis Report\n")
cat("====================================================\n\n")

cat("Analysis date:\n")
print(Sys.time())

cat("\n====================================================\n")
cat("Differential Expression Summary\n")
cat("====================================================\n\n")

print(deg_summary)

cat("\n====================================================\n")
cat("Top 10 GO Biological Processes\n")
cat("====================================================\n\n")

print(
  go_results %>%
    dplyr::select(
      Description,
      p.adjust,
      Count
    ) %>%
    head(10)
)

cat("\n====================================================\n")
cat("Top 10 KEGG Pathways\n")
cat("====================================================\n\n")

print(
  kegg_results %>%
    dplyr::select(
      Description,
      p.adjust,
      Count
    ) %>%
    head(10)
)

cat("\n====================================================\n")
cat("Top 10 Reactome Pathways\n")
cat("====================================================\n\n")

print(
  reactome_results %>%
    dplyr::select(
      Description,
      p.adjust,
      Count
    ) %>%
    head(10)
)

cat("\n====================================================\n")
cat("Generated Figures\n")
cat("====================================================\n\n")

print(
  list.files(
    here(
      "results",
      "figures"
    )
  )
)

cat("\n====================================================\n")
cat("Generated Tables\n")
cat("====================================================\n\n")

print(
  list.files(
    here(
      "results",
      "tables"
    )
  )
)

cat("\n====================================================\n")
cat("Saved R Objects\n")
cat("====================================================\n\n")

print(
  list.files(
    here(
      "results",
      "R_objects"
    )
  )
)

cat("\n====================================================\n")
cat("Session Information\n")
cat("====================================================\n\n")

sessionInfo()

sink()

#-----------------------------------------------------------
# Save workspace
#-----------------------------------------------------------

saveRDS(
  list(
    deg_summary = deg_summary,
    session = sessionInfo()
  ),
  here("results", "reports", "Project_Summary.rds")
)

writeLines(
  capture.output(sessionInfo()),
  here(
    "results",
    "reports",
    "sessionInfo.txt"
  )
)

message("----------------------------------------")
message("Pipeline completed successfully.")
message("----------------------------------------")
message("Report saved to:")
message(here("results", "reports", "Analysis_Report.txt"))
message("----------------------------------------")