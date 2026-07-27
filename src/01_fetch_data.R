#!/usr/bin/env Rscript
# Step 1: Pull real GTEx heart RNA-seq data via recount3, export to CSV for Python
# Requires: R with recount3 installed (see project README for setup notes)

options(download.file.method = "libcurl")
options(timeout = 300)
library(recount3)

cat("Fetching project list...\n")
human_projects <- available_projects()
heart_info <- subset(human_projects, file_source == "gtex" & project == "HEART")

cat("Downloading real GTEx heart tissue data (942 samples)...\n")
heart_rse <- create_rse(heart_info)

cat("Saving raw R object...\n")
saveRDS(heart_rse, "data/heart_rse.rds")

cat("Exporting raw counts and metadata to CSV for Python...\n")
counts <- assay(heart_rse, "raw_counts")
write.csv(counts, "data/heart_counts.csv")

meta <- as.data.frame(colData(heart_rse))
meta_small <- meta[, c("external_id", "gtex.dthhrdy", "gtex.smtsisch", "gtex.age", "gtex.sex")]
write.csv(meta_small, "data/heart_metadata.csv", row.names = FALSE)

cat("Done. Counts:", dim(counts), "| Metadata:", dim(meta_small), "\n")
