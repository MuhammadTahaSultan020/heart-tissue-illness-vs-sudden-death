#!/usr/bin/env Rscript
# Step 1 (R route): pull GTEx heart RNA-seq data via recount3 and export
# READ-SCALE counts + metadata for Python.
#
# Important: recount3's `raw_counts` assay is base-pair coverage sums, not
# read counts. compute_read_counts() divides by each sample's average
# mapped read length. Feeding coverage sums straight into DESeq2 inflates
# library sizes ~150x in GTEx and overstates precision.
# The Python pipeline (src/02) downloads the same recount3 files directly,
# so this R step is optional; it is kept for users who prefer R.
options(timeout = 600)
library(recount3)

human_projects <- available_projects()
heart_info <- subset(human_projects, file_source == "gtex" & project == "HEART")
heart_rse <- create_rse(heart_info)

dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
saveRDS(heart_rse, "data/raw/heart_rse.rds")

read_counts <- compute_read_counts(heart_rse)
write.csv(round(read_counts), "data/raw/heart_read_counts.csv")

meta <- as.data.frame(colData(heart_rse))
keep <- intersect(c("external_id", "gtex.dthhrdy", "gtex.smtsisch",
                    "gtex.age", "gtex.sex", "gtex.smtsd", "gtex.smrin"), colnames(meta))
meta_small <- meta[, keep]
write.csv(meta_small, "data/heart_metadata_r.csv", row.names = FALSE)

cat("Read counts:", dim(read_counts), "| Metadata:", dim(meta_small), "\n")
writeLines(capture.output(sessionInfo()), "results/r_session_info.txt")
