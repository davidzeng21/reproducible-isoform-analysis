#!/usr/bin/env Rscript

# Import Salmon transcript estimates and write transcript-by-sample matrices.
# Run from the repository root after the Snakemake workflow completes.

suppressPackageStartupMessages({
  library(tximport)
})

sample_path <- "config/samples.tsv"
salmon_root <- "results/salmon"
output_dir <- "results/matrices"

samples <- read.delim(
  sample_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c("sample_id", "condition", "cohort", "replicate")
if (!all(required_columns %in% colnames(samples))) {
  stop("Sample sheet must contain: ", paste(required_columns, collapse = ", "))
}
if (anyDuplicated(samples$sample_id)) {
  stop("Sample identifiers must be unique.")
}

files <- file.path(salmon_root, samples$sample_id, "quant.sf")
names(files) <- samples$sample_id
missing_files <- files[!file.exists(files)]
if (length(missing_files) > 0) {
  stop(
    "Missing Salmon files:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun the Snakemake workflow first."
  )
}

txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE,
  countsFromAbundance = "no"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.table(
  data.frame(transcript_id = rownames(txi$counts), txi$counts, check.names = FALSE),
  file.path(output_dir, "tximport_transcript_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  data.frame(transcript_id = rownames(txi$abundance), txi$abundance, check.names = FALSE),
  file.path(output_dir, "tximport_transcript_tpm.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
saveRDS(
  list(txi = txi, samples = samples),
  file.path(output_dir, "tximport_transcript_level.rds")
)

message(
  "Imported ",
  nrow(txi$counts),
  " transcripts across ",
  ncol(txi$counts),
  " samples."
)
