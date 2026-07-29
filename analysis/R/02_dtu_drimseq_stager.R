#!/usr/bin/env Rscript

# Differential transcript usage with DRIMSeq and stage-wise error control.
# The toy dataset is for workflow learning; use a biologically powered design
# and a justified statistical model before interpreting real candidates.

suppressPackageStartupMessages({
  library(DRIMSeq)
  library(stageR)
})

input_rds <- "results/matrices/tximport_transcript_level.rds"
tx2gene_path <- "data/reference/tx2gene.tsv"
output_dir <- "results/dtu"
alpha <- 0.05

if (!file.exists(input_rds)) {
  stop("Missing ", input_rds, ". Run analysis/R/01_import_salmon.R first.")
}

imported <- readRDS(input_rds)
txi <- imported$txi
metadata <- imported$samples
tx2gene <- read.delim(tx2gene_path, stringsAsFactors = FALSE)

required_mapping <- c("transcript_id", "gene_id")
if (!all(required_mapping %in% colnames(tx2gene))) {
  stop("tx2gene table must contain transcript_id and gene_id.")
}

common_transcripts <- intersect(tx2gene$transcript_id, rownames(txi$counts))
if (length(common_transcripts) == 0) {
  stop("No transcript identifiers overlap between tximport and tx2gene.")
}
tx2gene <- tx2gene[match(common_transcripts, tx2gene$transcript_id), ]
counts_matrix <- round(txi$counts[common_transcripts, metadata$sample_id, drop = FALSE])

count_data <- data.frame(
  gene_id = tx2gene$gene_id,
  feature_id = tx2gene$transcript_id,
  counts_matrix,
  check.names = FALSE
)
sample_data <- data.frame(
  sample_id = metadata$sample_id,
  group = factor(metadata$condition, levels = c("control", "treated")),
  row.names = metadata$sample_id,
  check.names = FALSE
)

d <- dmDSdata(counts = count_data, samples = sample_data)
d <- dmFilter(
  d,
  min_samps_feature_expr = 3,
  min_feature_expr = 5,
  min_samps_feature_prop = 3,
  min_feature_prop = 0.05,
  min_samps_gene_expr = 3,
  min_gene_expr = 10
)

design <- model.matrix(~ group, data = samples(d))
if (!"grouptreated" %in% colnames(design)) {
  stop("The expected grouptreated model coefficient is absent.")
}

d <- dmPrecision(d, design = design)
d <- dmFit(d, design = design)
d <- dmTest(d, coef = "grouptreated")

gene_results <- DRIMSeq::results(d, level = "gene")
transcript_results <- DRIMSeq::results(d, level = "feature")

# Add a directly interpretable mean change in transcript proportion.
proportion_delta <- vapply(
  transcript_results$feature_id,
  FUN.VALUE = numeric(1),
  FUN = function(transcript_id) {
    gene_id <- transcript_results$gene_id[
      match(transcript_id, transcript_results$feature_id)
    ]
    gene_transcripts <- tx2gene$transcript_id[tx2gene$gene_id == gene_id]
    gene_counts <- colSums(counts_matrix[gene_transcripts, , drop = FALSE])
    transcript_proportions <- counts_matrix[transcript_id, ] / gene_counts
    mean(transcript_proportions[metadata$condition == "treated"]) -
      mean(transcript_proportions[metadata$condition == "control"])
  }
)
transcript_results$delta_transcript_proportion <- proportion_delta

# Stage 1 screens genes; stage 2 confirms transcripts within screened genes.
p_screen <- gene_results$pvalue
names(p_screen) <- gene_results$gene_id
p_confirmation <- matrix(
  transcript_results$pvalue,
  ncol = 1,
  dimnames = list(transcript_results$feature_id, "transcript")
)
stage_mapping <- data.frame(
  txID = transcript_results$feature_id,
  geneID = transcript_results$gene_id,
  stringsAsFactors = FALSE
)

stage_object <- stageRTx(
  pScreen = p_screen,
  pConfirmation = p_confirmation,
  pScreenAdjusted = FALSE
)
stage_object <- stageWiseAdjustment(
  stage_object,
  method = "dtu",
  alpha = alpha,
  tx2gene = stage_mapping
)
stage_adjusted <- as.data.frame(
  getAdjustedPValues(
    stage_object,
    order = FALSE,
    onlySignificantGenes = FALSE
  )
)
stage_adjusted$feature_id <- rownames(stage_adjusted)

if ("transcript" %in% colnames(stage_adjusted)) {
  transcript_results$stageR_transcript_padj <- stage_adjusted$transcript[
    match(transcript_results$feature_id, stage_adjusted$feature_id)
  ]
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.table(
  gene_results,
  file.path(output_dir, "drimseq_gene_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  transcript_results[
    order(abs(transcript_results$delta_transcript_proportion), decreasing = TRUE),
  ],
  file.path(output_dir, "drimseq_transcript_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  stage_adjusted,
  file.path(output_dir, "stager_adjusted_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
saveRDS(d, file.path(output_dir, "drimseq_model.rds"))

message(
  "DTU analysis completed for ",
  nrow(gene_results),
  " genes and ",
  nrow(transcript_results),
  " transcripts after filtering."
)
