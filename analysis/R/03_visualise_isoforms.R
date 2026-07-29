#!/usr/bin/env Rscript

# Produce transcript-abundance PCA and a GENE1 isoform-proportion figure.

suppressPackageStartupMessages({
  library(ggplot2)
})

input_rds <- "results/matrices/tximport_transcript_level.rds"
tx2gene_path <- "data/reference/tx2gene.tsv"
output_dir <- "results/figures"
target_gene <- "GENE1"

if (!file.exists(input_rds)) {
  stop("Missing ", input_rds, ". Run analysis/R/01_import_salmon.R first.")
}

imported <- readRDS(input_rds)
txi <- imported$txi
metadata <- imported$samples
tx2gene <- read.delim(tx2gene_path, stringsAsFactors = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# PCA uses log2(TPM + 1), not raw counts.
pca <- prcomp(t(log2(txi$abundance + 1)), center = TRUE, scale. = FALSE)
pca_data <- data.frame(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  stringsAsFactors = FALSE
)
pca_data <- merge(pca_data, metadata, by = "sample_id", sort = FALSE)
variance <- (pca$sdev ^ 2) / sum(pca$sdev ^ 2)

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, colour = condition, shape = cohort, label = sample_id)
) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.15, show.legend = FALSE, size = 3) +
  labs(
    title = "Transcript-abundance PCA",
    x = sprintf("PC1 (%.1f%%)", 100 * variance[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * variance[2])
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, "transcript_abundance_pca.svg"),
  pca_plot,
  width = 7.5,
  height = 5
)
write.table(
  pca_data,
  file.path(output_dir, "transcript_abundance_pca.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

target_transcripts <- tx2gene$transcript_id[tx2gene$gene_id == target_gene]
target_transcripts <- intersect(target_transcripts, rownames(txi$counts))
if (length(target_transcripts) < 2) {
  stop(target_gene, " must have at least two quantified transcripts.")
}

target_counts <- txi$counts[target_transcripts, metadata$sample_id, drop = FALSE]
target_proportions <- sweep(target_counts, 2, colSums(target_counts), "/")
long_proportions <- as.data.frame(as.table(target_proportions))
colnames(long_proportions) <- c("transcript_id", "sample_id", "proportion")
long_proportions <- merge(
  long_proportions,
  metadata,
  by = "sample_id",
  sort = FALSE
)
mean_proportions <- aggregate(
  proportion ~ condition + transcript_id,
  data = long_proportions,
  FUN = mean
)

isoform_plot <- ggplot(
  mean_proportions,
  aes(x = condition, y = proportion, fill = transcript_id)
) +
  geom_col(position = "dodge", width = 0.7) +
  geom_point(
    data = long_proportions,
    aes(x = condition, y = proportion, colour = transcript_id),
    position = position_jitterdodge(jitter.width = 0.05, dodge.width = 0.7),
    inherit.aes = FALSE,
    size = 2
  ) +
  labs(
    title = paste(target_gene, "transcript proportions"),
    x = NULL,
    y = "Transcript proportion",
    fill = "Transcript",
    colour = "Transcript"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, paste0(target_gene, "_isoform_proportions.svg")),
  isoform_plot,
  width = 7.5,
  height = 5
)
write.table(
  long_proportions,
  file.path(output_dir, paste0(target_gene, "_isoform_proportions.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote PCA and ", target_gene, " isoform-proportion outputs.")
