#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

option_list <- list(
  make_option("--counts", type = "character", help = "featureCounts output (counts.txt)"),
  make_option("--samplesheet", type = "character", help = "CSV with sample,condition columns"),
  make_option("--condition_col", type = "character", default = "condition"),
  make_option("--reference_level", type = "character", default = "control"),
  make_option("--treatment_level", type = "character", default = "salt_stress"),
  make_option("--outdir", type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = option_list))

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# --- Load featureCounts matrix -----------------------------------------
# featureCounts output has a comment line (#Program...) then a header row
# with columns: Geneid, Chr, Start, End, Strand, Length, <bam1>, <bam2>, ...
fc <- read.delim(opt$counts, comment.char = "#", check.names = FALSE)
count_cols <- setdiff(colnames(fc), c("Geneid", "Chr", "Start", "End", "Strand", "Length"))

count_matrix <- as.matrix(fc[, count_cols, drop = FALSE])
rownames(count_matrix) <- fc$Geneid

# featureCounts labels sample columns with the full BAM path/filename, e.g.
# "star_align/control_rep1.sorted.bam" -> normalize back to sample IDs
clean_sample_name <- function(x) {
  x <- basename(x)
  sub("\\.sorted\\.bam$", "", x)
}
colnames(count_matrix) <- clean_sample_name(colnames(count_matrix))

# --- Load sample metadata ------------------------------------------------
samplesheet <- read.csv(opt$samplesheet, stringsAsFactors = FALSE)
rownames(samplesheet) <- samplesheet$sample

# Order metadata to match count matrix column order exactly
samplesheet <- samplesheet[colnames(count_matrix), , drop = FALSE]
stopifnot(all(rownames(samplesheet) == colnames(count_matrix)))

col_data <- data.frame(
  condition = factor(
    samplesheet[[opt$condition_col]],
    levels = c(opt$reference_level, opt$treatment_level)
  ),
  row.names = rownames(samplesheet)
)

# --- Run DESeq2 -----------------------------------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = col_data,
  design    = ~condition
)
dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", opt$treatment_level, opt$reference_level),
  alpha    = 0.05
)
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
res_df <- res_df[order(res_df$padj), ]

write.csv(res_df, file.path(opt$outdir, "DE_results.csv"), row.names = FALSE)

# --- Normalized counts -----------------------------------------------------
norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$gene <- rownames(norm_counts)
norm_counts <- norm_counts[, c("gene", setdiff(colnames(norm_counts), "gene"))]
write.csv(norm_counts, file.path(opt$outdir, "normalized_counts.csv"), row.names = FALSE)

# --- Diagnostic plots -------------------------------------------------------
pdf(file.path(opt$outdir, "MA_plot.pdf"))
plotMA(res, main = paste(opt$treatment_level, "vs", opt$reference_level))
dev.off()

vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pdf(file.path(opt$outdir, "PCA_plot.pdf"))
print(
  ggplot(pca_data, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3) +
    xlab(paste0("PC1: ", percent_var[1], "% variance")) +
    ylab(paste0("PC2: ", percent_var[2], "% variance")) +
    theme_bw()
)
dev.off()

sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)
pdf(file.path(opt$outdir, "sample_distance_heatmap.pdf"))
pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
)
dev.off()

cat("DESeq2 analysis complete.\n")
cat("Significant genes (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
