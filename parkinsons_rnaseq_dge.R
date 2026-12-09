suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(pheatmap)
})

set.seed(42)

# Define genes & samples
genes <- c("SNCA", "LRRK2", "PRKN", "PINK1", "GBA", "DJ1", 
           paste0("GENE_", sprintf("%04d", 7:1500)))
samples <- c("Control_1", "Control_2", "Control_3", "Control_4",
             "PD_1", "PD_2", "PD_3", "PD_4")

counts_matrix <- matrix(rnbinom(1500 * 8, mu = 120, size = 2), nrow = 1500, ncol = 8)
rownames(counts_matrix) <- genes
colnames(counts_matrix) <- samples

# Inject fold changes for Parkinson's biomarkers (round to whole integers)
counts_matrix[c("SNCA", "LRRK2", "GBA"), 5:8] <- round(counts_matrix[c("SNCA", "LRRK2", "GBA"), 5:8] * 3.5)
counts_matrix[c("PRKN", "PINK1", "DJ1"), 5:8] <- floor(counts_matrix[c("PRKN", "PINK1", "DJ1"), 5:8] / 3)

df_raw <- as.data.frame(counts_matrix)

sample_info <- data.frame(
  row.names = colnames(df_raw),
  condition = factor(c(rep("Control", 4), rep("Parkinsons", 4)), levels = c("Control", "Parkinsons"))
)

# Run DESeq2 Workflow
dds <- DESeqDataSetFromMatrix(countData = df_raw, colData = sample_info, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Parkinsons", "Control"))
res_df <- as.data.frame(res) %>% 
  rownames_to_column(var = "Gene") %>% 
  as_tibble()

res_df <- res_df %>%
  mutate(Status = case_when(
    padj < 0.05 & log2FoldChange > 0.8 ~ "Upregulated in PD",
    padj < 0.05 & log2FoldChange < -0.8 ~ "Downregulated in PD",
    TRUE ~ "Not Significant"
  ))

# VST & PCA
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

# Generate Plots (using valid standard color name "firebrick")
p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue), color = Status)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("Not Significant" = "grey", 
                                "Upregulated in PD" = "firebrick", 
                                "Downregulated in PD" = "dodgerblue")) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.5) +
  labs(title = "Volcano Plot: Parkinson's Disease vs Control Brain Transcriptome",
       x = "Log2 Fold Change (Parkinson's / Control)", y = "-Log10 (p-value)") +
  theme_bw()

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, shape = condition)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Control" = "navy", "Parkinsons" = "firebrick")) +
  labs(title = "PCA Substantia Nigra Sample Clustering",
       x = paste0("PC1: ", percentVar, "% variance"), y = paste0("PC2: ", percentVar, "% variance")) +
  theme_bw()

dir.create("results", showWarnings = FALSE)
ggsave("results/parkinsons_volcano_plot.png", p_volcano, width = 7, height = 5, dpi = 300)
ggsave("results/parkinsons_pca_plot.png", p_pca, width = 6, height = 4.5, dpi = 300)
write_csv(res_df, "results/parkinsons_dge_summary.csv")

cat("\n✔ Pipeline finished successfully! Files saved to results/\n")
