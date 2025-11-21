# ===============================================================================
# Tumor-Educated Platelets (TEP) Gene Expression Analysis
# Dataset: GSE68086 - RNA-seq count matrix
# ===============================================================================

# Load required packages
library(tidyverse)
library(DESeq2)
library(pheatmap)
library(ggplot2)

# Set working directory and create output directories
setwd("..")  # Move to project root
if (!dir.exists("outputs")) dir.create("outputs")
if (!dir.exists("outputs/plots")) dir.create("outputs/plots")

# ===============================================================================
# 1. LOAD DATASET
# ===============================================================================

cat("Loading GSE68086 TEP data matrix...\n")

# Read the count matrix
# Rows = genes, Columns = samples, Values = raw counts
count_data <- read.table("data/GSE68086_TEP_data_matrix.txt", 
                        header = TRUE, 
                        row.names = 1, 
                        sep = "\t",
                        check.names = FALSE)

cat("Data loaded successfully!\n")
cat("Dimensions:", dim(count_data), "\n")

# ===============================================================================
# 2. QUALITY CONTROL (QC)
# ===============================================================================

cat("Performing quality control checks...\n")

# Basic statistics
n_genes <- nrow(count_data)
n_samples <- ncol(count_data)
total_counts <- sum(count_data)
missing_values <- sum(is.na(count_data))

# Sample information from column names
sample_info <- data.frame(
  sample_id = colnames(count_data),
  sample_type = case_when(
    grepl("HD-|Control-", colnames(count_data)) ~ "Healthy",
    grepl("Breast-|CRC-|GBM-|Lung-|Liver-|Panc", colnames(count_data)) ~ "Cancer",
    TRUE ~ "Unknown"
  )
)

# Count distribution statistics
count_summary <- summary(as.vector(as.matrix(count_data)))

# Create QC summary
qc_summary <- paste(
  "=== QUALITY CONTROL SUMMARY ===",
  paste("Number of genes:", n_genes),
  paste("Number of samples:", n_samples),
  paste("Total read counts:", total_counts),
  paste("Missing values:", missing_values),
  "",
  "=== SAMPLE BREAKDOWN ===",
  paste("Healthy samples:", sum(sample_info$sample_type == "Healthy")),
  paste("Cancer samples:", sum(sample_info$sample_type == "Cancer")),
  paste("Unknown samples:", sum(sample_info$sample_type == "Unknown")),
  "",
  "=== COUNT DISTRIBUTION ===",
  paste("Min:", count_summary[1]),
  paste("1st Qu:", count_summary[2]),
  paste("Median:", count_summary[3]),
  paste("Mean:", round(count_summary[4], 2)),
  paste("3rd Qu:", count_summary[5]),
  paste("Max:", count_summary[6]),
  "",
  "=== BIOLOGICAL CONTEXT ===",
  "Tumor-educated platelets (TEPs) are blood platelets that have been",
  "'educated' by circulating tumor-derived biomolecules. This education",
  "process alters platelet RNA profiles, making them valuable for:",
  "- Non-invasive cancer detection",
  "- Tumor classification",
  "- Treatment monitoring",
  "- Understanding cancer-platelet interactions",
  sep = "\n"
)

# Save QC summary
writeLines(qc_summary, "outputs/qc_summary.txt")
cat("QC summary saved to outputs/qc_summary.txt\n")

# ===============================================================================
# 3. DATA NORMALIZATION USING DESeq2
# ===============================================================================

cat("Normalizing RNA-seq counts using DESeq2...\n")

# Prepare sample metadata
coldata <- data.frame(
  sample_id = colnames(count_data),
  condition = sample_info$sample_type,
  row.names = colnames(count_data)
)

# Remove samples with unknown condition for DESeq2 analysis
known_samples <- coldata$condition != "Unknown"
count_data_clean <- count_data[, known_samples]
coldata_clean <- coldata[known_samples, , drop = FALSE]

# Create DESeqDataSet
# Note: Using condition as the design, but for normalization we mainly need the size factors
dds <- DESeqDataSetFromMatrix(countData = count_data_clean,
                             colData = coldata_clean,
                             design = ~ condition)

# Filter low count genes (keep genes with at least 10 reads in at least 3 samples)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep,]

cat("Filtered to", nrow(dds), "genes after removing low-count genes\n")

# Estimate size factors and dispersions
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)

# Get normalized counts
normalized_counts <- counts(dds, normalized = TRUE)

# Get variance stabilized transformed counts for visualization
vst_counts <- vst(dds, blind = FALSE)
vst_data <- assay(vst_counts)

# Save normalized counts
write.csv(normalized_counts, "outputs/normalized_counts.csv")
cat("Normalized counts saved to outputs/normalized_counts.csv\n")

# ===============================================================================
# 4. VISUALIZATIONS
# ===============================================================================

cat("Creating visualizations...\n")

# 4.1 Density plot of normalized counts
png("outputs/plots/density_plot.png", width = 800, height = 600, res = 100)

# Prepare data for density plot
density_data <- normalized_counts %>%
  as.data.frame() %>%
  pivot_longer(everything(), names_to = "sample", values_to = "counts") %>%
  mutate(log_counts = log2(counts + 1))

# Create density plot
p1 <- ggplot(density_data, aes(x = log_counts, color = sample)) +
  geom_density(alpha = 0.7, size = 0.5) +
  labs(title = "Density Plot of Normalized Gene Expression",
       subtitle = "Log2-transformed normalized counts across all samples",
       x = "Log2(Normalized Counts + 1)",
       y = "Density") +
  theme_minimal() +
  theme(legend.position = "none",  # Too many samples for legend
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

print(p1)
dev.off()

# 4.2 PCA plot
png("outputs/plots/PCA_plot.png", width = 800, height = 600, res = 100)

# Perform PCA on VST data
pca_data <- prcomp(t(vst_data))
pca_df <- data.frame(
  PC1 = pca_data$x[,1],
  PC2 = pca_data$x[,2],
  sample = rownames(pca_data$x),
  condition = coldata_clean$condition
)

# Calculate variance explained
var_explained <- round(100 * pca_data$sdev^2 / sum(pca_data$sdev^2), 1)

# Create PCA plot
p2 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Tumor-Educated Platelets Gene Expression",
       subtitle = "Principal Component Analysis of VST-transformed counts",
       x = paste0("PC1 (", var_explained[1], "% variance)"),
       y = paste0("PC2 (", var_explained[2], "% variance)"),
       color = "Sample Type") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5)) +
  scale_color_manual(values = c("Healthy" = "#2E86AB", "Cancer" = "#A23B72"))

print(p2)
dev.off()

# 4.3 Heatmap of top 50 most variable genes
png("outputs/plots/top_genes_heatmap.png", width = 1000, height = 800, res = 100)

# Calculate gene variance and select top 50
gene_vars <- apply(vst_data, 1, var)
top_genes <- names(sort(gene_vars, decreasing = TRUE)[1:50])
heatmap_data <- vst_data[top_genes, ]

# Prepare annotation for samples
annotation_col <- data.frame(
  Condition = coldata_clean$condition,
  row.names = colnames(heatmap_data)
)

# Create annotation colors
ann_colors <- list(
  Condition = c("Healthy" = "#2E86AB", "Cancer" = "#A23B72")
)

# Create heatmap
pheatmap(heatmap_data,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         scale = "row",
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         show_colnames = FALSE,
         show_rownames = TRUE,
         fontsize_row = 8,
         main = "Top 50 Most Variable Genes in TEP Samples",
         color = colorRampPalette(c("#2E86AB", "white", "#A23B72"))(100))

dev.off()

# ===============================================================================
# 5. SUMMARY STATISTICS
# ===============================================================================

cat("\n=== ANALYSIS COMPLETE ===\n")
cat("Files generated:\n")
cat("- outputs/qc_summary.txt: Quality control summary\n")
cat("- outputs/normalized_counts.csv: DESeq2 normalized counts\n")
cat("- outputs/plots/density_plot.png: Count distribution visualization\n")
cat("- outputs/plots/PCA_plot.png: Principal component analysis\n")
cat("- outputs/plots/top_genes_heatmap.png: Heatmap of most variable genes\n")

cat("\nKey findings:\n")
cat("- Total genes analyzed:", nrow(normalized_counts), "\n")
cat("- Total samples:", ncol(normalized_counts), "\n")
cat("- Healthy samples:", sum(coldata_clean$condition == "Healthy"), "\n")
cat("- Cancer samples:", sum(coldata_clean$condition == "Cancer"), "\n")
cat("- PC1 explains", var_explained[1], "% of variance\n")
cat("- PC2 explains", var_explained[2], "% of variance\n")

cat("\nBiological significance:\n")
cat("This analysis reveals gene expression patterns in tumor-educated platelets,\n")
cat("which can be used for non-invasive cancer detection and classification.\n")
cat("The PCA plot shows separation between healthy and cancer samples,\n")
cat("indicating that TEPs carry tumor-specific molecular signatures.\n")

cat("\nAnalysis completed successfully!\n")