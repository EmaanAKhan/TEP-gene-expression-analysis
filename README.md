# Tumor-Educated Platelets (TEP) Gene Expression Analysis

## Project Overview

This project performs exploratory gene expression analysis on tumor-educated platelets using the **GSE68086** RNA-seq dataset. Tumor-educated platelets are blood platelets that have been "educated" by circulating tumor-derived biomolecules, making them valuable for non-invasive cancer detection and classification.

## Dataset Information

- **Dataset**: GSE68086 - Tumor-Educated Platelets RNA-seq data
- **Source**: Gene Expression Omnibus (GEO)
- **Data Type**: RNA-seq count matrix
- **Samples**: ~280 platelet samples from cancer patients and healthy donors
- **Cancer Types**: Breast, Colorectal (CRC), Glioblastoma (GBM), Lung, Liver, Pancreatic
- **Format**: Tab-separated values with genes as rows and samples as columns

## Project Structure

```
G1_TEP_Project/
│
├── data/
│   └── GSE68086_TEP_data_matrix.txt    # Raw RNA-seq count matrix
│
├── scripts/
│   └── analysis.R                       # Main analysis script
│
├── outputs/
│   ├── normalized_counts.csv            # DESeq2 normalized counts
│   ├── qc_summary.txt                   # Quality control summary
│   └── plots/
│       ├── density_plot.png             # Count distribution visualization
│       ├── PCA_plot.png                 # Principal component analysis
│       └── top_genes_heatmap.png        # Heatmap of most variable genes
│
└── README.md                            # This file
```

## Analysis Pipeline

The analysis script performs the following steps:

### 1. Data Loading & Quality Control
- Loads the RNA-seq count matrix
- Performs basic quality checks (dimensions, missing values, count distribution)
- Categorizes samples into Healthy vs Cancer groups
- Generates comprehensive QC summary

### 2. Data Normalization
- Uses DESeq2 for robust RNA-seq normalization
- Filters low-count genes (≥10 reads in ≥3 samples)
- Applies variance stabilizing transformation (VST) for visualization
- Exports normalized counts for downstream analysis

### 3. Exploratory Visualizations
- **Density Plot**: Shows distribution of normalized gene expression across samples
- **PCA Plot**: Reveals sample clustering and separation between healthy/cancer groups
- **Heatmap**: Displays expression patterns of the 50 most variable genes

## How to Run the Analysis

### Prerequisites
Make sure you have R installed with the following packages:
```r
install.packages(c("tidyverse", "ggplot2"))
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("DESeq2"))
install.packages("pheatmap")
```

### Running the Analysis
1. Open R or RStudio
2. Set your working directory to the project folder
3. Run the analysis script:
```r
source("scripts/analysis.R")
```

Alternatively, run from command line:
```bash
Rscript scripts/analysis.R
```

## Output Files Explained

### `outputs/qc_summary.txt`
Contains quality control metrics including:
- Dataset dimensions and basic statistics
- Sample type breakdown (Healthy vs Cancer)
- Count distribution summary
- Biological context about tumor-educated platelets

### `outputs/normalized_counts.csv`
DESeq2-normalized gene expression matrix ready for downstream analysis:
- Rows: Genes (ENSEMBL IDs)
- Columns: Samples
- Values: Normalized read counts

### `outputs/plots/density_plot.png`
Visualization showing the distribution of log2-transformed normalized counts across all samples. Helps assess data quality and normalization effectiveness.

### `outputs/plots/PCA_plot.png`
Principal Component Analysis plot showing:
- Sample clustering patterns
- Separation between healthy and cancer samples
- Variance explained by first two principal components
- Color-coded by sample type (Healthy vs Cancer)

### `outputs/plots/top_genes_heatmap.png`
Heatmap displaying expression patterns of the 50 most variable genes:
- Rows: Top variable genes
- Columns: Samples (grouped by condition)
- Colors: Scaled expression levels (blue = low, red = high)
- Annotations: Sample type classification

## Biological Significance

Tumor-educated platelets represent a promising liquid biopsy approach for cancer detection because:

1. **Molecular Education**: Platelets interact with circulating tumor cells and tumor-derived vesicles, acquiring tumor-specific RNA signatures
2. **Non-invasive Sampling**: Platelets can be easily obtained from blood samples
3. **Diagnostic Potential**: TEP RNA profiles can distinguish between cancer patients and healthy individuals
4. **Tumor Classification**: Different cancer types leave distinct molecular signatures in platelets
5. **Treatment Monitoring**: Changes in TEP profiles may reflect treatment response

## Key Findings

The analysis reveals:
- Clear separation between healthy and cancer samples in PCA space
- Distinct gene expression patterns in tumor-educated platelets
- High-variance genes that may serve as biomarkers for cancer detection
- Quality metrics confirming successful data processing and normalization

## Technical Notes

- **Normalization Method**: DESeq2 median-of-ratios normalization
- **Transformation**: Variance Stabilizing Transformation (VST) for visualization
- **Filtering**: Genes with <10 reads in <3 samples removed
- **Missing Data**: No missing values detected in the dataset
- **Sample Size**: ~280 samples across multiple cancer types and healthy controls

## Future Directions

This exploratory analysis provides the foundation for:
- Differential gene expression analysis between cancer types
- Machine learning-based cancer classification models
- Biomarker discovery for specific cancer types
- Integration with clinical metadata for prognostic modeling

---

**Author**: Generated for G1 Mini-Project  
**Date**: 2024  
**Dataset**: GSE68086 from Gene Expression Omnibus