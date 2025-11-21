install.packages(c("tidyverse", "ggplot2", "pheatmap"), repos="https://cran.rstudio.com/")
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos="https://cran.rstudio.com/")
BiocManager::install("DESeq2")