#!/bin/bash

# Update package lists and install rclone system-wide
sudo apt-get update && sudo apt-get install -y rclone

# Install R, core data science, and ML libraries via Conda
conda install -y -c conda-forge r-base r-essentials r-xgboost r-matrix r-ggplot2 r-tidyverse

# Install BiocManager for bioinformatics specific packages (DESeq2)
R -e "if (!requireNamespace('BiocManager', quietly = true)) install.packages('BiocManager', repos='http://cran.rstudio.com/')"
R -e "BiocManager::install(c('DESeq2', 'clusterProfiler'), update=FALSE, ask=FALSE)"
