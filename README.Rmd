# scproportion

<!-- badges: start -->
[![R-CMD-check](https://github.com/xiaoqqjun/scproportion/workflows/R-CMD-check/badge.svg)](https://github.com/yourusername/scproportion/actions)
<!-- badges: end -->

## Overview

`scproportion` provides tools to visualize and analyze cell type proportions in single-cell RNA-seq data. The package includes advanced outlier detection capabilities to identify samples with unusual cell type compositions.

## Features

- 📊 Visualize cell type proportions across experimental groups
- 🔍 Three outlier detection methods (IQR, Z-score, Error bar)
- 🎨 Automatic color generation for any number of groups
- 🏷️ Automatic labeling of outlier samples
- 📈 Customizable error bars and visualization options
- 🔄 Compatible with Seurat objects

## Installation

You can install the development version of scproportion from GitHub:
```r
# install.packages("devtools")
devtools::install_github("xiaoqqjun/scproportion")
```

## Quick Start
```r
library(scproportion)
library(Seurat)

# Basic usage
p <- plot_cluster_proportion(seurat_obj)

# With custom grouping variables
p <- plot_cluster_proportion(seurat_obj,
                             group_by = "groups",
                             replicate_by = "orig.ident")

# With outlier detection
result <- plot_cluster_proportion(seurat_obj,
                                 outlier_method = "zscore",
                                 outlier_threshold = 2.5,
                                 return_outliers = TRUE)

# View plot
print(result$plot)

# Check outliers
View(result$outliers)
```

## Outlier Detection Methods

The package supports three statistical methods for outlier detection:

### 1. IQR Method (Interquartile Range)
- **Threshold 1.5**: Mild outliers (default)
- **Threshold 3.0**: Extreme outliers
- Best for: Non-normal distributions, small sample sizes

### 2. Z-score Method
- **Threshold 2.0**: ~95% confidence
- **Threshold 2.5**: ~99% confidence
- **Threshold 3.0**: ~99.7% confidence (recommended)
- Best for: Normal distributions, large sample sizes

### 3. Error Bar Method
- **Threshold 2.0**: 2× standard error (default)
- **Threshold 3.0**: 3× standard error
- Best for: Group comparisons, considering sample size

## Examples

### Detect Quality Control Issues
```r
# Use lenient threshold to catch potential QC problems
qc_result <- plot_cluster_proportion(seurat_obj,
                                     outlier_method = "zscore",
                                     outlier_threshold = 2,
                                     outlier_color = "orange",
                                     return_outliers = TRUE)

# Export outlier list
write.csv(qc_result$outliers, "qc_outliers.csv")
```

### Publication-Ready Figures
```r
# Use strict threshold for final analysis
p <- plot_cluster_proportion(seurat_obj,
                             outlier_method = "iqr",
                             outlier_threshold = 3,
                             show_error_bar = TRUE,
                             label_outliers = TRUE)

ggsave("proportion_analysis.pdf", p, width = 12, height = 8)
```

### Compare Detection Methods
```r
methods <- c("iqr", "zscore", "error_bar")
results <- lapply(methods, function(m) {
  plot_cluster_proportion(seurat_obj, 
                         outlier_method = m,
                         return_outliers = TRUE)
})
names(results) <- methods

# Compare number of outliers detected
sapply(results, function(x) nrow(x$outliers))
```

## Documentation

For more details, see:
```r
?plot_cluster_proportion
```

## Citation

If you use scproportion in your research, please cite:
```
Zhijun Feng (2025). scproportion: Visualize and Analyze Cell Type Proportions 
in Single-Cell Data. R package version 0.1.0. 
https://github.com/xiaoqqjun/scproportion
```

## Getting Help

- 🐛 Bug reports: [GitHub Issues](https://github.com/xiaoqqjun/scproportion/issues)
- 💬 Questions: [GitHub Discussions](https://github.com/xiaoqqjun/scproportion/discussions)

## License

MIT License - see [LICENSE](LICENSE) file for details
