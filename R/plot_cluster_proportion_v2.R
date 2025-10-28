#' Plot Cell Type Proportions Across Groups with Outlier Detection (Enhanced Version)
#'
#' This function visualizes cell type proportions across different groups in
#' single-cell data, with flexible cell identity handling and outlier detection.
#'
#' @param seurat_obj A Seurat object containing single-cell data
#' @param group_by Character string specifying the grouping variable (column name in metadata). 
#'   If NULL, will attempt to auto-detect from common names: "groups", "group", "condition", "treatment", "sample_type"
#' @param cell_identity Character string specifying which cell identity to use. Options:
#'   \itemize{
#'     \item "auto" (default): Automatically detect from active.ident
#'     \item "active.ident": Use Idents(seurat_obj)
#'     \item "seurat_clusters": Use seurat_clusters from metadata
#'     \item Any column name in metadata to use as cell identity
#'   }
#' @param replicate_by Character string specifying the replicate/sample variable (column name in metadata). 
#'   If NULL, will attempt to auto-detect from: "orig.ident", "sample", "sample_id", "replicate"
#' @param clusters Vector of cluster/cell type identities to include. If NULL (default), all are included
#' @param colors Vector of colors for groups. If NULL (default), colors are automatically generated
#' @param show_error_bar Logical indicating whether to show error bars. Default: TRUE
#' @param show_points Logical indicating whether to show individual sample points. Default: TRUE
#' @param error_type Character string specifying error type: "se" (standard error) or "sd" (standard deviation). Default: "se"
#' @param point_size Numeric value for the size of sample points. Default: 2
#' @param bar_width Numeric value for the width of bars. Default: 0.7
#' @param ncol Integer specifying number of columns in facet. If NULL (default), automatically determined
#' @param detect_outliers Logical indicating whether to detect outlier samples. Default: TRUE
#' @param outlier_method Character string specifying outlier detection method: "iqr", "zscore", or "error_bar". Default: "error_bar"
#' @param outlier_threshold Numeric threshold for outlier detection. If NULL, defaults are: iqr=1.5, zscore=2, error_bar=2
#' @param label_outliers Logical indicating whether to label outlier samples. Default: TRUE
#' @param outlier_color Character string specifying color for outlier points. Default: "red"
#' @param outlier_size Numeric value for the size of outlier points. Default: 3
#' @param label_size Numeric value for the size of labels. Default: 3
#' @param return_outliers Logical indicating whether to return outlier information. Default: FALSE
#' @param facet_label_prefix Character string to add before facet labels (e.g., "Cluster", "Cell Type"). 
#'   If NULL, automatically determined based on cell_identity type. Set to "" to remove prefix.
#'
#' @return A ggplot object, or a list containing the plot and outlier information if return_outliers = TRUE
#'
#' @details
#' This enhanced version provides flexible cell identity handling:
#' \itemize{
#'   \item Automatically detects active cell identities (Idents)
#'   \item Supports custom cell identity columns from metadata
#'   \item Auto-detects common grouping and replicate column names
#'   \item Better handling of cell type names vs cluster numbers
#' }
#'
#' Three outlier detection methods are available:
#' \itemize{
#'   \item \strong{IQR method}: Identifies outliers beyond Q1 - threshold*IQR or Q3 + threshold*IQR
#'   \item \strong{Z-score method}: Identifies outliers with |Z-score| > threshold
#'   \item \strong{Error bar method}: Identifies outliers beyond mean ± threshold*error
#' }
#'
#' @examples
#' \dontrun{
#' # Basic usage - auto-detect everything
#' p <- plot_cluster_proportion(seurat_obj)
#'
#' # Use active identities (cell types after annotation)
#' p <- plot_cluster_proportion(seurat_obj, cell_identity = "active.ident")
#'
#' # Use seurat_clusters
#' p <- plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")
#'
#' # Use custom cell identity column
#' p <- plot_cluster_proportion(seurat_obj, cell_identity = "cell_type_detailed")
#'
#' # Custom grouping with specific cell types
#' p <- plot_cluster_proportion(seurat_obj,
#'                              group_by = "timepoint",
#'                              cell_identity = "active.ident",
#'                              clusters = c("Microglia", "Astrocytes", "Neurons"))
#'
#' # With outlier detection
#' result <- plot_cluster_proportion(seurat_obj,
#'                                  outlier_method = "zscore",
#'                                  outlier_threshold = 2.5,
#'                                  return_outliers = TRUE)
#' print(result$plot)
#' View(result$outliers)
#' }
#'
#' @import ggplot2
#' @import dplyr
#' @importFrom RColorBrewer brewer.pal
#' @importFrom rlang sym
#' @importFrom stats IQR median quantile sd
#' @export
plot_cluster_proportion <- function(seurat_obj,
                                    group_by = NULL,
                                    cell_identity = "auto",
                                    replicate_by = NULL,
                                    clusters = NULL,
                                    colors = NULL,
                                    show_error_bar = TRUE,
                                    show_points = TRUE,
                                    error_type = "se",
                                    point_size = 2,
                                    bar_width = 0.7,
                                    ncol = NULL,
                                    detect_outliers = TRUE,
                                    outlier_method = "error_bar",
                                    outlier_threshold = NULL,
                                    label_outliers = TRUE,
                                    outlier_color = "red",
                                    outlier_size = 3,
                                    label_size = 3,
                                    return_outliers = FALSE,
                                    facet_label_prefix = NULL) {

  # Check required packages
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required. Please install it.", call. = FALSE)
  }
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required. Please install it.", call. = FALSE)
  }
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package 'RColorBrewer' is required. Please install it.", call. = FALSE)
  }

  if (label_outliers) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      use_ggrepel <- TRUE
    } else {
      warning("Package 'ggrepel' is recommended for better label placement. Installing it will improve visualization.",
              call. = FALSE)
      use_ggrepel <- FALSE
    }
  } else {
    use_ggrepel <- FALSE
  }

  # Get metadata
  meta_data <- seurat_obj@meta.data

  # Auto-detect group_by if not specified
  if (is.null(group_by)) {
    common_group_names <- c("groups", "group", "condition", "treatment", "sample_type", "genotype", "timepoint")
    available_groups <- intersect(common_group_names, colnames(meta_data))
    
    if (length(available_groups) > 0) {
      group_by <- available_groups[1]
      message("Auto-detected group_by: '", group_by, "'")
    } else {
      stop("Could not auto-detect grouping variable. Please specify 'group_by' parameter.\n",
           "Available columns: ", paste(colnames(meta_data), collapse = ", "),
           call. = FALSE)
    }
  }

  # Validate group_by
  if (!group_by %in% colnames(meta_data)) {
    stop(paste0("Column '", group_by, "' not found in metadata.\n",
                "Available columns: ", paste(colnames(meta_data), collapse = ", ")),
         call. = FALSE)
  }

  # Auto-detect replicate_by if not specified
  if (is.null(replicate_by)) {
    common_replicate_names <- c("orig.ident", "sample", "sample_id", "replicate", "sample_name", "donor")
    available_replicates <- intersect(common_replicate_names, colnames(meta_data))
    
    if (length(available_replicates) > 0) {
      replicate_by <- available_replicates[1]
      message("Auto-detected replicate_by: '", replicate_by, "'")
    } else {
      stop("Could not auto-detect replicate variable. Please specify 'replicate_by' parameter.\n",
           "Available columns: ", paste(colnames(meta_data), collapse = ", "),
           call. = FALSE)
    }
  }

  # Validate replicate_by
  if (!replicate_by %in% colnames(meta_data)) {
    stop(paste0("Column '", replicate_by, "' not found in metadata.\n",
                "Available columns: ", paste(colnames(meta_data), collapse = ", ")),
         call. = FALSE)
  }

  # Handle cell identity
  identity_source <- cell_identity  # Store for determining facet label
  
  if (cell_identity == "auto" || cell_identity == "active.ident") {
    # Use active.ident
    if (!is.null(seurat_obj@active.ident)) {
      meta_data$cell_identity <- as.character(seurat_obj@active.ident)
      if (cell_identity == "auto") {
        message("Using active cell identities (Idents)")
      }
      identity_source <- "active.ident"
    } else {
      stop("No active identities found. Please run clustering or specify a different cell_identity.",
           call. = FALSE)
    }
  } else if (cell_identity == "seurat_clusters") {
    # Use seurat_clusters
    if ("seurat_clusters" %in% colnames(meta_data)) {
      meta_data$cell_identity <- as.character(meta_data$seurat_clusters)
      identity_source <- "seurat_clusters"
    } else {
      stop("Column 'seurat_clusters' not found in metadata.",
           call. = FALSE)
    }
  } else {
    # Use custom column
    if (cell_identity %in% colnames(meta_data)) {
      meta_data$cell_identity <- as.character(meta_data[[cell_identity]])
      identity_source <- cell_identity
      message("Using cell identity from column: '", cell_identity, "'")
    } else {
      stop(paste0("Column '", cell_identity, "' not found in metadata.\n",
                  "Available columns: ", paste(colnames(meta_data), collapse = ", ")),
           call. = FALSE)
    }
  }

  # Filter by specified clusters/cell types
  if (!is.null(clusters)) {
    clusters <- as.character(clusters)
    meta_data <- dplyr::filter(meta_data, cell_identity %in% clusters)
    if (nrow(meta_data) == 0) {
      stop("No data remaining after filtering. Please check the 'clusters' parameter.",
           call. = FALSE)
    }
  }

  # Set default threshold
  if (is.null(outlier_threshold)) {
    outlier_threshold <- switch(outlier_method,
                                "iqr" = 1.5,
                                "zscore" = 2,
                                "error_bar" = 2,
                                2)
  }

  # Calculate proportions
  prop_data <- meta_data %>%
    dplyr::group_by(!!rlang::sym(group_by), !!rlang::sym(replicate_by), cell_identity) %>%
    dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(!!rlang::sym(group_by), !!rlang::sym(replicate_by)) %>%
    dplyr::mutate(proportion = count / sum(count) * 100) %>%
    dplyr::ungroup()

  # Calculate statistics
  stat_data <- prop_data %>%
    dplyr::group_by(!!rlang::sym(group_by), cell_identity) %>%
    dplyr::summarise(
      mean_prop = mean(proportion),
      sd_prop = stats::sd(proportion),
      se_prop = stats::sd(proportion) / sqrt(dplyr::n()),
      median_prop = stats::median(proportion),
      q1 = stats::quantile(proportion, 0.25),
      q3 = stats::quantile(proportion, 0.75),
      iqr = stats::IQR(proportion),
      n = dplyr::n(),
      .groups = "drop"
    )

  if (error_type == "se") {
    stat_data$error <- stat_data$se_prop
  } else {
    stat_data$error <- stat_data$sd_prop
  }

  # Outlier detection
  outlier_samples <- NULL
  if (detect_outliers) {
    prop_data <- prop_data %>%
      dplyr::left_join(stat_data, by = c(group_by, "cell_identity"))

    if (outlier_method == "iqr") {
      prop_data <- prop_data %>%
        dplyr::mutate(
          lower_bound = q1 - outlier_threshold * iqr,
          upper_bound = q3 + outlier_threshold * iqr,
          is_outlier = proportion < lower_bound | proportion > upper_bound,
          deviation = ifelse(proportion < lower_bound,
                             proportion - lower_bound,
                             ifelse(proportion > upper_bound,
                                    proportion - upper_bound, 0))
        )
    } else if (outlier_method == "zscore") {
      prop_data <- prop_data %>%
        dplyr::mutate(
          zscore = (proportion - mean_prop) / sd_prop,
          is_outlier = abs(zscore) > outlier_threshold,
          deviation = proportion - mean_prop
        )
    } else if (outlier_method == "error_bar") {
      prop_data <- prop_data %>%
        dplyr::mutate(
          lower_bound = mean_prop - outlier_threshold * error,
          upper_bound = mean_prop + outlier_threshold * error,
          is_outlier = proportion < lower_bound | proportion > upper_bound,
          deviation = ifelse(proportion < lower_bound,
                             proportion - lower_bound,
                             ifelse(proportion > upper_bound,
                                    proportion - upper_bound, 0))
        )
    }

    outlier_samples <- prop_data %>%
      dplyr::filter(is_outlier) %>%
      dplyr::arrange(desc(abs(deviation))) %>%
      dplyr::select(!!rlang::sym(group_by), !!rlang::sym(replicate_by), cell_identity,
                    proportion, mean_prop, deviation, dplyr::everything())

    if (nrow(outlier_samples) > 0) {
      message("\n========== Outliers Detected ==========")
      message("Method: ", outlier_method)
      message("Threshold: ", outlier_threshold)
      message("Number of outliers: ", nrow(outlier_samples))
      message("\nTop outliers (by deviation):")
      print(outlier_samples %>%
              dplyr::select(!!rlang::sym(replicate_by), !!rlang::sym(group_by),
                            cell_identity, proportion, mean_prop, deviation) %>%
              head(10))
    } else {
      message("\nNo outliers detected.")
    }
  }

  # Generate colors
  n_groups <- length(unique(stat_data[[group_by]]))

  if (is.null(colors)) {
    if (n_groups <= 9) {
      colors <- RColorBrewer::brewer.pal(max(3, n_groups), "Set1")[1:n_groups]
    } else if (n_groups <= 12) {
      colors <- RColorBrewer::brewer.pal(n_groups, "Set3")
    } else {
      colors <- grDevices::colorRampPalette(
        RColorBrewer::brewer.pal(11, "Spectral")
      )(n_groups)
    }
  } else {
    if (length(colors) < n_groups) {
      warning("Insufficient colors provided. Colors will be automatically extended.",
              call. = FALSE)
      colors <- grDevices::colorRampPalette(colors)(n_groups)
    }
  }

  # Determine facet label prefix
  if (is.null(facet_label_prefix)) {
    # Auto-determine based on identity source
    if (identity_source %in% c("seurat_clusters", "clusters")) {
      facet_label_prefix <- "Cluster"
    } else if (identity_source == "active.ident") {
      # Check if identities are numeric (clusters) or text (cell types)
      sample_idents <- unique(meta_data$cell_identity)[1:min(5, length(unique(meta_data$cell_identity)))]
      if (all(grepl("^[0-9]+$", sample_idents))) {
        facet_label_prefix <- "Cluster"
      } else {
        facet_label_prefix <- ""  # No prefix for cell type names
      }
    } else {
      facet_label_prefix <- ""  # No prefix for custom columns
    }
  }

  # Create labeller function
  if (facet_label_prefix == "") {
    facet_labeller <- ggplot2::labeller(cell_identity = function(x) x)
  } else {
    facet_labeller <- ggplot2::labeller(cell_identity = function(x) paste(facet_label_prefix, x))
  }

  # Create plot
  p <- ggplot2::ggplot(stat_data,
                       ggplot2::aes(x = !!rlang::sym(group_by),
                                    y = mean_prop,
                                    fill = !!rlang::sym(group_by))) +
    ggplot2::geom_bar(stat = "identity", width = bar_width, color = "black", size = 0.3) +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::facet_wrap(~ cell_identity, scales = "free_y", ncol = ncol,
                        labeller = facet_labeller) +
    ggplot2::labs(
      x = group_by,
      y = "Proportion (%)",
      fill = group_by,
      title = "Cell Type Proportion across Groups"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = ggplot2::element_text(size = 10),
      axis.title = ggplot2::element_text(size = 12, face = "bold"),
      strip.text = ggplot2::element_text(size = 11, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "gray90", color = "black"),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 11, face = "bold"),
      legend.text = ggplot2::element_text(size = 10),
      panel.grid.minor = ggplot2::element_blank()
    )

  # Add error bars
  if (show_error_bar) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_prop - error, ymax = mean_prop + error),
      width = 0.2,
      size = 0.5,
      color = "black"
    )
  }

  # Add points
  if (show_points) {
    if (detect_outliers) {
      normal_data <- prop_data %>% dplyr::filter(!is_outlier)
      if (nrow(normal_data) > 0) {
        p <- p + ggplot2::geom_point(
          data = normal_data,
          ggplot2::aes(x = !!rlang::sym(group_by), y = proportion),
          position = ggplot2::position_jitter(width = 0.1, height = 0),
          size = point_size,
          shape = 21,
          fill = "white",
          color = "black",
          alpha = 0.7
        )
      }

      outlier_data <- prop_data %>% dplyr::filter(is_outlier)
      if (nrow(outlier_data) > 0) {
        p <- p + ggplot2::geom_point(
          data = outlier_data,
          ggplot2::aes(x = !!rlang::sym(group_by), y = proportion),
          position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 42),
          size = outlier_size,
          shape = 21,
          fill = outlier_color,
          color = "black",
          alpha = 0.9,
          stroke = 1.5
        )

        if (label_outliers) {
          if (use_ggrepel) {
            p <- p + ggrepel::geom_text_repel(
              data = outlier_data,
              ggplot2::aes(x = !!rlang::sym(group_by),
                           y = proportion,
                           label = !!rlang::sym(replicate_by)),
              position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 42),
              size = label_size,
              color = "black",
              fontface = "bold",
              box.padding = 0.5,
              point.padding = 0.3,
              segment.color = "grey50",
              segment.size = 0.3,
              max.overlaps = 20,
              min.segment.length = 0
            )
          } else {
            p <- p + ggplot2::geom_text(
              data = outlier_data,
              ggplot2::aes(x = !!rlang::sym(group_by),
                           y = proportion,
                           label = !!rlang::sym(replicate_by)),
              position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 42),
              size = label_size,
              color = "black",
              fontface = "bold",
              vjust = -0.5
            )
          }
        }
      }
    } else {
      p <- p + ggplot2::geom_point(
        data = prop_data,
        ggplot2::aes(x = !!rlang::sym(group_by), y = proportion),
        position = ggplot2::position_jitter(width = 0.1, height = 0),
        size = point_size,
        shape = 21,
        fill = "white",
        color = "black",
        alpha = 0.7
      )
    }
  }

  # Print summary
  message("\n========== Summary ==========")
  message("Cell identity source: ", identity_source)
  message("Grouping variable (", group_by, "): ", n_groups, " groups")
  message("Sample variable (", replicate_by, "): ",
          length(unique(prop_data[[replicate_by]])), " samples")
  message("Number of cell identities: ", length(unique(stat_data$cell_identity)))
  if (detect_outliers) {
    message("Number of outlier observations: ", sum(prop_data$is_outlier))
  }
  message("=============================\n")

  # Return results
  if (return_outliers && detect_outliers) {
    return(list(
      plot = p,
      outliers = outlier_samples,
      prop_data = prop_data,
      stat_data = stat_data
    ))
  } else {
    return(p)
  }
}
