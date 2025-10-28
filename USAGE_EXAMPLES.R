# 实际使用示例脚本
# plot_cluster_proportion v2.0 使用演示

library(Seurat)

# 假设你已经加载了升级后的函数
# source("plot_cluster_proportion_v2.R")

# ============================================================
# 示例1: 最简单的使用（推荐新手）
# ============================================================

# 加载你的 Seurat 对象
# seurat_obj <- readRDS("your_seurat_object.rds")

# 一行代码，全自动
p <- plot_cluster_proportion(seurat_obj)
print(p)

# 函数会自动：
# ✓ 检测分组变量（condition, treatment, groups 等）
# ✓ 检测样本变量（orig.ident, sample 等）
# ✓ 使用当前的细胞身份 (Idents)
# ✓ 判断是否需要 "Cluster" 前缀


# ============================================================
# 示例2: 聚类分析阶段
# ============================================================

# 刚完成聚类
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

# 方法A: 明确使用聚类编号
p1 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "seurat_clusters"
)

# 方法B: 自动检测（推荐）
p2 <- plot_cluster_proportion(seurat_obj)
# 如果当前 Idents 是聚类，会自动使用

# 保存图片
ggsave("cluster_proportions.pdf", p1, width = 12, height = 8)


# ============================================================
# 示例3: 细胞类型注释后
# ============================================================

# 标注细胞类型
cluster_names <- c(
  "0" = "Microglia",
  "1" = "Astrocytes", 
  "2" = "Neurons",
  "3" = "Oligodendrocytes",
  "4" = "OPCs",
  "5" = "Endothelial"
)

# 方法1: 直接修改 Idents
Idents(seurat_obj) <- plyr::mapvalues(
  x = Idents(seurat_obj),
  from = names(cluster_names),
  to = cluster_names
)

# 方法2: 添加到 metadata
seurat_obj$cell_type <- Idents(seurat_obj)

# 现在绘图，自动使用新的细胞类型！
p3 <- plot_cluster_proportion(seurat_obj)
# 显示: "Microglia", "Astrocytes" 等，没有 "Cluster" 前缀

# 或明确指定
p4 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident"
)

ggsave("celltype_proportions.pdf", p3, width = 12, height = 8)


# ============================================================
# 示例4: 只看特定细胞类型
# ============================================================

# 只关注免疫细胞
p5 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident",
  clusters = c("Microglia", "T cells", "Macrophages", "Monocytes")
)

# 只关注神经胶质细胞
p6 <- plot_cluster_proportion(
  seurat_obj,
  clusters = c("Astrocytes", "Oligodendrocytes", "OPCs")
)


# ============================================================
# 示例5: 多层次细胞分类
# ============================================================

# 添加粗分类
seurat_obj$broad_class <- ifelse(
  seurat_obj$cell_type %in% c("Microglia", "T cells", "Macrophages"),
  "Immune",
  ifelse(
    seurat_obj$cell_type %in% c("Astrocytes", "Oligodendrocytes", "OPCs"),
    "Glial",
    "Neuronal"
  )
)

# 添加细分类（假设进一步细分）
seurat_obj$fine_class <- ... # 你的详细分类

# 查看粗分类
p7 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "broad_class",
  facet_label_prefix = "Cell Class"
)

# 查看细分类
p8 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "fine_class",
  facet_label_prefix = ""  # 不要前缀
)

# 对比原始聚类
p9 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "seurat_clusters"
)

# 组合图片
library(patchwork)
combined <- p7 | p8 | p9
ggsave("multi_level_classification.pdf", combined, width = 20, height = 8)


# ============================================================
# 示例6: 自定义分组和样本变量
# ============================================================

# 如果自动检测的不对，可以手动指定
p10 <- plot_cluster_proportion(
  seurat_obj,
  group_by = "timepoint",      # 按时间点分组
  replicate_by = "donor_id",   # 按供体分样本
  cell_identity = "cell_type"
)


# ============================================================
# 示例7: 异常值检测和标注
# ============================================================

# 基础异常检测
p11 <- plot_cluster_proportion(
  seurat_obj,
  detect_outliers = TRUE,
  outlier_method = "error_bar",
  outlier_threshold = 2,
  label_outliers = TRUE
)

# 返回异常值信息
result <- plot_cluster_proportion(
  seurat_obj,
  detect_outliers = TRUE,
  outlier_method = "zscore",
  outlier_threshold = 2.5,
  return_outliers = TRUE
)

# 查看图形
print(result$plot)

# 查看异常样本列表
View(result$outliers)

# 导出异常样本信息
write.csv(result$outliers, "outlier_samples.csv", row.names = FALSE)

# 获取统计数据
summary_stats <- result$stat_data
write.csv(summary_stats, "proportion_statistics.csv", row.names = FALSE)


# ============================================================
# 示例8: 发表级图表定制
# ============================================================

# 自定义颜色
custom_colors <- c(
  "Control" = "#4DBBD5",
  "Treatment1" = "#E64B35",
  "Treatment2" = "#00A087"
)

p12 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident",
  group_by = "condition",
  colors = custom_colors,
  show_error_bar = TRUE,
  error_type = "se",
  point_size = 2.5,
  bar_width = 0.8,
  detect_outliers = TRUE,
  outlier_method = "error_bar",
  outlier_threshold = 2,
  label_outliers = TRUE,
  outlier_color = "#DC0000",
  outlier_size = 3.5,
  label_size = 3
)

# 进一步美化
p12_final <- p12 + 
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  ) +
  labs(title = "Cell Type Distribution Across Treatment Groups")

ggsave("publication_figure.pdf", p12_final, width = 14, height = 10, dpi = 300)


# ============================================================
# 示例9: 批量处理多个条件
# ============================================================

# 如果你有多个分组变量想比较
conditions <- c("timepoint", "treatment", "genotype")

plot_list <- lapply(conditions, function(cond) {
  plot_cluster_proportion(
    seurat_obj,
    group_by = cond,
    cell_identity = "active.ident",
    detect_outliers = FALSE,  # 批量时可以关闭
    show_error_bar = TRUE
  ) + 
    labs(title = paste("Grouped by", cond))
})

# 组合所有图
library(patchwork)
combined_plots <- wrap_plots(plot_list, ncol = 2)
ggsave("all_conditions.pdf", combined_plots, width = 16, height = 12)


# ============================================================
# 示例10: 交互式探索不同设置
# ============================================================

# 函数封装，方便快速测试
quick_plot <- function(identity = "auto", 
                       group = NULL, 
                       cell_types = NULL) {
  plot_cluster_proportion(
    seurat_obj,
    cell_identity = identity,
    group_by = group,
    clusters = cell_types
  )
}

# 快速测试
quick_plot()  # 全默认
quick_plot(identity = "seurat_clusters")  # 看聚类
quick_plot(identity = "cell_type")  # 看细胞类型
quick_plot(identity = "cell_type", 
           cell_types = c("Microglia", "Astrocytes"))  # 看特定类型


# ============================================================
# 示例11: 检查数据质量
# ============================================================

# 查看哪些样本可能有问题
result <- plot_cluster_proportion(
  seurat_obj,
  detect_outliers = TRUE,
  outlier_method = "iqr",
  outlier_threshold = 1.5,
  return_outliers = TRUE
)

# 分析异常样本
if (nrow(result$outliers) > 0) {
  print("发现异常样本:")
  print(table(result$outliers$orig.ident))
  
  # 按偏差程度排序
  top_outliers <- result$outliers %>%
    arrange(desc(abs(deviation))) %>%
    head(10)
  
  print("最严重的异常:")
  print(top_outliers[, c("orig.ident", "groups", "cell_identity", 
                         "proportion", "mean_prop", "deviation")])
}


# ============================================================
# 示例12: 时间序列分析
# ============================================================

# 如果有时间点数据
# seurat_obj$timepoint <- factor(seurat_obj$timepoint, 
#                                levels = c("D0", "D3", "D7", "D14", "D30"))

p_time <- plot_cluster_proportion(
  seurat_obj,
  group_by = "timepoint",
  cell_identity = "cell_type",
  colors = RColorBrewer::brewer.pal(5, "YlGnBu")
)

ggsave("timecourse_proportions.pdf", p_time, width = 14, height = 10)


# ============================================================
# 调试和信息查看
# ============================================================

# 升级版会自动打印有用的信息
p_debug <- plot_cluster_proportion(seurat_obj)

# 输出示例:
# Auto-detected group_by: 'condition'
# Auto-detected replicate_by: 'orig.ident'
# Using active cell identities (Idents)
# 
# ========== Summary ==========
# Cell identity source: active.ident
# Grouping variable (condition): 3 groups
# Sample variable (orig.ident): 12 samples
# Number of cell identities: 8
# Number of outlier observations: 2
# =============================


# ============================================================
# 完整的分析流程示例
# ============================================================

# 1. 加载和预处理
seurat_obj <- readRDS("your_data.rds")

# 2. 初始聚类查看
p_clusters <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "seurat_clusters"
)
ggsave("01_initial_clusters.pdf", p_clusters, width = 12, height = 8)

# 3. 标注细胞类型
Idents(seurat_obj) <- seurat_obj$cell_type

# 4. 查看细胞类型分布
p_celltypes <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto"
)
ggsave("02_cell_types.pdf", p_celltypes, width = 12, height = 8)

# 5. 重点关注某些细胞类型
p_focused <- plot_cluster_proportion(
  seurat_obj,
  clusters = c("Microglia", "Astrocytes", "Neurons"),
  return_outliers = TRUE
)
ggsave("03_focused_celltypes.pdf", p_focused$plot, width = 10, height = 6)
write.csv(p_focused$outliers, "03_outliers.csv", row.names = FALSE)

# 6. 多层次分类
seurat_obj$broad_type <- ...  # 添加粗分类
p_broad <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "broad_type"
)
ggsave("04_broad_classification.pdf", p_broad, width = 10, height = 6)

# 7. 最终发表图
p_final <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "cell_type",
  group_by = "condition",
  colors = custom_colors,
  detect_outliers = TRUE,
  outlier_method = "error_bar"
) +
  labs(title = "Cell Type Distribution in Disease vs Control") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

ggsave("05_final_publication.pdf", p_final, width = 14, height = 10, dpi = 300)

print("分析完成！")
