# plot_cluster_proportion 升级说明 (v2.0)

## 主要改进

### 1. **灵活的细胞身份处理** (核心升级)

原版问题：
- 固定使用 `seurat_clusters`，无法适应细胞注释后的变化

新版特性：
```r
# 新增 cell_identity 参数，支持4种模式：

# 模式1：自动检测（推荐）
plot_cluster_proportion(seurat_obj, cell_identity = "auto")

# 模式2：使用当前活动的Idents（注释后的细胞类型）
plot_cluster_proportion(seurat_obj, cell_identity = "active.ident")

# 模式3：使用seurat_clusters（聚类编号）
plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")

# 模式4：使用自定义metadata列
plot_cluster_proportion(seurat_obj, cell_identity = "cell_type_detailed")
```

### 2. **智能自动检测**

原版问题：
- `group_by` 固定为 "groups"
- `replicate_by` 固定为 "orig.ident"

新版特性：
```r
# 自动检测常见的列名
# group_by 自动检测: "groups", "group", "condition", "treatment", "sample_type", "genotype", "timepoint"
# replicate_by 自动检测: "orig.ident", "sample", "sample_id", "replicate", "sample_name", "donor"

# 最简单的调用 - 全自动
plot_cluster_proportion(seurat_obj)
```

### 3. **智能标签前缀**

新增 `facet_label_prefix` 参数：
- 自动判断：数字聚类显示 "Cluster X"，细胞类型名直接显示
- 可自定义前缀
- 可设为 `""` 移除前缀

```r
# 自动判断（默认）
plot_cluster_proportion(seurat_obj)  
# 聚类：显示 "Cluster 0", "Cluster 1"
# 细胞类型：显示 "Microglia", "Astrocytes"

# 自定义前缀
plot_cluster_proportion(seurat_obj, facet_label_prefix = "Cell Type")

# 无前缀
plot_cluster_proportion(seurat_obj, facet_label_prefix = "")
```

## 典型使用场景

### 场景1：初始聚类分析
```r
# 刚完成聚类，使用聚类编号
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

p <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "seurat_clusters",  # 或 "auto"
  group_by = "condition",
  replicate_by = "sample"
)
```

### 场景2：细胞注释后
```r
# 已经定义了细胞类型
Idents(seurat_obj) <- "cell_type"
# 或者
seurat_obj$cell_type <- c("Microglia", "Astrocytes", ...)
Idents(seurat_obj) <- seurat_obj$cell_type

p <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto",  # 自动使用active.ident
  group_by = "treatment",
  clusters = c("Microglia", "Astrocytes", "Neurons")  # 只看特定细胞类型
)
```

### 场景3：使用自定义细胞分类
```r
# 你有多个细胞分类层级
seurat_obj$broad_type <- ...   # 粗分类
seurat_obj$fine_type <- ...    # 细分类

# 使用粗分类
p1 <- plot_cluster_proportion(seurat_obj, cell_identity = "broad_type")

# 使用细分类
p2 <- plot_cluster_proportion(seurat_obj, cell_identity = "fine_type")
```

### 场景4：完全自动（最简单）
```r
# 函数会自动检测：
# - 使用 Idents(seurat_obj) 作为细胞身份
# - 检测 group_by（如 "groups", "condition" 等）
# - 检测 replicate_by（如 "orig.ident", "sample" 等）

p <- plot_cluster_proportion(seurat_obj)
```

## 参数对比表

| 功能 | 原版 | 升级版 |
|------|------|--------|
| 细胞身份 | 固定 seurat_clusters | 4种模式可选 + 自动检测 |
| group_by | 固定 "groups" | NULL时自动检测 |
| replicate_by | 固定 "orig.ident" | NULL时自动检测 |
| 标签前缀 | 固定 "Cluster" | 自动判断或自定义 |
| 错误提示 | 基础 | 详细的可用列名提示 |

## 向后兼容性

原有代码仍然可用：
```r
# 原版调用方式
plot_cluster_proportion(seurat_obj, 
                       group_by = "groups",
                       replicate_by = "orig.ident")

# 仍然有效！但现在更灵活了
```

## 完整示例工作流

```r
library(Seurat)

# ===== 阶段1: 聚类分析 =====
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

# 查看聚类比例（使用聚类编号）
p1 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "seurat_clusters"
)

# ===== 阶段2: 细胞注释 =====
# 方法1: 直接设置Idents
new_idents <- c("0" = "Microglia", "1" = "Astrocytes", 
                "2" = "Neurons", "3" = "Oligodendrocytes")
Idents(seurat_obj) <- plyr::mapvalues(
  Idents(seurat_obj),
  from = names(new_idents),
  to = new_idents
)

# 方法2: 添加到metadata
seurat_obj$cell_type <- Idents(seurat_obj)

# 查看细胞类型比例（自动使用新的Idents）
p2 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto"  # 或 "active.ident"
)

# ===== 阶段3: 细分分析 =====
# 只看免疫细胞
p3 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident",
  clusters = c("Microglia", "T cells", "Macrophages")
)

# 使用自定义细分类
seurat_obj$detailed_type <- ...  # 更详细的分类
p4 <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "detailed_type",
  facet_label_prefix = ""  # 直接显示名字
)

# ===== 阶段4: 异常值检测 =====
result <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto",
  outlier_method = "error_bar",
  outlier_threshold = 2,
  return_outliers = TRUE
)

print(result$plot)
View(result$outliers)  # 查看异常样本
```

## 错误提示改进

原版：
```
Error: Column 'groups' not found in metadata.
```

升级版：
```
Error: Column 'groups' not found in metadata.
Available columns: orig.ident, nCount_RNA, nFeature_RNA, condition, sample, 
                   cell_type, seurat_clusters, Phase, treatment, timepoint
```

更清晰的指导！

## 调试信息

新版会自动输出有用的信息：
```r
p <- plot_cluster_proportion(seurat_obj)

# 输出:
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
```

## 推荐使用模式

### 快速探索
```r
# 让函数自动处理一切
plot_cluster_proportion(seurat_obj)
```

### 精确控制
```r
plot_cluster_proportion(
  seurat_obj,
  cell_identity = "cell_type_level2",  # 明确指定
  group_by = "treatment",
  replicate_by = "sample_id",
  clusters = c("Type1", "Type2"),
  facet_label_prefix = "Cell Type"
)
```

### 发表级图表
```r
plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident",
  group_by = "condition",
  colors = c("#E64B35", "#4DBBD5", "#00A087"),
  show_error_bar = TRUE,
  error_type = "se",
  detect_outliers = TRUE,
  outlier_method = "error_bar",
  label_outliers = TRUE,
  facet_label_prefix = ""
)
```
