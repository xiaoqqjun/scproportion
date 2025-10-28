## 初始安装 
```r
# install.packages("devtools")
devtools::install_github("xiaoqqjun/scproportion")
```

## Quick Start
```r
library(scproportion)
library(Seurat)
```
# plot_cluster_proportion 升级版 (v2.0)

## 核心改进 🚀

### ✨ 1. 灵活的细胞身份识别
```r
# 新增参数 cell_identity，解决核心问题！
cell_identity = "auto"           # 自动检测 Idents (推荐)
cell_identity = "active.ident"   # 使用当前 Idents (细胞类型注释)
cell_identity = "seurat_clusters" # 使用聚类编号
cell_identity = "your_column"    # 使用任意metadata列
```

### ✨ 2. 智能参数自动检测
```r
# 不再需要手动指定这些参数！
group_by = NULL      # 自动检测: groups, condition, treatment, timepoint 等
replicate_by = NULL  # 自动检测: orig.ident, sample, sample_id 等
```

### ✨ 3. 智能标签显示
- 聚类编号 → "Cluster 0", "Cluster 1"
- 细胞类型 → "Microglia", "Astrocytes" (无前缀)
- 可自定义: `facet_label_prefix = "你的前缀"`

## 快速开始

### 最简单的使用（全自动）
```r
# 一行代码搞定！
plot_cluster_proportion(seurat_obj)
```

### 聚类阶段
```r
# 使用聚类编号
plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")
```

### 注释后
```r
# 已经定义了细胞类型
Idents(seurat_obj) <- seurat_obj$cell_type

# 自动使用新的细胞类型
plot_cluster_proportion(seurat_obj, cell_identity = "auto")

# 只看特定细胞类型
plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto",
  clusters = c("Microglia", "Astrocytes", "Neurons")
)
```

## 前后对比

| 场景 | 原版 | 升级版 |
|------|------|--------|
| 细胞身份 | ❌ 固定用 seurat_clusters | ✅ 灵活切换，自动检测 |
| 分组变量 | ❌ 固定 "groups" | ✅ 自动检测常见列名 |
| 样本变量 | ❌ 固定 "orig.ident" | ✅ 自动检测常见列名 |
| 标签显示 | ❌ 总是 "Cluster X" | ✅ 智能判断 |
| 错误提示 | ❌ 简单提示 | ✅ 列出所有可用列 |

## 典型工作流示例

```r
# 步骤1: 聚类
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
p1 <- plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")

# 步骤2: 注释细胞类型
Idents(seurat_obj) <- plyr::mapvalues(
  Idents(seurat_obj),
  from = c("0", "1", "2"),
  to = c("Microglia", "Astrocytes", "Neurons")
)

# 步骤3: 查看细胞类型比例（自动切换）
p2 <- plot_cluster_proportion(seurat_obj, cell_identity = "auto")
# 显示: "Microglia", "Astrocytes", "Neurons" (无 "Cluster" 前缀)

# 步骤4: 检测异常样本
result <- plot_cluster_proportion(
  seurat_obj,
  cell_identity = "auto",
  return_outliers = TRUE
)
View(result$outliers)
```

## 文件说明

- **plot_cluster_proportion_v2.R** - 升级后的完整代码
- **UPGRADE_GUIDE.md** - 详细的升级说明和示例
- **README.md** (本文件) - 快速参考

## 向后兼容 ✅

原有代码完全兼容：
```r
# 原版写法仍然有效
plot_cluster_proportion(seurat_obj, 
                       group_by = "groups",
                       replicate_by = "orig.ident")
```

## 关键特性一览表

| 特性 | 参数 | 默认值 | 说明 |
|------|------|--------|------|
| 细胞身份 | `cell_identity` | "auto" | 自动检测或指定 |
| 分组变量 | `group_by` | NULL | NULL时自动检测 |
| 样本变量 | `replicate_by` | NULL | NULL时自动检测 |
| 标签前缀 | `facet_label_prefix` | NULL | NULL时智能判断 |
| 异常检测 | `detect_outliers` | TRUE | 检测异常样本 |
| 返回异常 | `return_outliers` | FALSE | 返回异常信息 |

## 推荐设置

### 日常分析（快速）
```r
plot_cluster_proportion(seurat_obj)
```

### 发表图表（精细）
```r
plot_cluster_proportion(
  seurat_obj,
  cell_identity = "active.ident",
  group_by = "condition",
  colors = c("#E64B35", "#4DBBD5", "#00A087"),
  show_error_bar = TRUE,
  error_type = "se",
  outlier_method = "error_bar",
  label_outliers = TRUE
)
```

---

📝 **需要详细说明？** 请查看 `UPGRADE_GUIDE.md`

🐛 **遇到问题？** 新版会提供详细的错误信息和可用选项
