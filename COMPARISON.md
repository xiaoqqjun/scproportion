# 原版 vs 升级版对比示例

## 场景1: 基本使用

### ❌ 原版的问题
```r
# 必须明确指定，即使是默认值
plot_cluster_proportion(seurat_obj, 
                       group_by = "groups",        # 固定写法
                       replicate_by = "orig.ident") # 固定写法
                       
# 如果你的数据列名不是 "groups"，必须手动修改
# 如果忘记指定，会出错
```

### ✅ 升级版的改进
```r
# 全自动，一行搞定
plot_cluster_proportion(seurat_obj)

# 函数会自动：
# 1. 检测 group_by: "groups", "group", "condition", "treatment" 等
# 2. 检测 replicate_by: "orig.ident", "sample", "sample_id" 等
# 3. 使用当前的 Idents(seurat_obj)
```

---

## 场景2: 聚类阶段 → 细胞注释阶段

### ❌ 原版的问题
```r
# 聚类阶段
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
p1 <- plot_cluster_proportion(seurat_obj, 
                              group_by = "groups",
                              replicate_by = "orig.ident")
# 显示: "Cluster 0", "Cluster 1", ...  ✅ 正常

# 细胞注释后
Idents(seurat_obj) <- seurat_obj$cell_type  # 现在是细胞类型了
p2 <- plot_cluster_proportion(seurat_obj,
                              group_by = "groups",
                              replicate_by = "orig.ident")
# 问题：仍然从 seurat_clusters 读取！
# 显示: "Cluster 0", "Cluster 1", ... ❌ 错误！
# 无法自动使用新的细胞类型标注
```

### ✅ 升级版的改进
```r
# 聚类阶段
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
p1 <- plot_cluster_proportion(seurat_obj, cell_identity = "auto")
# 显示: "Cluster 0", "Cluster 1", ... ✅

# 细胞注释后
Idents(seurat_obj) <- seurat_obj$cell_type
p2 <- plot_cluster_proportion(seurat_obj, cell_identity = "auto")
# 显示: "Microglia", "Astrocytes", "Neurons" ✅
# 自动切换到新的细胞类型！无需修改代码！
```

---

## 场景3: 使用不同的细胞分类

### ❌ 原版的限制
```r
# 你有多层分类
seurat_obj$broad_type <- c("Immune", "Glial", "Neuronal", ...)
seurat_obj$fine_type <- c("Microglia", "Astrocytes", "Neurons", ...)

# 原版无法灵活切换
# 只能看 seurat_clusters
p <- plot_cluster_proportion(seurat_obj)
# 永远显示数字聚类 ❌
```

### ✅ 升级版的灵活性
```r
# 相同的数据，多种视角
seurat_obj$broad_type <- c("Immune", "Glial", "Neuronal", ...)
seurat_obj$fine_type <- c("Microglia", "Astrocytes", "Neurons", ...)

# 粗分类
p1 <- plot_cluster_proportion(seurat_obj, cell_identity = "broad_type")
# 显示: "Immune", "Glial", "Neuronal" ✅

# 细分类
p2 <- plot_cluster_proportion(seurat_obj, cell_identity = "fine_type")
# 显示: "Microglia", "Astrocytes", "Neurons" ✅

# 聚类编号
p3 <- plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")
# 显示: "Cluster 0", "Cluster 1", ... ✅

# 当前 Idents
p4 <- plot_cluster_proportion(seurat_obj, cell_identity = "auto")
# 显示当前设置的身份 ✅
```

---

## 场景4: 错误提示

### ❌ 原版的提示
```r
plot_cluster_proportion(seurat_obj, group_by = "treatment")

# 错误: Column 'treatment' not found in metadata.
# 
# 😕 然后你不知道该用什么...
```

### ✅ 升级版的提示
```r
plot_cluster_proportion(seurat_obj, group_by = "treatment")

# 错误: Column 'treatment' not found in metadata.
# Available columns: orig.ident, nCount_RNA, nFeature_RNA, 
#                    condition, sample, cell_type, seurat_clusters, 
#                    Phase, genotype, timepoint
#
# 😊 清楚地看到所有可用选项！
```

---

## 场景5: 标签显示

### ❌ 原版的固定显示
```r
# 聚类时
p1 <- plot_cluster_proportion(seurat_obj)
# 显示: "Cluster 0", "Cluster 1", ... ✅

# 细胞类型时（假设能用，但原版不能）
p2 <- plot_cluster_proportion(seurat_obj)
# 如果能用细胞类型，也会显示: "Cluster Microglia" ❌
# "Cluster" 前缀在这里很奇怪
```

### ✅ 升级版的智能显示
```r
# 聚类时
p1 <- plot_cluster_proportion(seurat_obj, cell_identity = "seurat_clusters")
# 显示: "Cluster 0", "Cluster 1", ... ✅

# 细胞类型时
p2 <- plot_cluster_proportion(seurat_obj, cell_identity = "active.ident")
# 显示: "Microglia", "Astrocytes", "Neurons" ✅
# 智能判断，自动去除 "Cluster" 前缀

# 也可以自定义
p3 <- plot_cluster_proportion(seurat_obj, 
                              cell_identity = "active.ident",
                              facet_label_prefix = "Cell Type")
# 显示: "Cell Type Microglia", ... ✅
```

---

## 场景6: 典型分析流程对比

### ❌ 原版流程（不灵活）
```r
# Step 1: 聚类
seurat_obj <- FindClusters(seurat_obj)
p1 <- plot_cluster_proportion(seurat_obj, group_by = "groups")
# ✅ 能用

# Step 2: 标注细胞
Idents(seurat_obj) <- seurat_obj$cell_type

# Step 3: 想看细胞类型比例
p2 <- plot_cluster_proportion(seurat_obj, group_by = "groups")
# ❌ 还是显示聚类编号！

# Step 4: 你只能手动修改代码...
# 或者放弃使用这个函数 😢
```

### ✅ 升级版流程（丝滑）
```r
# Step 1: 聚类
seurat_obj <- FindClusters(seurat_obj)
p1 <- plot_cluster_proportion(seurat_obj)
# ✅ 自动检测一切

# Step 2: 标注细胞
Idents(seurat_obj) <- seurat_obj$cell_type

# Step 3: 想看细胞类型比例
p2 <- plot_cluster_proportion(seurat_obj)
# ✅ 自动切换到细胞类型！

# Step 4: 想看特定细胞类型
p3 <- plot_cluster_proportion(seurat_obj,
                              clusters = c("Microglia", "Astrocytes"))
# ✅ 完美！

# Step 5: 切换到另一种分类
p4 <- plot_cluster_proportion(seurat_obj, 
                              cell_identity = "broad_cell_class")
# ✅ 灵活切换！
```

---

## 场景7: 参数对比总结

### 原版参数设置
```r
plot_cluster_proportion(
  seurat_obj,
  group_by = "groups",           # ❌ 必须指定
  replicate_by = "orig.ident",   # ❌ 必须指定
  # cell_identity - 不存在      # ❌ 无此功能
  # facet_label_prefix - 不存在 # ❌ 总是 "Cluster"
  clusters = c(0, 1, 2),         # ✅ 但只能用数字
  colors = c("red", "blue"),
  detect_outliers = TRUE
)
```

### 升级版参数设置
```r
plot_cluster_proportion(
  seurat_obj,
  group_by = NULL,               # ✅ NULL时自动检测
  replicate_by = NULL,           # ✅ NULL时自动检测
  cell_identity = "auto",        # ✅ 新功能！灵活切换
  facet_label_prefix = NULL,     # ✅ 智能判断
  clusters = c("Microglia", "Astrocytes"), # ✅ 支持名字
  colors = c("red", "blue"),
  detect_outliers = TRUE
)

# 最简化
plot_cluster_proportion(seurat_obj)  # ✅ 这就够了！
```

---

## 升级建议

### 代码迁移
```r
# 原版代码
plot_cluster_proportion(seurat_obj, 
                       group_by = "groups",
                       replicate_by = "orig.ident")

# 升级后 - 方案1: 保持原样（向后兼容）
plot_cluster_proportion(seurat_obj, 
                       group_by = "groups",
                       replicate_by = "orig.ident",
                       cell_identity = "seurat_clusters")  # 明确指定

# 升级后 - 方案2: 简化（推荐）
plot_cluster_proportion(seurat_obj)  # 让函数自动处理
```

### 新项目推荐
```r
# 在新项目中，直接用最简单的方式
plot_cluster_proportion(seurat_obj, cell_identity = "auto")

# 或者完全省略所有参数
plot_cluster_proportion(seurat_obj)
```

---

## 总结：为什么要升级？

| 问题 | 原版 | 升级版 |
|------|------|--------|
| 细胞身份切换 | ❌ 不支持 | ✅ 完美支持 |
| 参数自动检测 | ❌ 必须手动 | ✅ 全自动 |
| 代码维护性 | ❌ 需频繁修改 | ✅ 一次编写多次使用 |
| 标签智能化 | ❌ 固定前缀 | ✅ 智能判断 |
| 错误提示 | ❌ 简单 | ✅ 详细指导 |
| 向后兼容 | - | ✅ 完全兼容 |

**核心优势：适应单细胞分析的动态特性！**

从聚类到注释，一个函数搞定所有阶段 🎉
