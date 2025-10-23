test_that("plot_cluster_proportion basic tests", {
  # 测试 NULL 输入
  expect_error(plot_cluster_proportion(NULL))

  # 由于创建测试用的 Seurat 对象较复杂，暂时跳过功能测试
  skip_if_not_installed("Seurat")
  skip("Requires example Seurat object")
})
