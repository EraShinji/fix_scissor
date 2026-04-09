test_that("Scissor 核心功能与输出格式验证", {
  library(Seurat)
  library(tidyverse)
  bulk_expr <- read_rds("./data/crc_bulk.rds") %>%
    as.matrix()
  bulk_surv <- read_rds("./data/crc_survival.rds")
  sce <- read_rds("./data/sce.rds")
  sce <- FindNeighbors(RunPCA(sce))
  Scissor(
    bulk_dataset = bulk_expr,
    sc_dataset = sce,
    phenotype = bulk_surv,
    family = "cox"
  )


  # 1. 执行函数
  result <- Scissor(
    bulk_dataset = bulk_expr,
    sc_dataset = sce,
    phenotype = bulk_surv,
    family = "cox",
    alpha = 0.05
  )

  # 2. 验证返回对象类型
  expect_type(result, "list")
  expect_s3_class(sce, "Seurat")

  # 3. 验证关键输出字段
  # Scissor 通常返回包含 Scissor_pos, Scissor_neg 等索引的列表
  expect_true(any(grepl("Scissor", names(result))))
  expect_true("para" %in% names(result))

  # 4. 验证结果的一致性
  # 确保识别出的细胞索引在单细胞对象的范围内
  all_cells <- colnames(sce)
  if(length(result$Scissor_pos) > 0){
    expect_true(all(result$Scissor_pos %in% all_cells))
  }
})
