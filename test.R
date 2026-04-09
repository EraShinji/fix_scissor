library(Seurat)
library(tidyverse)
bulk_expr <- read_rds("./data/crc_bulk.rds") %>%
  as.matrix()
bulk_surv <- read_rds("./data/crc_survival.rds")
sce <- FindNeighbors(RunPCA(sce))
Scissor(
  bulk_dataset = bulk_expr,
  sc_dataset = sce,
  phenotype = bulk_surv,
  family = "cox"
)
