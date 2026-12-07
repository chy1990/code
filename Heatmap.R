library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(data.table)

## ============================================================
## 1. 读取数据
## ============================================================
data <- readRDS("datanormal.RDS")          # 表达矩阵：行=基因/位置，列=样本

markers <- read.csv("marker_A.annotation.csv")   # 含 SYMBOL, seqnames, start, end

info <- read.table("Training1.list", fill = TRUE, header = TRUE)  # 样本信息
response.list <- info

## ============================================================
## 2. 构建 marker 位置标签（与 data 行名对齐）
## ============================================================
genes <- markers %>% pull(SYMBOL)

markers_pos <- markers %>%
  unite(position, seqnames, start, end, sep = "_") %>%
  pull(position)

## 如果 data 的行名就是 position，则用 markers_pos 取子集；
## 如果 data 行名是 SYMBOL，则改用 genes。这里两者都给出，按实际切换。
pdata <- data[markers_pos, , drop = FALSE]
rownames(pdata) <- genes

## ============================================================
## 3. 只保留 info 中出现的样本，并让列顺序与 info 一致
## ============================================================
keep <- colnames(pdata) %in% response.list$name
pdata <- pdata[, keep, drop = FALSE]

## 让 pdata 的列顺序与 response.list 完全一致
response.list <- response.list[response.list$name %in% colnames(pdata), ]
pdata <- pdata[, response.list$name, drop = FALSE]

## ============================================================
## 4. 构建列注释（age 做分箱，避免颜色映射报错）
## ============================================================
annotation_col <- data.frame(
  type  = factor(response.list$type,
                 levels = c("Healthy","Parkinson")),
  sex   = factor(response.list$sex, levels = c("F", "M")),
  age   = cut(response.list$age,
              breaks = c(0, 40, 60, 80, 200),
              right  = FALSE,
              labels = c("20-40", "41-60", "61-80", ">80")),
  row.names = response.list$name
)

## 颜色定义
ann_colors <- list(
  type  = c(`Healthy` = "#669966", `Parkinson` = "#F08080"),
  sex   = c(`F` = "#99CCCC", `M` = "#BBA2D7"),
  age   = c(`20-40` = "#D3D3D3", `41-60` = "#A9A9A9",
            `61-80` = "#696969", `>80`  = "#000000")
)

## ============================================================
## 5. 按 type 排序：Normal -> Prediabetes -> Diabetes
## ============================================================
ord <- order(annotation_col$type)
pdata          <- pdata[, ord, drop = FALSE]
annotation_col <- annotation_col[ord, , drop = FALSE]

## ============================================================
## 6. 行标准化（Z-score），并检查分布
## ============================================================
pdata_scaled <- t(scale(t(as.matrix(pdata))))

## 若全为 NA（某些基因方差为 0），替换为 0
pdata_scaled[is.na(pdata_scaled)] <- 0

## 看一下分布，判断是否全蓝
cat("pdata_scaled 分位数：\n")
print(quantile(pdata_scaled, probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1)))

## ============================================================
## 7. 颜色映射：基于分位数，避免"全蓝"
## ============================================================
qs <- quantile(pdata_scaled, probs = c(0.01, 0.5, 0.99), na.rm = TRUE)
## 若上下界相同（极端情况），强制拉开
if (qs[1] == qs[3]) {
  qs <- c(qs[1] - 1, qs[2], qs[3] + 1)
}
col_fun <- colorRamp2(qs, c("#2496B6", "white", "#E16522"))

## ============================================================
## 8. 顶部注释
## ============================================================
ha <- HeatmapAnnotation(
  type  = annotation_col$type,
  sex   = annotation_col$sex,
  age   = annotation_col$age,
  group = annotation_col$group,
  col   = ann_colors,
  show_legend = TRUE
)

## ============================================================
## 9. 绘制热图：按 type 分块，组内聚类，组间分离
## ============================================================
ht <- Heatmap(
  pdata_scaled,
  name = "expression",
  col  = col_fun,
  top_annotation = ha,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  cluster_column_slices = FALSE,     # 关键：每个 type 内部聚类，组间不混合
  column_split = annotation_col$type, # 按 type 切成三块
  column_title_gp = gpar(fontsize = 10),
  row_title = NULL,
  clustering_method_rows = "ward.D",
  clustering_method_columns = "ward.D",
  row_dend_side = "left",
  column_dend_side = "top",
  border = TRUE,
  use_raster = FALSE
)

## ============================================================
## 10. 输出 PDF
## ============================================================
pdf("A.heatmap.pdf", height = 5, width = 9)
draw(ht, merge_legend = TRUE)
dev.off()
