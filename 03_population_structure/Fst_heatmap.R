library(tidyverse)
library(pheatmap)

# 1. 读取 pairwise Fst 结果
fst <- read.table(
  "pairwise_Fst.tsv",
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
)

colnames(fst) <- c("Pair", "Fst")

# 2. 拆分 group 名
fst <- fst %>%
  separate(Pair, into = c("Group1", "Group2"), sep = "_vs_")

# 3. 设置 group 顺序
group_order <- c("L1", "L1a", "L2a", "L2b", "L2c", "L2d", "L2e", "L2f")

# 4. 构建 Fst 矩阵
mat <- matrix(
  NA,
  nrow = length(group_order),
  ncol = length(group_order),
  dimnames = list(group_order, group_order)
)

for (i in 1:nrow(fst)) {
  g1 <- fst$Group1[i]
  g2 <- fst$Group2[i]
  value <- fst$Fst[i]
  
  mat[g1, g2] <- value
  mat[g2, g1] <- value
}

diag(mat) <- 0

# 5. 检查矩阵
print(round(mat, 3))

# 6. 输出 PDF
pdf("Mi_pairwise_Fst_heatmap2.pdf", width = 6.5, height = 6)

pheatmap(
  mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 12,
  fontsize_number = 9,
  border_color = "white",
  main = "Pairwise Fst among Mi genetic groups",
  color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100)
)

dev.off()

# 7. 输出高分辨率 PNG
png("Mi_pairwise_Fst_heatmap.png", width = 2400, height = 2200, res = 300)

pheatmap(
  mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 12,
  fontsize_number = 9,
  border_color = "white",
  main = "Pairwise Fst among Mi genetic groups",
  color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100)
)

dev.off()

