library(tidyverse)

# 读取 PCA 结果（无表头）
pca <- read_table(
  "Mi369.PCA.eigenvec",
  col_names = c("FID", "Sample", paste0("PC", 1:20))
)

# 读取特征值
eig <- scan("Mi369.PCA.eigenval")
var_exp <- eig / sum(eig) * 100

pca <- pca %>%
  mutate(Sample = str_remove_all(Sample, fixed("_R1.fq.gz")),
         Sample = str_remove_all(Sample, fixed(".clean")))
# 读取 metadata，并去除分组名称两端的空格
metadata <- read_tsv("metadata-369.tsv") %>%
  mutate(
    Group = str_trim(as.character(Group)),
    Lineage = str_trim(as.character(Lineage))
  )

# 按参考图设置颜色和图例顺序
clade_colors <- c(
  "L1a" = "#F1C747",
  "L1b" = "#FF0000",
  "L2a" = "#4485BD",
  "L2b" = "#4ED5C1",
  "L2c" = "#8BCD2F",
  "L2d" = "#AA45BF",
  "L2e" = "#E900D9",
  "L2f" = "#3020E8"
)

# 检查 metadata 中是否存在重复样品
if (anyDuplicated(metadata$Sample)) {
  stop("metadata 中存在重复的 Sample，请先检查。")
}

# 合并 PCA 和 metadata
pca2 <- pca %>%
  left_join(metadata, by = "Sample")

# 检查分组信息是否缺失
missing_group <- pca2 %>%
  filter(is.na(Group) | Group == "")

if (nrow(missing_group) > 0) {
  print(missing_group %>% select(Sample))
  stop("以上样品缺少 Group 信息。")
}

# 检查分组名称是否与颜色表一致
unknown_groups <- setdiff(unique(pca2$Group), names(clade_colors))

if (length(unknown_groups) > 0) {
  stop(
    "以下 Group 未设置颜色：",
    paste(unknown_groups, collapse = ", ")
  )
}

pca2 <- pca2 %>%
  mutate(Group = factor(Group, levels = names(clade_colors)))

# 仅对至少有 4 个样品的分组尝试绘制椭圆
ellipse_data <- pca2 %>%
  group_by(Group) %>%
  filter(n() >= 4) %>%
  ungroup()

# 绘图
p <- ggplot(
  pca2,
  aes(x = PC1, y = PC2, color = Group, shape = Lineage)
) +
  stat_ellipse(
    data = ellipse_data,
    aes(group = Group),
    type = "norm",
    linetype = 2,
    linewidth = 0.5,
    show.legend = FALSE
  ) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_manual(
    values = clade_colors,
    breaks = names(clade_colors),
    drop = FALSE
  ) +
  theme_classic() +
  labs(
    x = paste0("PC1 (", round(var_exp[1], 2), "%)"),
    y = paste0("PC2 (", round(var_exp[2], 2), "%)"),
    color = "Clade",
    shape = "Lineage"
  ) +
  theme(
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9)
  )

print(p)

ggsave("Mi369_PCA_Clade.pdf", p, width = 6.5, height = 5.5)
ggsave("Mi369_PCA_Clade.png", p, width = 6.5, height = 5.5, dpi = 600)
