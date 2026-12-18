library(fastbaps)
library(ape)
library(ggplot2)


fasta_file <- "369.fa.min4.fasta"

# 读取 SNP alignment
sparse.data <- import_fasta_sparse_nt(fasta_file)

# 优化 prior
sparse.data <- optimise_prior(sparse.data, type = "optimise.symmetric")

# 运行 fastBAPS
baps.hc <- fast_baps(sparse.data)

# 得到最佳分群
clusters <- best_baps_partition(sparse.data, as.phylo(baps.hc))

# 输出分群结果
cluster_df <- data.frame(
  Sample = names(clusters),
  fastBAPS_cluster = as.integer(clusters)
)

write.table(
  cluster_df,
  file = "Mi.369.fastBAPS.clusters.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 简单画 cluster 数量柱状图
p <- ggplot(cluster_df, aes(x = factor(fastBAPS_cluster))) +
  geom_bar() +
  theme_bw() +
  xlab("fastBAPS cluster") +
  ylab("Number of isolates")

ggsave("Mi.368.fastBAPS.cluster_barplot.pdf", p, width = 6, height = 4)

