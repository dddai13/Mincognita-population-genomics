library(tidyverse)
library(ape)
library(patchwork)

# =========================
# 参数
# =========================
K_values <- 2:9
K_ref <- 9

tree_file <- "Mi369_only.pruned.tree.nwk"
sample_order_file <- "sample_order.txt"
metadata_file <- "metadata-369.tsv"
q_prefix <- "Mi.admixture.pruned"

#suffix_pattern <- "_R1\\.fq\\.gz$"
suffix_pattern <- "(_R1\\.fq\\.gz|\\.clean)$"

# =========================
# 颜色：以 K=9 为参考
# =========================
admix_cols <- c(
  Ref1 = "#F8766D",
  Ref2 = "#D89000",
  Ref3 = "#A3A500",
  Ref4 = "#00BA38",
  Ref5 = "#00BFC4",
  Ref6 = "#00A9FF",
  Ref7 = "#619CFF",
  Ref8 = "#C77CFF",
  Ref9 = "#F564E3"
)

# =========================
# 1. 读取 tree
# =========================
tree <- read.tree(tree_file)

tree_order <- tree$tip.label %>%
  gsub(suffix_pattern, "", .)

# =========================
# 2. 读取 sample_order
# =========================
samples <- read_table(
  sample_order_file,
  col_names = "Sample",
  show_col_types = FALSE
) %>%
  mutate(Sample = gsub(suffix_pattern, "", Sample))

# =========================
# 3. 读取 metadata
# =========================
metadata <- read_tsv(metadata_file, show_col_types = FALSE) %>%
  mutate(
    Sample = gsub(suffix_pattern, "", Sample),
    Lineage = as.factor(Lineage),
    Group = as.factor(Group),
    fastBAPS = as.factor(fastBAPS),
    Country = as.factor(Country)
  )

# =========================
# 4. 读取 Q 并按 tree 排序
# =========================
read_q_by_tree <- function(K) {
  
  q_file <- paste0(q_prefix, ".", K, ".Q")
  
  q <- read_table(
    q_file,
    col_names = paste0("Ancestry", 1:K),
    show_col_types = FALSE
  )
  
  q$Sample <- samples$Sample
  
  q_meta <- q %>%
    left_join(metadata, by = "Sample")
  
  missing_metadata <- q_meta %>%
    filter(is.na(Group) | is.na(Lineage) | is.na(fastBAPS)) %>%
    select(Sample)
  
  if (nrow(missing_metadata) > 0) {
    print(missing_metadata)
    stop(paste0("Some samples are missing metadata for K=", K))
  }
  
  q_sorted <- q_meta %>%
    filter(Sample %in% tree_order) %>%
    mutate(Sample = factor(Sample, levels = tree_order)) %>%
    arrange(Sample)
  
  return(q_sorted)
}

# =========================
# 5. K=9 参考矩阵
# =========================
q_ref <- read_q_by_tree(K_ref)

ref_mat <- q_ref %>%
  select(starts_with("Ancestry")) %>%
  as.matrix()

colnames(ref_mat) <- paste0("Ref", 1:K_ref)

# =========================
# 6. 匹配 K components 到 K=9 components
# =========================
get_component_match <- function(q_sorted, K) {
  
  q_mat <- q_sorted %>%
    select(starts_with("Ancestry")) %>%
    as.matrix()
  
  colnames(q_mat) <- paste0("Ancestry", 1:K)
  
  cor_mat <- cor(q_mat, ref_mat, use = "pairwise.complete.obs")
  
  cor_df <- as.data.frame(as.table(cor_mat))
  colnames(cor_df) <- c("Ancestry", "Ref", "Correlation")
  
  cor_df <- cor_df %>%
    arrange(desc(Correlation))
  
  match_df <- tibble(
    Ancestry = character(),
    Ref = character(),
    Correlation = numeric()
  )
  
  used_ancestry <- c()
  used_ref <- c()
  
  for (i in 1:nrow(cor_df)) {
    a <- as.character(cor_df$Ancestry[i])
    r <- as.character(cor_df$Ref[i])
    
    if (!(a %in% used_ancestry) && !(r %in% used_ref)) {
      match_df <- bind_rows(
        match_df,
        tibble(
          Ancestry = a,
          Ref = r,
          Correlation = cor_df$Correlation[i]
        )
      )
      
      used_ancestry <- c(used_ancestry, a)
      used_ref <- c(used_ref, r)
    }
    
    if (length(used_ancestry) == K) break
  }
  
  return(match_df)
}

# =========================
# 7. metadata annotation bars
# =========================
q_for_anno <- read_q_by_tree(K_ref)

anno <- q_for_anno %>%
  select(Sample, Lineage, Group, fastBAPS, Country) %>%
  pivot_longer(
    cols = c(Lineage, Group, fastBAPS, Country),
    names_to = "Annotation",
    values_to = "Value"
  )

p_anno <- ggplot(anno, aes(x = Sample, y = Annotation, fill = Value)) +
  geom_tile() +
  theme_classic() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_text(size = 9),
    legend.position = "right",
    plot.margin = margin(1, 2, 1, 2)
  )

# =========================
# 8. 画单个 K
# =========================
plot_one_K <- function(K) {
  
  q_sorted <- read_q_by_tree(K)
  
  match_df <- get_component_match(q_sorted, K)
  
  q_long <- q_sorted %>%
    pivot_longer(
      cols = starts_with("Ancestry"),
      names_to = "Ancestry",
      values_to = "Proportion"
    ) %>%
    left_join(match_df, by = "Ancestry") %>%
    mutate(
      Ref = factor(Ref, levels = names(admix_cols))
    )
  
  ggplot(q_long, aes(x = Sample, y = Proportion, fill = Ref)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(
      values = admix_cols,
      drop = FALSE,
      name = "Ancestry"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.text.y = element_text(size = 8),
      axis.title.y = element_text(size = 9),
      legend.position = "right",
      plot.margin = margin(1, 2, 1, 2)
    ) +
    ylab(paste0("K = ", K))
}

# =========================
# 9. K=2 到 K=9
# =========================
admix_plots <- lapply(K_values, plot_one_K)

final_plot <- p_anno / wrap_plots(admix_plots, ncol = 1) +
  plot_layout(heights = c(1.2, 8), guides = "collect")

# =========================
# 10. 输出
# =========================
ggsave(
  "ADMIXTURE_K2_to_K9_tree_order_metadata_color_matched.pdf",
  final_plot,
  width = 16,
  height = 13
)

ggsave(
  "ADMIXTURE_K2_to_K9_tree_order_metadata_color_matched.png",
  final_plot,
  width = 16,
  height = 13,
  dpi = 600
)

