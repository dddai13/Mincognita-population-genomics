library(ggplot2)

setwd("C:/Document-Siddiquelab/R/ggplot2")

# Load mitochondrial SNP differences
df <- read.table(
  "MIT_SNP.plot",
  header = FALSE,
  sep = "\t",
  col.names = c(
    "Sample1",
    "Sample2",
    "SNP_differences",
    "Comparison"
  )
)

# Set group order
df$Comparison <- factor(
  df$Comparison,
  levels = c("L1_vs_L1", "L2_vs_L2", "L1_vs_L2")
)

# Automatically calculate pair numbers
n <- table(df$Comparison)

print(n)

labels <- paste0(
  c("L1 vs L1", "L2 vs L2", "L1 vs L2"),
  "\n(n=",
  format(as.numeric(n), big.mark = ",", trim = TRUE),
  ")"
)

# Boxplot
p <- ggplot(
  df,
  aes(x = Comparison, y = SNP_differences)
) +
  stat_boxplot(
    geom = "errorbar",
    width = 0.28,
    linewidth = 0.8,
    coef = 1.5
  ) +
  geom_boxplot(
    width = 0.65,
    fill = "#6B7DA6",
    color = "#333333",
    linewidth = 0.8,
    outlier.shape = NA,
    coef = 1.5
  ) +
  scale_x_discrete(labels = labels) +
  scale_y_continuous(
    breaks = seq(0, 30, 5),
    expand = expansion(mult = c(0, 0.05))
  ) +
  coord_cartesian(ylim = c(0, 10)) +
  labs(
    title = "Mitochondrial genome",
    x = NULL,
    y = "Pairwise SNP differences"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 14,
      face = "plain"
    ),
    axis.text.x = element_text(
      size = 12,
      color = "black",
      lineheight = 1.1
    ),
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    axis.title.y = element_text(size = 14),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    axis.ticks.length = grid::unit(0.15, "cm"),
    axis.line.x = element_blank()
  )

p

# Save figures
ggsave(
  "Mitochondrial_SNP_boxplot.pdf",
  p,
  width = 4.8,
  height = 3.6
)

ggsave(
  "Mitochondrial_SNP_boxplot.png",
  p,
  width = 4.8,
  height = 3.6,
  dpi = 600
)
