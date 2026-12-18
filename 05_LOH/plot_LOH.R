library(ggplot2)
library(dplyr)

# 1. Input directory
setwd("C:/path_to/R/LOH")

files <- list.files(
  input_dir,
  pattern = "\\.Mhlist$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No .Mhlist files found")
}

# 2. Read the six-column data for each isolate
dat <- bind_rows(lapply(files, function(f) {
  
  if (file.info(f)$size == 0) return(NULL)
  
  x <- read.table(
    f,
    header = FALSE,
    sep = "",
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )
  
  if (ncol(x) != 6) {
    stop("Expected six columns in file: ", f)
  }
  
  names(x) <- c(
    "Mi_gene", "chr", "start", "end",
    "ref_gene", "other_Mi_gene"
  )
  
  x$isolate <- sub("\\.Mhlist$", "", basename(f))
  x
}))

if (nrow(dat) == 0) {
  stop("All input files are empty")
}

# 3. Plot each reference gene once per chromosome within each isolate
dat <- dat %>%
  distinct(isolate, chr, ref_gene, .keep_all = TRUE) %>%
  mutate(
    position_Mb = (start + end) / 2 / 1e6
  )

# 4. Isolate order from top to bottom in the plot
# Add, remove, or reorder isolates manually. Names must match the filename prefixes.
isolate_order <- c(
  "LuQ", "JianSF", "ZMD", "RongC", "LiC",
  "QuanZ", "DongA", "BaiM", "HuaiN", "DongZG", "VW6", "Morelos", "JuD",
  "WuH", "QingZHG", "HeK", "TongZ", "ZJBZ", "ZYHS"
)

# 5. Chromosome order, showing all 17 chromosomes by default
# Names must match the chromosome names in the second column of the input files.
# Order chromosomes from 01 to 17.
chr_order <- sprintf("Mh_Chr%02d", 1:17)

plot_dat <- dat %>%
  filter(chr %in% chr_order) %>%
  mutate(
    chr = factor(chr, levels = chr_order),
    isolate = factor(isolate, levels = rev(isolate_order))
  ) %>%
  arrange(isolate, chr, start)

# Create the plot
p <- ggplot(
  plot_dat,
  aes(x = position_Mb, y = isolate)
) +
  geom_point(
    size = 0.55,
    alpha = 0.8,
    colour = "black"
  ) +
  facet_wrap(
    vars(chr),
    ncol = 9,             # Nine chromosomes in the first row and eight in the second
    scales = "fixed",
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = seq(0, 5, by = 1),
    minor_breaks = seq(0, 5, by = 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.4)
  ) +
  coord_cartesian(xlim = c(0, 5)) +
  labs(
    x = "Chromosomes (Mb)",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(
      fill = "white",
      colour = "grey40"
    ),
    strip.text = element_text(
      size = 10,
      margin = margin(t = 3, b = 3)
    ),
    panel.border = element_rect(
      colour = "grey40",
      fill = NA
    ),
    panel.grid.major = element_line(
      colour = "grey90",
      linewidth = 0.3
    ),
    panel.grid.minor.x = element_line(
      colour = "grey95",
      linewidth = 0.2
    ),
    panel.grid.minor.y = element_blank(),
    
    # Spacing between chromosome panels
    panel.spacing.x = grid::unit(0.12, "cm"),
    panel.spacing.y = grid::unit(0.12, "cm"),
    
    axis.text.y = element_text(size = 8, colour = "black"),
    axis.text.x = element_text(size = 8, colour = "black"),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = 11),
    plot.margin = margin(5, 5, 5, 5)
  )

print(p)

# Increase the width to make each chromosome panel wider.
# Decrease the height to reduce the vertical spacing between isolates.
ggsave(
  "collapsed_genes_distribution.pdf",
  plot = p,
  width = 9,
  height = 5.5,
  units = "in"
)

ggsave(
  "collapsed_genes_distribution.png",
  plot = p,
  width = 9,
  height = 5.5,
  units = "in",
  dpi = 600
)
