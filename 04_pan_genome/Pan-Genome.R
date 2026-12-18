library(ggplot2)
setwd("C:/D/R/Pan-genome")
# ----------------------------
# 1. Input and output
# ----------------------------

count_file <- "MCL_Orthogroups.GeneCount.tsv"
og_file <- "MCL_Orthogroups.tsv"
unassigned_file <- "MCL_Orthogroups_UnassignedGenes.tsv"
length_file <- "protein_lengths.tsv"

outdir <- "OrthoFinder_PanCore"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

set.seed(123)
n_repeat <- 100

# ----------------------------
# 2. Read GeneCount
# ----------------------------

dat <- read.delim(
  count_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot("Orthogroup" %in% names(dat))

genomes <- setdiff(names(dat), c("Orthogroup", "Total"))

count <- as.matrix(dat[, genomes, drop = FALSE])
storage.mode(count) <- "numeric"

if (anyNA(count) || any(count < 0)) {
  stop("GeneCount contains invalid or missing counts.")
}

rownames(count) <- dat$Orthogroup

if (anyDuplicated(rownames(count))) {
  stop("Duplicate Orthogroup IDs in GeneCount.")
}

N <- ncol(count)

cat("Number of genomes:", N, "\n")
cat("Orthogroups in GeneCount:", nrow(count), "\n")

# ----------------------------
# 3. Read UnassignedGenes
# ----------------------------

unassigned <- read.delim(
  unassigned_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

stopifnot("Orthogroup" %in% names(unassigned))

if (!setequal(genomes, setdiff(
  names(unassigned), "Orthogroup"))) {
  stop("Genome names differ between input files.")
}

if (anyDuplicated(unassigned$Orthogroup)) {
  stop("Duplicate IDs in UnassignedGenes.")
}

# Count genes in a cell; handles comma-separated IDs
count_genes <- function(x) {
  vapply(x, function(z) {
    if (is.na(z) || !nzchar(trimws(z))) return(0L)
    length(strsplit(z, ",", fixed = TRUE)[[1]])
  }, integer(1))
}

u_count <- sapply(
  unassigned[, genomes, drop = FALSE],
  count_genes
)

u_count <- as.matrix(u_count)
rownames(u_count) <- unassigned$Orthogroup
colnames(u_count) <- genomes

# Validate singleton rows
if (any(rowSums(u_count) != 1)) {
  stop("Some unassigned rows are not single-gene records.")
}

# Check overlapping OG IDs
overlap <- intersect(rownames(count), rownames(u_count))

cat("Overlapping OG IDs:", length(overlap), "\n")

if (length(overlap) > 0) {
  if (!all(count[overlap, , drop = FALSE] ==
           u_count[overlap, , drop = FALSE])) {
    stop("Overlapping OG IDs have inconsistent gene counts.")
  }
}

# Only append unassigned OGs not already present
new_ids <- setdiff(rownames(u_count), rownames(count))

if (length(new_ids) > 0) {
  count <- rbind(
    count,
    u_count[new_ids, , drop = FALSE]
  )
}

cat("Total OGs including singletons:", nrow(count), "\n")

# ----------------------------
# 4. Classification
# ----------------------------

frequency <- rowSums(count > 0)

category <- ifelse(
  frequency == N, "Core",
  ifelse(frequency == 1, "Unique", "Accessory")
)

names(category) <- rownames(count)

cat("\nCategory summary:\n")
print(table(category))

summary_table <- data.frame(
  Category = c("Core", "Accessory", "Unique"),
  Orthogroups = c(
    sum(category == "Core"),
    sum(category == "Accessory"),
    sum(category == "Unique")
  )
)

write.table(
  summary_table,
  file.path(outdir, "category_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  data.frame(
    Orthogroup = rownames(count),
    Frequency = frequency,
    Category = unname(category)
  ),
  file.path(outdir, "orthogroup_categories.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ============================================================
# Figure b: Orthogroup frequency
# ============================================================

plot_b <- data.frame(
  Genomes = seq_len(N),
  Orthogroups = tabulate(frequency, nbins = N)
)

p_b <- ggplot(plot_b, aes(Genomes, Orthogroups)) +
  geom_col(fill = "#6279AC", width = 0.82) +
  scale_x_continuous(breaks = seq_len(N)) +
  labs(
    x = "Number of genomes",
    y = "Orthogroups"
  ) +
  theme_classic(base_size = 13)

print(p_b)

ggsave(
  file.path(outdir, "Fig_b.pdf"),
  p_b, width = 7, height = 4
)

write.table(
  plot_b,
  file.path(outdir, "Fig_b_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ============================================================
# Figure c: Gene composition
# ============================================================

result <- do.call(rbind, lapply(seq_len(N), function(i) {
  
  gene_count <- count[, i]
  
  data.frame(
    Genome = genomes[i],
    Category = c("Core", "Accessory", "Unique"),
    Genes = c(
      sum(gene_count[category == "Core"]),
      sum(gene_count[category == "Accessory"]),
      sum(gene_count[category == "Unique"])
    )
  )
}))

totals <- ave(result$Genes, result$Genome, FUN = sum)

result$Ratio <- ifelse(
  totals > 0, result$Genes / totals, NA_real_
)

result$Genome <- factor(
  result$Genome, levels = genomes
)

# ggplot stacks the first factor level on top
result$Category <- factor(
  result$Category,
  levels = c("Core", "Unique", "Accessory")
)

p_c <- ggplot(
  result,
  aes(x = Genome, y = Ratio, fill = Category)
) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = c(
    "Core" = "#6279AC",
    "Unique" = "#C4C58C",
    "Accessory" = "#F2CBD0"
  )) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    expand = c(0, 0)
  ) +
  labs(x = NULL, y = "Ratio", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 55, hjust = 1
    )
  )

print(p_c)

ggsave(
  file.path(outdir, "Fig_c.pdf"),
  p_c, width = 8, height = 4
)

write.table(
  result,
  file.path(outdir, "Fig_c_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ============================================================
# Figure d: Protein length
# ============================================================

if (file.exists(length_file) && file.exists(og_file)) {
  
  og <- read.delim(
    og_file,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
  
  # Include unassigned singleton rows if absent
  extra <- unassigned[
    !unassigned$Orthogroup %in% og$Orthogroup,
    names(og), drop = FALSE
  ]
  
  og <- rbind(og, extra)
  
  records <- list()
  k <- 0
  
  for (i in seq_len(nrow(og))) {
    
    ogid <- og$Orthogroup[i]
    
    if (!ogid %in% names(category)) next
    
    for (genome in genomes) {
      
      x <- og[[genome]][i]
      
      if (is.na(x) || !nzchar(trimws(x))) next
      
      genes <- trimws(
        strsplit(x, ",", fixed = TRUE)[[1]]
      )
      
      for (gene in genes) {
        k <- k + 1
        records[[k]] <- data.frame(
          Genome = genome,
          Gene = gene,
          Category = unname(category[ogid])
        )
      }
    }
  }
  
  gene_map <- do.call(rbind, records)
  
  lengths <- read.delim(
    length_file,
    header = FALSE,
    sep = "\t",
    col.names = c("Gene", "Length"),
    stringsAsFactors = FALSE
  )
  
  # Global gene IDs must be unique for this mapping
  if (anyDuplicated(lengths$Gene)) {
    stop(
      "Duplicate protein IDs detected. ",
      "Use genome-specific IDs or a Genome+Gene length table."
    )
  }
  
  plot_d <- merge(
    gene_map, lengths,
    by = "Gene"
  )
  
  plot_d <- plot_d[
    !is.na(plot_d$Length) & plot_d$Length > 0,
  ]
  
  plot_d$Category <- factor(
    plot_d$Category,
    levels = c("Core", "Accessory", "Unique")
  )
  
  p_d <- ggplot(
    plot_d,
    aes(Category, Length, fill = Category)
  ) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.65
    ) +
    coord_cartesian(ylim = c(0, 1500)) +
    scale_fill_manual(values = c(
      Core = "#6279AC",
      Accessory = "#91A3C7",
      Unique = "#B7C2D8"
    )) +
    labs(x = NULL, y = "Protein length (aa)") +
    theme_classic(base_size = 13) +
    theme(legend.position = "none")
  
  print(p_d)
  
  ggsave(
    file.path(outdir, "Fig_d.pdf"),
    p_d, width = 5, height = 4
  )
  
  write.table(
    plot_d,
    file.path(outdir, "Fig_d_data.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
} else {
  message("Protein length file unavailable: skipping Figure d.")
}

# ============================================================
# Figure e: Pan/Core accumulation
# ============================================================

presence <- count > 0

accum <- vector("list", N * n_repeat)
k <- 0

for (n in seq_len(N)) {
  
  reps <- if (n == N) 1 else n_repeat
  
  for (rep in seq_len(reps)) {
    
    selected <- sample.int(N, n)
    
    sub <- presence[, selected, drop = FALSE]
    
    pan <- sum(rowSums(sub) > 0)
    core <- sum(rowSums(sub) == n)
    
    k <- k + 1
    
    accum[[k]] <- data.frame(
      Genomes = n,
      Repeat = rep,
      Pan = pan,
      Core = core
    )
  }
}

accum <- do.call(rbind, accum[seq_len(k)])

plot_e <- rbind(
  data.frame(
    Genomes = accum$Genomes,
    Count = accum$Pan,
    Type = "Pan"
  ),
  data.frame(
    Genomes = accum$Genomes,
    Count = accum$Core,
    Type = "Core"
  )
)

means <- aggregate(
  Count ~ Genomes + Type,
  data = plot_e,
  FUN = mean
)

p_e <- ggplot(
  plot_e,
  aes(x = Genomes, y = Count, color = Type, fill = Type)
) +
  # Filled boxplots
  geom_boxplot(
    aes(group = interaction(Type, Genomes)),
    width = 0.45,
    linewidth = 0.6,
    alpha = 0.65,
    outlier.shape = NA,
    staplewidth = 0.5
  ) +
  # Smooth curves
  geom_smooth(
    data = means,
    aes(group = Type),
    method = "loess",
    formula = y ~ x,
    span = 0.9,
    se = FALSE,
    linewidth = 1.3
  ) +
  scale_color_manual(values = c(
    Pan = "#6279AC",
    Core = "#D7A0A8"
  )) +
  scale_fill_manual(values = c(
    Pan = "#6279AC",
    Core = "#D7A0A8"
  )) +
  scale_x_continuous(breaks = seq_len(N)) +
  labs(
    x = "Number of genomes",
    y = "Number of orthogroups",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.6),
    legend.position = "right"
  )


print(p_e)

ggsave(
  file.path(outdir, "Fig_e.pdf"),
  p_e, width = 7, height = 5
)

write.table(
  accum,
  file.path(outdir, "Fig_e_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("\nAnalysis completed.\n")
cat("Results:", normalizePath(outdir), "\n")
