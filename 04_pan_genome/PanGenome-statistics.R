setwd("C:/D/R/Pan-genome")

count_file <- "MCL_Orthogroups.GeneCount.tsv"
unassigned_file <- "MCL_Orthogroups_UnassignedGenes.tsv"

outdir <- "OrthoFinder_statistics"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 1. Read orthogroup gene counts
# ------------------------------------------------------------

dat <- read.delim(
  count_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot("Orthogroup" %in% names(dat))

genomes <- setdiff(names(dat), c("Orthogroup", "Total"))

if (length(genomes) < 2) {
  stop("至少需要两个基因组")
}

count <- as.matrix(dat[, genomes, drop = FALSE])
storage.mode(count) <- "numeric"
rownames(count) <- dat$Orthogroup

if (anyNA(count) || any(count < 0) ||
    any(count != floor(count))) {
  stop("GeneCount 中存在缺失、负数或非整数计数")
}

if (anyDuplicated(rownames(count))) {
  stop("GeneCount 中存在重复的 Orthogroup ID")
}

if (any(rowSums(count) == 0)) {
  stop("存在所有基因组计数均为0的 orthogroup")
}

N <- ncol(count)
original_og_number <- nrow(count)

# ------------------------------------------------------------
# 2.Read ungrouped genes
# ------------------------------------------------------------

unassigned <- read.delim(
  unassigned_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

stopifnot("Orthogroup" %in% names(unassigned))

if (!setequal(
  genomes,
  setdiff(names(unassigned), "Orthogroup")
)) {
  stop("两个输入文件的基因组名称不一致")
}

if (anyDuplicated(unassigned$Orthogroup)) {
  stop("UnassignedGenes 中存在重复ID")
}

count_genes <- function(x) {
  vapply(x, function(z) {
    if (is.na(z) || !nzchar(trimws(z))) {
      return(0L)
    }
    
    ids <- trimws(strsplit(z, ",", fixed = TRUE)[[1]])
    as.integer(sum(nzchar(ids)))
  }, integer(1))
}

u_count <- matrix(
  0,
  nrow = nrow(unassigned),
  ncol = N,
  dimnames = list(unassigned$Orthogroup, genomes)
)

for (g in genomes) {
  u_count[, g] <- count_genes(unassigned[[g]])
}

if (any(rowSums(u_count) != 1)) {
  stop("部分 unassigned 记录不是单基因 singleton")
}

overlap <- intersect(rownames(count), rownames(u_count))

if (length(overlap) > 0) {
  if (!all(
    count[overlap, , drop = FALSE] ==
    u_count[overlap, , drop = FALSE]
  )) {
    stop("两个文件存在相同ID，但对应计数不一致")
  }
}

new_ids <- setdiff(rownames(u_count), rownames(count))

if (length(new_ids) > 0) {
  count <- rbind(
    count,
    u_count[new_ids, , drop = FALSE]
  )
}

# ------------------------------------------------------------
# 3.Classification
# ------------------------------------------------------------

frequency <- rowSums(count > 0)

category <- ifelse(
  frequency == N,
  "Core",
  ifelse(frequency == 1, "Unique", "Accessory")
)

names(category) <- rownames(count)

categories <- c("Core", "Accessory", "Unique")

family_summary <- data.frame(
  Category = categories,
  Families = vapply(
    categories,
    function(x) sum(category == x),
    integer(1)
  )
)

family_summary$Percent <- (
  family_summary$Families / nrow(count) * 100
)

# ------------------------------------------------------------
# 4.Gene composition of each genome
# ------------------------------------------------------------

gene_summary <- data.frame(
  Genome = genomes,
  Total_genes = as.numeric(colSums(count)),
  stringsAsFactors = FALSE
)

for (x in categories) {
  gene_summary[[paste0(x, "_genes")]] <- as.numeric(
    colSums(count[category == x, , drop = FALSE])
  )
  
  gene_summary[[paste0(x, "_percent")]] <- (
    gene_summary[[paste0(x, "_genes")]] /
      gene_summary$Total_genes * 100
  )
}

if (any(gene_summary$Total_genes == 0)) {
  stop("存在总基因数为0的基因组")
}

range_summary <- do.call(
  rbind,
  lapply(categories, function(x) {
    values <- gene_summary[[paste0(x, "_percent")]]
    
    data.frame(
      Category = x,
      Min_percent = min(values),
      Max_percent = max(values),
      Min_genome = paste(
        gene_summary$Genome[values == min(values)],
        collapse = ", "
      ),
      Max_genome = paste(
        gene_summary$Genome[values == max(values)],
        collapse = ", "
      )
    )
  })
)

overall_summary <- data.frame(
  Metric = c(
    "Number_of_genomes",
    "Total_genes",
    "Original_MCL_orthogroups",
    "Unassigned_genes",
    "Newly_added_singleton_families",
    "Total_families_including_singletons"
  ),
  Value = c(
    N,
    sum(count),
    original_og_number,
    sum(u_count),
    length(new_ids),
    nrow(count)
  )
)

# ------------------------------------------------------------
# 5.
# ------------------------------------------------------------

cat("\n========== 总体统计 ==========\n")
print(overall_summary, row.names = FALSE)

cat("\n========== 基因组名称 ==========\n")
print(genomes)

cat("\n========== 家族数量及百分比 ==========\n")
family_display <- family_summary
family_display$Percent <- round(family_display$Percent, 2)
print(family_display, row.names = FALSE)

cat("\n========== 各基因组基因组成 ==========\n")
gene_display <- gene_summary
percent_cols <- grep("_percent$", names(gene_display))
gene_display[percent_cols] <- lapply(
  gene_display[percent_cols],
  round,
  digits = 2
)
print(gene_display, row.names = FALSE)

cat("\n========== 各类基因百分比范围 ==========\n")
for (i in seq_len(nrow(range_summary))) {
  cat(sprintf(
    "%s: %.2f–%.2f%%\n",
    range_summary$Category[i],
    range_summary$Min_percent[i],
    range_summary$Max_percent[i]
  ))
}

