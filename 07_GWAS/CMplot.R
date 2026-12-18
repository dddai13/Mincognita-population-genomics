library(CMplot)

setwd("C:/path_to/R/GWAS/Lufuda")

# -------- parameters --------
gwas_file <- "Lufuda_GWAS.assoc.txt"
out_prefix <- "LC50_GWAS_CMplot"

# -------- read GEMMA result --------
gwas <- read.table(gwas_file, header = TRUE, stringsAsFactors = FALSE)

# -------- check required columns --------
required_cols <- c("rs", "chr", "ps", "p_wald")
missing_cols <- setdiff(required_cols, colnames(gwas))

if (length(missing_cols) > 0) {
  stop("Missing columns in GEMMA result: ",
       paste(missing_cols, collapse = ", "))
}

# -------- prepare CMplot input --------
plot_data <- data.frame(
  SNP = gwas$rs,
  Chromosome = gwas$chr,
  Position = gwas$ps,
  P = gwas$p_wald,
  stringsAsFactors = FALSE
)

# -------- clean chromosome names --------
plot_data$Chromosome <- gsub("^Mi_Chr_", "", plot_data$Chromosome)
plot_data$Chromosome <- gsub("^Chr", "", plot_data$Chromosome)
plot_data$Chromosome <- gsub("^chr", "", plot_data$Chromosome)

# Remove leading zeros: 01 -> 1
plot_data$Chromosome <- as.numeric(plot_data$Chromosome)

# -------- clean data --------
plot_data$Position <- as.numeric(plot_data$Position)
plot_data$P <- as.numeric(plot_data$P)

plot_data <- plot_data[
  !is.na(plot_data$Chromosome) &
  !is.na(plot_data$Position) &
  !is.na(plot_data$P),
]

# Keep valid p-values
plot_data <- plot_data[plot_data$P >= 0 & plot_data$P <= 1, ]

# Replace p = 0
plot_data$P[plot_data$P == 0] <- 1e-300

# Sort by chromosome and position
plot_data <- plot_data[order(plot_data$Chromosome, plot_data$Position), ]

# -------- calculate thresholds --------
n_snp <- nrow(plot_data)

# Suggestive threshold: 1 / number of SNPs
suggestive <- 1 / n_snp

# Bonferroni threshold: 0.05 / number of SNPs
bonferroni <- 0.05 / n_snp

# FDR threshold using Benjamini-Hochberg
plot_data$FDR <- p.adjust(plot_data$P, method = "BH")

if (any(plot_data$FDR <= 0.05)) {
  fdr_threshold <- max(plot_data$P[plot_data$FDR <= 0.05], na.rm = TRUE)
} else {
  fdr_threshold <- NA
}

# -------- print thresholds --------
cat("Number of SNPs:", n_snp, "\n")
cat("Suggestive threshold p =", suggestive,
    "; -log10 =", -log10(suggestive), "\n")
cat("Bonferroni threshold p =", bonferroni,
    "; -log10 =", -log10(bonferroni), "\n")

if (!is.na(fdr_threshold)) {
  cat("FDR 0.05 threshold p =", fdr_threshold,
      "; -log10 =", -log10(fdr_threshold), "\n")
} else {
  cat("No SNP passed FDR 0.05\n")
}

# -------- set threshold lines --------
threshold_values <- c(suggestive, bonferroni)
threshold_colors <- c("blue", "red")
threshold_lty <- c(2, 2)

if (!is.na(fdr_threshold)) {
  threshold_values <- c(suggestive, fdr_threshold, bonferroni)
  threshold_colors <- c("blue", "darkgreen", "red")
  threshold_lty <- c(2, 2, 2)
}

# -------- Manhattan plot --------
cmplot_data <- plot_data[, c("SNP", "Chromosome", "Position", "P")]
CMplot(
  cmplot_data,
  plot.type = "m",
  LOG10 = TRUE,
  threshold = threshold_values,
  threshold.col = threshold_colors,
  threshold.lty = threshold_lty,
  threshold.lwd = rep(1, length(threshold_values)),
  col = c("grey30", "grey60"),
  chr.den.col = NULL,
  amplify = TRUE,
  signal.cex = 1.0,
  signal.pch = 19,
  file = "pdf",
  file.name = paste0(out_prefix, "_Manhattan"),
  dpi = 300,
  width = 12,
  height = 5
)

# -------- QQ plot --------
CMplot(
  cmplot_data,
  plot.type = "q",
  LOG10 = TRUE,
  file = "pdf",
  file.name = paste0(out_prefix, "_QQ"),
  dpi = 300,
  width = 5,
  height = 5
)

# -------- save cleaned input with FDR --------
write.table(
  plot_data,
  file = paste0(out_prefix, "_CMplot_input_with_FDR.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

