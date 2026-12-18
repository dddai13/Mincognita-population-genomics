library(ggplot2)
setwd("C:/path_to/R/Fusion")
input <- "fusion_events.tsv"
outdir <- "Fusion_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Edit the group membership according to your phylogeny
L1 <- c("JuD", "WuH", "ZJBZ", "ZYZC", "HeK", "TongZ")
L2 <- c("BaiM", "DongA", "DongZG", "HuaiN",
        "JianS", "LuQ", "RongC", "ZMD", "VW6")

# Minimum number of isolates sharing an event
min_isolates <- 1

# Colors
present_color <- "#6279AC"
absent_color <- "#F3CED6"

# =========================
# 2. Read data
# =========================

dat <- read.delim(
  input,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "")
)

required <- c("Chromosome", "Segment1",
              "Segment2", "Segment3")

stopifnot(all(required %in% names(dat)))

dat$Isolate <- sub("_Chr_.*$", "", dat$Chromosome)
normalize_segment <- function(x) {
  x <- as.character(x)
  ok <- !is.na(x) & grepl("^C[0-9]+_", x)
  num <- as.integer(sub("^C([0-9]+)_.*", "\\1", x[ok]))
  suffix <- sub("^C[0-9]+_", "", x[ok])
  x[ok] <- paste0(sprintf("C%02d", num), "_", suffix)
  x
}

for (col in c("Segment1", "Segment2", "Segment3")) {
  dat[[col]] <- normalize_segment(dat[[col]])
}

isolates <- unique(dat$Isolate)

if (any(!isolates %in% c(L1, L2))) {
  stop(
    "Unassigned isolates: ",
    paste(setdiff(isolates, c(L1, L2)), collapse = ", ")
  )
}

# =========================
# 3. Expand fusion events
# =========================

# Sort segment names consistently
segment_order <- function(x) {
  x[order(
    as.integer(sub("^C([0-9]+)_.*", "\\1", x)),
    sub("^C[0-9]+_", "", x)
  )]
}

records <- list()
k <- 0

for (i in seq_len(nrow(dat))) {
  
  seg <- unlist(dat[i, c("Segment1",
                         "Segment2",
                         "Segment3")],
                use.names = FALSE)
  
  seg <- unique(seg[!is.na(seg) & nzchar(seg)])
  
  if (length(seg) < 2) next
  
  # Two segments: 1 pair
  # Three segments: 3 pairs
  pairs <- combn(seg, 2, simplify = FALSE)
  
  for (p in pairs) {
    
    p <- segment_order(p)
    
    k <- k + 1
    records[[k]] <- data.frame(
      Isolate = dat$Isolate[i],
      Chromosome = dat$Chromosome[i],
      Event = paste(p, collapse = "+"),
      stringsAsFactors = FALSE
    )
  }
}

events <- do.call(rbind, records)

# Remove repeated chromosome-event records
events <- unique(events)

write.table(
  events,
  file.path(outdir, "fusion_event_details.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# =========================
# 4. Binary presence matrix
# =========================

# One event per isolate, regardless of chromosome count
presence <- unique(events[, c("Isolate", "Event")])

mat <- table(presence$Event, presence$Isolate)

mat <- (mat > 0) * 1

# Ensure all isolates are represented
all_samples <- c(L2[L2 %in% isolates],
                 L1[L1 %in% isolates])

missing_samples <- setdiff(all_samples, colnames(mat))

if (length(missing_samples) > 0) {
  extra <- matrix(
    0,
    nrow = nrow(mat),
    ncol = length(missing_samples),
    dimnames = list(rownames(mat), missing_samples)
  )
  mat <- cbind(mat, extra)
}

mat <- mat[, all_samples, drop = FALSE]

# Filter by isolate frequency
mat <- mat[rowSums(mat) >= min_isolates, ,
           drop = FALSE]

if (nrow(mat) == 0) {
  stop("No fusion events pass the filter.")
}

# =========================
# 5. Cluster fusion events
# =========================

# Jaccard distance for binary presence/absence
if (nrow(mat) > 1) {
  d <- dist(mat, method = "binary")
  hc <- hclust(d, method = "average")
  event_order <- rownames(mat)[hc$order]
} else {
  event_order <- rownames(mat)
}

# =========================
# 6. Event summary
# =========================

summary <- data.frame(
  Event = rownames(mat),
  Total = rowSums(mat),
  L1 = rowSums(mat[, intersect(L1, colnames(mat)),
                   drop = FALSE]),
  L2 = rowSums(mat[, intersect(L2, colnames(mat)),
                   drop = FALSE]),
  stringsAsFactors = FALSE
)

summary <- summary[
  order(-summary$Total, -summary$L1, summary$Event),
]

write.table(
  summary,
  file.path(outdir, "fusion_event_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# =========================
# 7. Long-format heatmap data
# =========================

plotdat <- as.data.frame(as.table(mat))
names(plotdat) <- c("Event", "Isolate", "Presence")

plotdat$Group <- ifelse(
  plotdat$Isolate %in% L2, "L2", "L1"
)

plotdat$Group <- factor(
  plotdat$Group, levels = c("L2", "L1")
)

plotdat$Event <- factor(
  plotdat$Event, levels = event_order
)

# Reverse y-axis factor so L2 samples appear at top
sample_order <- c(
  L2[L2 %in% all_samples],
  L1[L1 %in% all_samples]
)

plotdat$Isolate <- factor(
  plotdat$Isolate,
  levels = rev(sample_order)
)

# =========================
# 8. Plot heatmap
# =========================

p <- ggplot(
  plotdat,
  aes(x = Event, y = Isolate, fill = factor(Presence))
) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_manual(
    values = c("0" = absent_color,
               "1" = present_color),
    labels = c("Absent", "Present"),
    name = "Fusion"
  ) +
  facet_grid(
    Group ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Fusion events", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 65, hjust = 1, vjust = 1, size = 8
    ),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      face = "bold", angle = 90
    ),
    panel.spacing.y = grid::unit(2, "mm"),
    legend.position = "bottom"
  )

ggsave(
  file.path(outdir, "fusion_heatmap.pdf"),
  p,
  width = max(12, nrow(mat) * 0.28),
  height = max(5, length(all_samples) * 0.38 + 2),
  limitsize = FALSE
)

# =========================
# 9. Export matrix
# =========================

write.table(
  cbind(Event = rownames(mat), as.data.frame(mat)),
  file.path(outdir, "fusion_presence_matrix.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("Total fusion events:", nrow(mat), "\n")
cat("L1 isolates:", length(intersect(L1, isolates)), "\n")
cat("L2 isolates:", length(intersect(L2, isolates)), "\n")
cat("Results saved to:", outdir, "\n")
