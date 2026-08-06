# =========================================================
# ND-only genotype PCA script
# - Uses the same count import, metadata detection, edgeR filtering,
#   TMM normalization, logCPM calculation, PCA, colors, shapes, and
#   plotting style as edgeR_unified_with_exact_permutation_added.R
# - PCA is performed only on ND mice from each genotype.
# =========================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
})

# -----------------------------
# 1. User settings
# -----------------------------
candidate_count_files <- c("gene_count_matrix.csv", "gene_count_matrix(3).csv")
existing_count_files <- candidate_count_files[file.exists(candidate_count_files)]
if (length(existing_count_files) == 0) {
  stop("Count file not found. Please place gene_count_matrix.csv or gene_count_matrix(3).csv in the working directory.")
}

count_file <- existing_count_files[1]
outdir <- "edgeR_qvalue_results"
nd_pca_dir <- file.path(outdir, "PCA_ND_only")

# number of top variable genes used for supplementary PCA
top_var_gene_n_for_pca <- 1000

# -----------------------------
# 2. Helper functions for italic / plotmath labels
# -----------------------------
plain_genotype_label <- function(x) {
  x <- as.character(x)
  out <- x
  out[out == "Slc26a7_KO"] <- "Slc26a7KO"
  out[out == "Slc5a5_KO"] <- "Slc5a5KO"
  out[out == "WT"] <- "WT"
  out
}

plotmath_token_map <- c(
  "Slc26a7KO" = "italic('Slc26a7')*'KO'",
  "Slc5a5KO" = "italic('Slc5a5')*'KO'",
  "Slc26a7"   = "italic('Slc26a7')",
  "Slc5a5"    = "italic('Slc5a5')",
  "WT"        = "'WT'"
)

escape_plotmath_text <- function(x) {
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("'", "\\'", x, fixed = TRUE)
  x
}

to_plotmath_string <- function(x) {
  x <- as.character(x)
  if (length(x) == 0 || is.na(x) || x == "") return("''")

  token_names <- names(plotmath_token_map)
  token_names <- token_names[order(nchar(token_names), decreasing = TRUE)]
  token_pattern <- paste(token_names, collapse = "|")

  m <- gregexpr(token_pattern, x, perl = TRUE)[[1]]
  if (length(m) == 1 && m[1] == -1) {
    return(paste0("'", escape_plotmath_text(x), "'"))
  }

  match_lengths <- attr(m, "match.length")
  starts <- as.integer(m)
  ends <- starts + match_lengths - 1

  pieces <- character(0)
  cursor <- 1
  for (i in seq_along(starts)) {
    if (starts[i] > cursor) {
      txt <- substr(x, cursor, starts[i] - 1)
      if (nzchar(txt)) pieces <- c(pieces, paste0("'", escape_plotmath_text(txt), "'"))
    }
    token <- substr(x, starts[i], ends[i])
    pieces <- c(pieces, unname(plotmath_token_map[token]))
    cursor <- ends[i] + 1
  }
  if (cursor <= nchar(x)) {
    txt <- substr(x, cursor, nchar(x))
    if (nzchar(txt)) pieces <- c(pieces, paste0("'", escape_plotmath_text(txt), "'"))
  }

  pieces <- pieces[nzchar(pieces)]
  paste(pieces, collapse = "*")
}

as_plotmath_expression <- function(x) {
  parse(text = vapply(x, to_plotmath_string, character(1)))
}

genotype_label_expr <- function(x) {
  as_plotmath_expression(plain_genotype_label(x))
}

# -----------------------------
# 3. Publication-style colors / shapes
# -----------------------------
geno_cols <- c(
  "WT" = "#4D4D4D",
  "Slc26a7_KO" = "#C44E52",
  "Slc5a5_KO" = "#4C72B0"
)

diet_shape_map <- c(
  "ND" = 16,
  "HID" = 17
)

# -----------------------------
# 4. Create output directories
# -----------------------------
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(nd_pca_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 5. Read count matrix
# -----------------------------
counts_raw <- read.csv(count_file, row.names = 1, check.names = FALSE)

if (ncol(counts_raw) < 2) {
  stop("Count matrix must contain at least 2 samples.")
}

counts <- as.matrix(counts_raw)
mode(counts) <- "numeric"

if (anyNA(counts)) {
  stop("Count matrix contains NA values after numeric conversion. Please check the input file.")
}

if (is.null(rownames(counts)) || any(rownames(counts) == "")) {
  stop("Gene names (row names) are missing.")
}

sample_names <- colnames(counts)
if (is.null(sample_names) || length(sample_names) == 0) {
  stop("Sample names (column names) are missing.")
}

# -----------------------------
# 6. Auto-detect sample metadata
# -----------------------------
meta <- data.frame(
  sample = sample_names,
  stringsAsFactors = FALSE,
  row.names = sample_names
)

meta$genotype <- ifelse(
  grepl("26a7KO", sample_names, ignore.case = TRUE), "Slc26a7_KO",
  ifelse(grepl("5a5KO", sample_names, ignore.case = TRUE), "Slc5a5_KO", "WT")
)

meta$diet <- ifelse(
  grepl("HID", sample_names, ignore.case = TRUE), "HID", "ND"
)

meta$genotype <- factor(
  meta$genotype,
  levels = c("WT", "Slc26a7_KO", "Slc5a5_KO")
)

meta$diet <- factor(
  meta$diet,
  levels = c("ND", "HID")
)

meta$group <- factor(
  paste(meta$genotype, meta$diet, sep = "_"),
  levels = c(
    "WT_ND", "WT_HID",
    "Slc26a7_KO_ND", "Slc26a7_KO_HID",
    "Slc5a5_KO_ND", "Slc5a5_KO_HID"
  )
)

if (any(is.na(meta$genotype)) || any(is.na(meta$diet))) {
  stop("Failed to detect genotype or diet from sample names.")
}

write.csv(meta, file.path(nd_pca_dir, "metadata_all_samples_used_for_filtering.csv"), row.names = TRUE)

cat("\nDetected sample annotation:\n")
print(meta)

cat("\nSample counts by group:\n")
print(table(meta$group, useNA = "ifany"))

# -----------------------------
# 7. DGEList, filtering, TMM normalization, and logCPM
#    This follows the original script before subsetting to ND.
# -----------------------------
group_for_filter <- interaction(meta$genotype, meta$diet, drop = TRUE)

y <- DGEList(counts = counts)
keep <- filterByExpr(y, group = group_for_filter)
y <- y[keep, , keep.lib.sizes = FALSE]

cat("\nGenes before filtering:", nrow(counts), "\n")
cat("Genes after filtering :", nrow(y), "\n")

y <- calcNormFactors(y)
logCPM <- cpm(y, log = TRUE, prior.count = 2)

write.table(
  data.frame(
    metric = c("genes_before_filtering", "genes_after_filtering"),
    value = c(nrow(counts), nrow(y))
  ),
  file = file.path(nd_pca_dir, "filtering_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  logCPM,
  file = file.path(nd_pca_dir, "logCPM_TMM_filtered_all_samples.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

# -----------------------------
# 8. Subset to ND mice from each genotype
# -----------------------------
meta_nd <- droplevels(meta[meta$diet == "ND", , drop = FALSE])

if (nrow(meta_nd) < 3) {
  stop("ND-only PCA requires at least 3 ND samples.")
}

if (length(unique(meta_nd$genotype)) < 2) {
  stop("ND-only PCA requires at least 2 genotypes.")
}

logCPM_nd <- logCPM[, rownames(meta_nd), drop = FALSE]

write.csv(meta_nd, file.path(nd_pca_dir, "metadata_ND_only.csv"), row.names = TRUE)
write.table(
  logCPM_nd,
  file = file.path(nd_pca_dir, "logCPM_TMM_filtered_ND_only.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

cat("\nND-only sample annotation:\n")
print(meta_nd)

cat("\nND-only sample counts by genotype:\n")
print(table(meta_nd$genotype, useNA = "ifany"))

# -----------------------------
# 9. PCA function
# -----------------------------
plot_pca <- function(mat, meta, out_prefix, title_text = "PCA") {
  if (!is.matrix(mat)) mat <- as.matrix(mat)

  pc <- prcomp(t(mat), center = TRUE, scale. = FALSE)
  percentVar <- (pc$sdev^2) / sum(pc$sdev^2) * 100

  pca_df <- data.frame(
    sample = rownames(pc$x),
    PC1 = pc$x[, 1],
    PC2 = pc$x[, 2],
    genotype = meta[rownames(pc$x), "genotype"],
    diet = meta[rownames(pc$x), "diet"],
    stringsAsFactors = FALSE
  )

  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = genotype, shape = diet)) +
    geom_point(size = 4.2, alpha = 0.95) +
    geom_text_repel(aes(label = sample), size = 4.0, max.overlaps = 100) +
    scale_color_manual(values = geno_cols, labels = genotype_label_expr(levels(meta$genotype))) +
    scale_shape_manual(values = diet_shape_map) +
    labs(
      title = title_text,
      x = paste0("PC1 (", round(percentVar[1], 1), "%)"),
      y = paste0("PC2 (", round(percentVar[2], 1), "%)")
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank()
    )

  ggsave(paste0(out_prefix, ".png"), p, width = 8.2, height = 6.6, dpi = 320)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 8.2, height = 6.6)

  write.csv(pca_df, paste0(out_prefix, "_scores.csv"), row.names = FALSE)
  write.csv(
    data.frame(
      PC = paste0("PC", seq_along(percentVar)),
      variance_percent = percentVar
    ),
    paste0(out_prefix, "_variance.csv"),
    row.names = FALSE
  )
}

plot_pca(
  mat = logCPM_nd,
  meta = meta_nd,
  out_prefix = file.path(nd_pca_dir, "PCA_ND_only_all_filtered_genes"),
  title_text = "PCA (ND only, all filtered genes, edgeR logCPM)"
)

gene_var_nd <- apply(logCPM_nd, 1, var, na.rm = TRUE)
gene_var_nd <- gene_var_nd[is.finite(gene_var_nd)]
top_var_genes_nd <- names(sort(gene_var_nd, decreasing = TRUE))[1:min(top_var_gene_n_for_pca, length(gene_var_nd))]

write.table(
  data.frame(gene = top_var_genes_nd, variance_ND_only = gene_var_nd[top_var_genes_nd]),
  file = file.path(nd_pca_dir, "top_variable_genes_ND_only.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

plot_pca(
  mat = logCPM_nd[top_var_genes_nd, , drop = FALSE],
  meta = meta_nd,
  out_prefix = file.path(nd_pca_dir, "PCA_ND_only_top_variable_genes"),
  title_text = "PCA (ND only, top variable genes, edgeR logCPM)"
)

cat("\nND-only PCA completed.\n")
cat("Output directory:", nd_pca_dir, "\n")
