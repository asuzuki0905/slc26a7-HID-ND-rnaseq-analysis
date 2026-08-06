# =========================================================
# edgeR unified RNA-seq analysis script
# (FINAL integrated + dispersion analysis + non-overlapping stats display)
# - sample metadata auto-detected from count matrix column names
# - edgeR GLM + LRT
# - qvalue calculation with safe fallback
# - PCA / Volcano / MA / Heatmap included
# - main effects (additive model) added
# - interaction objective summary plots/tables added
# - Volcano replaced with requested mouse-gene labeling style
# - ADDED:
#   * distance to centroid boxplot
#   * betadisper / PCoA-style dispersion plot
#   * HID-only and ND-only dispersion comparison across genotypes
#   * ANOVA p / permutation p / Tukey adjusted p values written to figures and tables
# - REVISED:
#   * stats labels no longer overlap the graph
#   * only significant stats are shown on figures
#   * non-significant stats remain fully saved in CSV tables
# =========================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(qvalue)
  library(vegan)
  library(grid)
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

q_cutoff <- 0.05
logfc_cutoff <- 1
top_n_heatmap <- 50
top_n_label <- 15

# heatmap gene selection:
# "QValue" or "absLogFC"
heatmap_rank_by <- "QValue"

# number of top variable genes used for supplementary PCA / dispersion
top_var_gene_n_for_pca_dispersion <- 1000

# significance threshold to show on figures for dispersion statistics
disp_plot_alpha <- 0.05

# Requested target genes for volcano labeling / focused output
target_genes_human_style <- c("DUOX2", "DUOXA2", "IYD", "SLC26A4", "SLC26A7", "SLC5A5", "TG", "TPO")
target_genes_mouse_style <- c("Duox2", "Duoxa2", "Iyd", "Slc26a4", "Slc26a7", "Slc5a5", "Tg", "Tpo")


# -----------------------------
# Early helper functions for italic / plotmath labels
# Placed before any plotting code so source() does not fail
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
  "Slc26a4"   = "italic('Slc26a4')",
  "Duoxa2"    = "italic('Duoxa2')",
  "Duox2"     = "italic('Duox2')",
  "Iyd"       = "italic('Iyd')",
  "Tpo"       = "italic('Tpo')",
  "Tg"        = "italic('Tg')",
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

italic_gene_label <- function(x) {
  x <- as.character(x)
  x2 <- toupper(x)
  x <- ifelse(
    x2 %in% toupper(c("DUOX2", "DUOXA2", "IYD", "SLC26A4", "SLC26A7", "SLC5A5", "TG", "TPO")),
    c("Duox2", "Duoxa2", "Iyd", "Slc26a4", "Slc26a7", "Slc5a5", "Tg", "Tpo")[match(x2, toupper(c("DUOX2", "DUOXA2", "IYD", "SLC26A4", "SLC26A7", "SLC5A5", "TG", "TPO")))],
    x
  )
  vapply(x, to_plotmath_string, character(1))
}

facet_gene_labeller <- as_labeller(function(x) {
  vapply(x, to_plotmath_string, character(1))
}, label_parsed)

genotype_pretty <- function(x) {
  plain_genotype_label(x)
}

genotype_label_expr <- function(x) {
  as_plotmath_expression(plain_genotype_label(x))
}

group_label_pretty <- function(x) {
  x <- as.character(x)
  out <- x
  out[out == "Slc26a7_KO"] <- "Slc26a7KO"
  out[out == "Slc5a5_KO"] <- "Slc5a5KO"
  out[out == "WT"] <- "WT"
  out[out == "WT_ND"] <- "WT ND"
  out[out == "WT_HID"] <- "WT HID"
  out[out == "Slc26a7_KO_ND"] <- "Slc26a7KO ND"
  out[out == "Slc26a7_KO_HID"] <- "Slc26a7KO HID"
  out[out == "Slc5a5_KO_ND"] <- "Slc5a5KO ND"
  out[out == "Slc5a5_KO_HID"] <- "Slc5a5KO HID"
  out
}

group_label_expr <- function(x) {
  as_plotmath_expression(group_label_pretty(x))
}

build_anno_label_expr <- function(genotype_label, logfc, qval) {
  geno_expr <- to_plotmath_string(genotype_label)
  fc_txt <- paste0("FC=", sprintf("%.2f", logfc))
  q_txt  <- paste0("Q=", format(qval, digits = 3, scientific = TRUE))
  paste0("atop(", geno_expr, ", atop('", escape_plotmath_text(fc_txt), "', '", escape_plotmath_text(q_txt), "'))")
}

draw_pheatmap_plain <- function(mat,
                               title_text,
                               file_png = NULL,
                               file_pdf = NULL,
                               width_png = 1800,
                               height_png = 2200,
                               res_png = 220,
                               width_pdf = 10,
                               height_pdf = 12,
                               ...) {
  title_text <- as.character(title_text)[1]
  draw_once <- function(device = c("png", "pdf")) {
    device <- match.arg(device)
    pheatmap(
      mat,
      main = title_text,
      ...
    )
  }

  if (!is.null(file_png)) {
    png(file_png, width = width_png, height = height_png, res = res_png)
    draw_once("png")
    dev.off()
  }
  if (!is.null(file_pdf)) {
    pdf(file_pdf, width = width_pdf, height = height_pdf)
    draw_once("pdf")
    dev.off()
  }
}


# publication-style colors / shapes
# genotype colors are kept consistent across scripts
# diet uses a shared ND/HID style for better cross-figure readability
geno_cols <- c(
  "WT" = "#4D4D4D",
  "Slc26a7_KO" = "#C44E52",
  "Slc5a5_KO" = "#4C72B0"
)

diet_cols <- c(
  "ND" = "#B8BEC7",
  "HID" = "#D96C59"
)

diet_shape_map <- c(
  "ND" = 16,
  "HID" = 17
)

group_cols <- c(
  "WT_ND" = "#B8BEC7",
  "WT_HID" = "#4D4D4D",
  "Slc26a7_KO_ND" = "#E7A39D",
  "Slc26a7_KO_HID" = "#C44E52",
  "Slc5a5_KO_ND" = "#9DB7E8",
  "Slc5a5_KO_HID" = "#4C72B0"
)

# -----------------------------
# 2. Create output directories
# -----------------------------
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "QC"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "PCA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "DEG_tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Volcano"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Volcano", "Target_only"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "MAplot"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Heatmap"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Main_effects"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Main_effects", "Target_only"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Interaction_summary"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Dispersion"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Dispersion", "All_filtered_genes"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "Dispersion", "Top_variable_genes"), showWarnings = FALSE, recursive = TRUE)

if (!file.exists(count_file)) {
  stop("Count file not found: ", count_file)
}

# -----------------------------
# 3. Read count matrix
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
# 4. Auto-detect sample metadata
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

write.csv(meta, file.path(outdir, "QC", "metadata_used.csv"), row.names = TRUE)

cat("\nDetected sample annotation:\n")
print(meta)

cat("\nSample counts by group:\n")
print(table(meta$group, useNA = "ifany"))

group_counts <- table(meta$group)
if (any(group_counts == 0)) {
  warning("Some predefined groups have 0 samples: ",
          paste(names(group_counts)[group_counts == 0], collapse = ", "))
}

# -----------------------------
# 5. DGEList and filtering
# -----------------------------
group_for_filter <- interaction(meta$genotype, meta$diet, drop = TRUE)

y <- DGEList(counts = counts)
keep <- filterByExpr(y, group = group_for_filter)
y <- y[keep, , keep.lib.sizes = FALSE]

cat("\nGenes before filtering:", nrow(counts), "\n")
cat("Genes after filtering :", nrow(y), "\n")

write.table(
  data.frame(
    metric = c("genes_before_filtering", "genes_after_filtering"),
    value = c(nrow(counts), nrow(y))
  ),
  file = file.path(outdir, "QC", "filtering_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# TMM normalization
y <- calcNormFactors(y)

norm_cpm <- cpm(y, normalized.lib.sizes = TRUE)
logCPM <- cpm(y, log = TRUE, prior.count = 2)

write.table(
  norm_cpm,
  file = file.path(outdir, "QC", "normalized_CPM.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

write.table(
  logCPM,
  file = file.path(outdir, "QC", "logCPM_TMM_filtered.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

# -----------------------------
# 6. Design matrix (interaction model)
# -----------------------------
design <- model.matrix(~ genotype * diet, data = meta)

if (ncol(design) != 6) {
  stop("Unexpected number of columns in design matrix: ", ncol(design))
}

colnames(design) <- c(
  "Intercept",
  "genotypeSlc26a7_KO",
  "genotypeSlc5a5_KO",
  "dietHID",
  "genotypeSlc26a7_KO.dietHID",
  "genotypeSlc5a5_KO.dietHID"
)

write.table(
  design,
  file = file.path(outdir, "QC", "design_matrix.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

cat("\nDesign matrix columns:\n")
print(colnames(design))

# -----------------------------
# 7. Dispersion estimation and fit
# -----------------------------
y <- estimateGLMCommonDisp(y, design)
y <- estimateGLMTrendedDisp(y, design)
y <- estimateGLMTagwiseDisp(y, design)

fit <- glmFit(y, design)

# -----------------------------
# 8. QC plots
# -----------------------------
png(file.path(outdir, "QC", "BCV_plot.png"), width = 1800, height = 1500, res = 220)
plotBCV(y)
dev.off()

pdf(file.path(outdir, "QC", "BCV_plot.pdf"), width = 8, height = 7)
plotBCV(y)
dev.off()

png(file.path(outdir, "QC", "MDS_plot.png"), width = 1800, height = 1500, res = 220)
plotMDS(
  y,
  labels = meta$sample,
  col = geno_cols[as.character(meta$genotype)]
)
legend("topright", legend = genotype_label_expr(levels(meta$genotype)), col = geno_cols, pch = 16, bty = "n")
dev.off()

pdf(file.path(outdir, "QC", "MDS_plot.pdf"), width = 8, height = 7)
plotMDS(
  y,
  labels = meta$sample,
  col = geno_cols[as.character(meta$genotype)]
)
legend("topright", legend = genotype_label_expr(levels(meta$genotype)), col = geno_cols, pch = 16, bty = "n")
dev.off()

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
  mat = logCPM,
  meta = meta,
  out_prefix = file.path(outdir, "PCA", "PCA_all_filtered_genes"),
  title_text = "PCA (all filtered genes, edgeR logCPM)"
)

gene_var <- apply(logCPM, 1, var, na.rm = TRUE)
gene_var <- gene_var[is.finite(gene_var)]
top_var_genes <- names(sort(gene_var, decreasing = TRUE))[1:min(top_var_gene_n_for_pca_dispersion, length(gene_var))]

plot_pca(
  mat = logCPM[top_var_genes, , drop = FALSE],
  meta = meta,
  out_prefix = file.path(outdir, "PCA", "PCA_top_variable_genes"),
  title_text = "PCA (top variable genes, edgeR logCPM)"
)

# -----------------------------
# 10. Helper functions
# -----------------------------
calc_qvalue_safe <- function(pvals) {
  pvals <- as.numeric(pvals)
  
  if (all(is.na(pvals))) {
    return(rep(NA_real_, length(pvals)))
  }
  
  qv <- tryCatch(
    qvalue(pvals)$qvalues,
    error = function(e) {
      message("qvalue() failed; falling back to p.adjust(method = 'BH')")
      p.adjust(pvals, method = "BH")
    }
  )
  
  as.numeric(qv)
}

normalize_mouse_gene_case <- function(x) {
  x <- as.character(x)
  x2 <- toupper(x)
  out <- ifelse(
    x2 %in% target_genes_human_style,
    target_genes_mouse_style[match(x2, target_genes_human_style)],
    x
  )
  out
}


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
  "Slc26a4"   = "italic('Slc26a4')",
  "Duoxa2"    = "italic('Duoxa2')",
  "Duox2"     = "italic('Duox2')",
  "Iyd"       = "italic('Iyd')",
  "Tpo"       = "italic('Tpo')",
  "Tg"        = "italic('Tg')",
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

italic_gene_label <- function(x) {
  x <- normalize_mouse_gene_case(x)
  vapply(x, to_plotmath_string, character(1))
}

facet_gene_labeller <- as_labeller(function(x) {
  vapply(x, to_plotmath_string, character(1))
}, label_parsed)

genotype_pretty <- function(x) {
  plain_genotype_label(x)
}

genotype_label_expr <- function(x) {
  as_plotmath_expression(plain_genotype_label(x))
}

group_label_pretty <- function(x) {
  x <- as.character(x)
  out <- x
  out[out == "Slc26a7_KO"] <- "Slc26a7KO"
  out[out == "Slc5a5_KO"] <- "Slc5a5KO"
  out[out == "WT"] <- "WT"
  out[out == "WT_ND"] <- "WT ND"
  out[out == "WT_HID"] <- "WT HID"
  out[out == "Slc26a7_KO_ND"] <- "Slc26a7KO ND"
  out[out == "Slc26a7_KO_HID"] <- "Slc26a7KO HID"
  out[out == "Slc5a5_KO_ND"] <- "Slc5a5KO ND"
  out[out == "Slc5a5_KO_HID"] <- "Slc5a5KO HID"
  out
}

group_label_expr <- function(x) {
  as_plotmath_expression(group_label_pretty(x))
}

build_anno_label_expr <- function(genotype_label, logfc, qval) {
  geno_expr <- to_plotmath_string(genotype_label)
  fc_txt <- paste0("FC=", sprintf("%.2f", logfc))
  q_txt  <- paste0("Q=", format(qval, digits = 3, scientific = TRUE))
  paste0("atop(", geno_expr, ", atop('", escape_plotmath_text(fc_txt), "', '", escape_plotmath_text(q_txt), "'))")
}

format_p <- function(p) {
  if (length(p) == 0 || is.na(p)) return("NA")
  if (p < 1e-4) return(format(p, scientific = TRUE, digits = 2))
  sprintf("%.4f", p)
}

extract_permutest_p <- function(perm_obj) {
  out <- NA_real_
  if (!is.null(perm_obj$tab)) {
    cn <- colnames(perm_obj$tab)
    if ("Pr(>F)" %in% cn) {
      out <- perm_obj$tab[1, "Pr(>F)"]
    }
  }
  as.numeric(out)
}

extract_permutest_F <- function(perm_obj) {
  out <- NA_real_
  if (!is.null(perm_obj$tab)) {
    cn <- colnames(perm_obj$tab)
    if ("F" %in% cn) {
      out <- perm_obj$tab[1, "F"]
    }
  }
  as.numeric(out)
}

build_stats_label <- function(anova_p, perm_p, tukey_df = NULL) {
  label <- paste0(
    "ANOVA p = ", format_p(anova_p),
    "\nPermutation p = ", format_p(perm_p)
  )
  
  if (!is.null(tukey_df) && nrow(tukey_df) > 0) {
    pair_lines <- paste0(
      tukey_df$comparison,
      ": adj.p = ",
      vapply(tukey_df$adj_p, format_p, character(1))
    )
    label <- paste(label, paste(pair_lines, collapse = "\n"), sep = "\n")
  }
  
  label
}

# only significant statistics are shown on figures
build_significant_stats_label <- function(anova_p, perm_p, tukey_df = NULL, alpha = 0.05) {
  lines <- character(0)
  
  if (!is.na(anova_p) && anova_p < alpha) {
    lines <- c(lines, paste0("ANOVA p = ", format_p(anova_p)))
  }
  if (!is.na(perm_p) && perm_p < alpha) {
    lines <- c(lines, paste0("Permutation p = ", format_p(perm_p)))
  }
  
  if (!is.null(tukey_df) && nrow(tukey_df) > 0) {
    tukey_sig <- tukey_df[!is.na(tukey_df$adj_p) & tukey_df$adj_p < alpha, , drop = FALSE]
    if (nrow(tukey_sig) > 0) {
      pair_lines <- paste0(
        tukey_sig$comparison,
        ": Tukey adj.p = ",
        vapply(tukey_sig$adj_p, format_p, character(1))
      )
      lines <- c(lines, pair_lines)
    }
  }
  
  if (length(lines) == 0) return(NULL)
  paste(lines, collapse = "\n")
}

make_dispersion_caption <- function(anova_p, perm_p, tukey_df = NULL, alpha = 0.05) {
  sig_label <- build_significant_stats_label(
    anova_p = anova_p,
    perm_p = perm_p,
    tukey_df = tukey_df,
    alpha = alpha
  )
  
  if (is.null(sig_label)) {
    return(NULL)
  } else {
    return(paste0("Significant results only:\n", sig_label))
  }
}

# -----------------------------
# 11. Dispersion / betadisper functions
# -----------------------------
run_betadisper_analysis <- function(expr_mat,
                                    meta_sub,
                                    group_var = "genotype",
                                    out_prefix,
                                    title_text,
                                    palette_vec,
                                    permutations = 999,
                                    alpha_for_plot = 0.05) {
  
  if (!is.matrix(expr_mat)) expr_mat <- as.matrix(expr_mat)
  
  common_samples <- intersect(colnames(expr_mat), rownames(meta_sub))
  expr_mat <- expr_mat[, common_samples, drop = FALSE]
  meta_sub <- meta_sub[common_samples, , drop = FALSE]
  
  group_factor <- droplevels(meta_sub[[group_var]])
  names(group_factor) <- rownames(meta_sub)
  
  if (length(unique(group_factor)) < 2) {
    message("Skipping betadisper for ", title_text, " : fewer than 2 groups.")
    return(NULL)
  }
  
  if (any(table(group_factor) < 2)) {
    message("Skipping betadisper for ", title_text, " : some groups have <2 samples.")
    return(NULL)
  }
  
  dist_mat <- dist(t(expr_mat), method = "euclidean")
  bd <- betadisper(dist_mat, group = group_factor, type = "centroid")
  
  aov_res <- anova(bd)
  perm_res <- permutest(bd, permutations = permutations)
  tuk_res <- TukeyHSD(bd)
  
  anova_F <- as.numeric(aov_res$F[1])
  anova_p <- as.numeric(aov_res$`Pr(>F)`[1])
  perm_F <- extract_permutest_F(perm_res)
  perm_p <- extract_permutest_p(perm_res)
  
  tukey_df <- NULL
  if (!is.null(tuk_res$group)) {
    tukey_df <- as.data.frame(tuk_res$group)
    tukey_df$comparison <- rownames(tukey_df)
    rownames(tukey_df) <- NULL
    colnames(tukey_df) <- c("diff", "lwr", "upr", "adj_p", "comparison")
    tukey_df <- tukey_df[, c("comparison", "diff", "lwr", "upr", "adj_p")]
  }
  
  dist_df <- data.frame(
    sample = names(bd$distances),
    distance_to_centroid = as.numeric(bd$distances),
    group = group_factor[names(bd$distances)],
    diet = meta_sub[names(bd$distances), "diet"],
    stringsAsFactors = FALSE
  )
  
  dist_df$group <- factor(dist_df$group, levels = levels(group_factor))
  dist_df$diet <- factor(dist_df$diet, levels = levels(meta$diet))
  
  stats_label_full <- build_stats_label(anova_p = anova_p, perm_p = perm_p, tukey_df = tukey_df)
  stats_label_sig <- build_significant_stats_label(
    anova_p = anova_p,
    perm_p = perm_p,
    tukey_df = tukey_df,
    alpha = alpha_for_plot
  )
  fig_caption <- make_dispersion_caption(
    anova_p = anova_p,
    perm_p = perm_p,
    tukey_df = tukey_df,
    alpha = alpha_for_plot
  )
  
  # ---- distance to centroid boxplot
  box_x_labels <- if (group_var %in% c("genotype", "group")) group_label_expr(levels(dist_df$group)) else levels(dist_df$group)

  p_box <- ggplot(dist_df, aes(x = group, y = distance_to_centroid, fill = group, color = group)) +
    geom_boxplot(width = 0.62, alpha = 0.20, outlier.shape = NA, linewidth = 0.8) +
    geom_point(aes(shape = diet), position = position_jitter(width = 0.10, height = 0), size = 3.0, alpha = 0.95) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 3.8,
                 fill = "white", color = "black", stroke = 0.8) +
    scale_fill_manual(values = palette_vec[levels(dist_df$group)], labels = box_x_labels) +
    scale_color_manual(values = palette_vec[levels(dist_df$group)], guide = "none") +
    scale_shape_manual(values = diet_shape_map, drop = FALSE) +
    scale_x_discrete(labels = box_x_labels) +
    labs(
      title = paste0(title_text, " : distance to centroid"),
      subtitle = "Higher values indicate larger within-group variability",
      x = "",
      y = "Distance to centroid",
      caption = fig_caption
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5),
      plot.caption = element_text(size = 10, hjust = 0, color = "black", margin = margin(t = 10)),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey90"),
      axis.text = element_text(color = "black"),
      legend.position = "none",
      plot.margin = margin(t = 10, r = 20, b = 20, l = 10)
    )
  
  ggsave(paste0(out_prefix, "_distance_to_centroid.png"), p_box, width = 8.8, height = 7.0, dpi = 320)
  ggsave(paste0(out_prefix, "_distance_to_centroid.pdf"), p_box, width = 8.8, height = 7.0)
  
  # ---- betadisper plot in PCoA space
  pts <- as.data.frame(scores(bd, display = "sites"))
  pts$sample <- rownames(pts)
  pts$group <- group_factor[pts$sample]
  pts$diet <- meta_sub[pts$sample, "diet"]
  pts$diet <- factor(pts$diet, levels = levels(meta$diet))
  
  cen <- as.data.frame(scores(bd, display = "centroids"))
  cen$group <- rownames(cen)
  
  var_explained <- tryCatch({
    eig <- bd$eig
    eig <- eig[eig > 0]
    100 * eig / sum(eig)
  }, error = function(e) c(NA, NA))
  
  xlab_txt <- if (!is.na(var_explained[1])) {
    paste0("PCoA1 (", round(var_explained[1], 1), "%)")
  } else {
    "PCoA1"
  }
  
  ylab_txt <- if (length(var_explained) >= 2 && !is.na(var_explained[2])) {
    paste0("PCoA2 (", round(var_explained[2], 1), "%)")
  } else {
    "PCoA2"
  }
  
  seg_df <- merge(
    pts[, c("sample", "group", "PCoA1", "PCoA2")],
    cen[, c("group", "PCoA1", "PCoA2")],
    by = "group",
    suffixes = c("_sample", "_centroid")
  )
  
  disp_group_labels <- if (group_var %in% c("genotype", "group")) group_label_expr(levels(group_factor)) else levels(group_factor)

  p_disp <- ggplot() +
    geom_segment(
      data = seg_df,
      aes(x = PCoA1_centroid, y = PCoA2_centroid,
          xend = PCoA1_sample, yend = PCoA2_sample, color = group),
      alpha = 0.55, linewidth = 0.7,
      show.legend = FALSE
    ) +
    geom_point(
      data = pts,
      aes(x = PCoA1, y = PCoA2, color = group, shape = diet),
      size = 3.8, stroke = 0.4,
      show.legend = c(color = TRUE, shape = FALSE)
    ) +
    geom_point(
      data = cen,
      aes(x = PCoA1, y = PCoA2, fill = group),
      shape = 23, size = 5.0, color = "black", stroke = 0.8,
      show.legend = FALSE
    ) +
    geom_text_repel(
      data = pts,
      aes(x = PCoA1, y = PCoA2, label = sample, color = group),
      size = 3.6,
      max.overlaps = 100,
      min.segment.length = 0,
      show.legend = FALSE
    ) +
    scale_fill_manual(values = palette_vec[levels(group_factor)], guide = "none") +
    scale_color_manual(
      values = palette_vec[levels(group_factor)],
      labels = disp_group_labels,
      name = ifelse(group_var == "genotype", "genotype", "group")
    ) +
    scale_shape_manual(values = diet_shape_map, drop = FALSE, guide = "none") +
    labs(
      title = paste0(title_text, " : betadisper plot"),
      subtitle = "Centroid-based dispersion in distance space",
      x = xlab_txt,
      y = ylab_txt,
      color = NULL,
      caption = fig_caption
    ) +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5),
      plot.caption = element_text(size = 10, hjust = 0, color = "black", margin = margin(t = 10)),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black"),
      legend.position = "right",
      legend.key = element_blank(),
      plot.margin = margin(t = 10, r = 20, b = 25, l = 10)
    )
  
  ggsave(paste0(out_prefix, "_betadisper_plot.png"), p_disp, width = 9.4, height = 7.4, dpi = 320)
  ggsave(paste0(out_prefix, "_betadisper_plot.pdf"), p_disp, width = 9.4, height = 7.4)
  
  # ---- save tables
  summary_df <- data.frame(
    title = title_text,
    grouping = group_var,
    n_samples = ncol(expr_mat),
    n_groups = length(levels(group_factor)),
    ANOVA_F = anova_F,
    ANOVA_P = anova_p,
    Permutation_F = perm_F,
    Permutation_P = perm_p,
    Significant_stats_shown_on_figure = ifelse(is.null(stats_label_sig), "No", "Yes"),
    stringsAsFactors = FALSE
  )
  
  write.csv(summary_df, paste0(out_prefix, "_summary.csv"), row.names = FALSE)
  write.csv(dist_df, paste0(out_prefix, "_distances.csv"), row.names = FALSE)
  
  writeLines(
    c(
      "Full statistics saved for this dispersion analysis:",
      "",
      stats_label_full
    ),
    con = paste0(out_prefix, "_statistics_full.txt")
  )
  
  if (!is.null(tukey_df) && nrow(tukey_df) > 0) {
    write.csv(tukey_df, paste0(out_prefix, "_TukeyHSD.csv"), row.names = FALSE)
  }
  
  invisible(list(
    bd = bd,
    summary = summary_df,
    distances = dist_df,
    tukey = tukey_df,
    anova = aov_res,
    permutest = perm_res
  ))
}

run_dispersion_panel <- function(expr_mat, meta, prefix_dir, prefix_name) {
  
  # HID only: genotype comparison
  meta_hid <- meta[meta$diet == "HID", , drop = FALSE]
  expr_hid <- expr_mat[, rownames(meta_hid), drop = FALSE]
  
  run_betadisper_analysis(
    expr_mat = expr_hid,
    meta_sub = meta_hid,
    group_var = "genotype",
    out_prefix = file.path(prefix_dir, paste0(prefix_name, "_HID_genotype")),
    title_text = paste0(prefix_name, " | HID only | genotype dispersion"),
    palette_vec = geno_cols,
    alpha_for_plot = disp_plot_alpha
  )
  
  # ND only: genotype comparison
  meta_nd <- meta[meta$diet == "ND", , drop = FALSE]
  expr_nd <- expr_mat[, rownames(meta_nd), drop = FALSE]
  
  run_betadisper_analysis(
    expr_mat = expr_nd,
    meta_sub = meta_nd,
    group_var = "genotype",
    out_prefix = file.path(prefix_dir, paste0(prefix_name, "_ND_genotype")),
    title_text = paste0(prefix_name, " | ND only | genotype dispersion"),
    palette_vec = geno_cols,
    alpha_for_plot = disp_plot_alpha
  )
  
  # all 6 groups
  run_betadisper_analysis(
    expr_mat = expr_mat,
    meta_sub = meta,
    group_var = "group",
    out_prefix = file.path(prefix_dir, paste0(prefix_name, "_all6groups")),
    title_text = paste0(prefix_name, " | all 6 groups dispersion"),
    palette_vec = group_cols,
    alpha_for_plot = disp_plot_alpha
  )
}

# run dispersion analyses
run_dispersion_panel(
  expr_mat = logCPM,
  meta = meta,
  prefix_dir = file.path(outdir, "Dispersion", "All_filtered_genes"),
  prefix_name = "all_filtered_genes"
)

run_dispersion_panel(
  expr_mat = logCPM[top_var_genes, , drop = FALSE],
  meta = meta,
  prefix_dir = file.path(outdir, "Dispersion", "Top_variable_genes"),
  prefix_name = "top_variable_genes"
)

# -----------------------------
# 12. Contrasts
# -----------------------------
coef_names <- colnames(design)
cat("\nCoefficient names used for contrasts:\n")
print(coef_names)

need_coef <- c(
  "genotypeSlc26a7_KO",
  "genotypeSlc5a5_KO",
  "dietHID",
  "genotypeSlc26a7_KO.dietHID",
  "genotypeSlc5a5_KO.dietHID"
)

missing_coef <- setdiff(need_coef, coef_names)
if (length(missing_coef) > 0) {
  stop(
    "Expected coefficients not found in design matrix: ",
    paste(missing_coef, collapse = ", "),
    "\nActual coefficient names were: ",
    paste(coef_names, collapse = ", ")
  )
}

contrast_list <- list(
  WT_HID_vs_ND = makeContrasts(dietHID, levels = design),
  
  Slc26a7KO_vs_WT_at_ND = makeContrasts(genotypeSlc26a7_KO, levels = design),
  Slc5a5KO_vs_WT_at_ND  = makeContrasts(genotypeSlc5a5_KO, levels = design),
  
  Slc26a7KO_HID_vs_ND = makeContrasts(dietHID + genotypeSlc26a7_KO.dietHID, levels = design),
  Slc5a5KO_HID_vs_ND  = makeContrasts(dietHID + genotypeSlc5a5_KO.dietHID, levels = design),
  
  Slc26a7KO_vs_WT_at_HID = makeContrasts(genotypeSlc26a7_KO + genotypeSlc26a7_KO.dietHID, levels = design),
  Slc5a5KO_vs_WT_at_HID  = makeContrasts(genotypeSlc5a5_KO + genotypeSlc5a5_KO.dietHID, levels = design),
  
  Interaction_Slc26a7KO_vs_WT_HID_response = makeContrasts(genotypeSlc26a7_KO.dietHID, levels = design),
  Interaction_Slc5a5KO_vs_WT_HID_response  = makeContrasts(genotypeSlc5a5_KO.dietHID, levels = design)
)

# -----------------------------
# 13. Volcano plot (requested style)
# -----------------------------
plot_volcano_requested <- function(res_df, out_prefix, title_text,
                                   q_cutoff = 0.05, logfc_cutoff = 1,
                                   target_genes_mouse = target_genes_mouse_style) {
  
  df <- res_df
  df$gene <- rownames(df)
  df$gene_display <- normalize_mouse_gene_case(df$gene)
  
  df$QValue[is.na(df$QValue)] <- 1
  df$minusLog10Q <- -log10(pmax(df$QValue, 1e-300))
  
  df$Significance <- "NS"
  df$Significance[df$QValue < q_cutoff & df$logFC >= logfc_cutoff] <- "Up"
  df$Significance[df$QValue < q_cutoff & df$logFC <= -logfc_cutoff] <- "Down"
  
  df$is_target <- df$gene_display %in% target_genes_mouse
  df$label <- ifelse(df$is_target, df$gene_display, NA)
  
  bg_df <- df[!df$Significance %in% c("Up", "Down"), , drop = FALSE]
  sig_df <- df[df$Significance %in% c("Up", "Down"), , drop = FALSE]
  target_df <- df[df$is_target, , drop = FALSE]
  
  p <- ggplot() +
    geom_point(
      data = bg_df,
      aes(x = logFC, y = minusLog10Q),
      color = "grey75", size = 1.6, alpha = 0.8
    ) +
    geom_point(
      data = sig_df[sig_df$Significance == "Down", , drop = FALSE],
      aes(x = logFC, y = minusLog10Q),
      color = "#3C78D8", size = 1.8, alpha = 0.9
    ) +
    geom_point(
      data = sig_df[sig_df$Significance == "Up", , drop = FALSE],
      aes(x = logFC, y = minusLog10Q),
      color = "#D6604D", size = 1.8, alpha = 0.9
    ) +
    geom_point(
      data = target_df,
      aes(x = logFC, y = minusLog10Q),
      shape = 21, fill = "gold", color = "black", stroke = 0.7, size = 3.2
    ) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(q_cutoff), linetype = "dashed", color = "grey40") +
    geom_label_repel(
      data = target_df,
      aes(x = logFC, y = minusLog10Q, label = italic_gene_label(gene_display)),
      parse = TRUE,
      show.legend = FALSE,
      size = 5.2,
      max.overlaps = 100,
      min.segment.length = 0,
      box.padding = 0.35,
      point.padding = 0.25,
      label.size = 0.2
    ) +
    labs(
      title = title_text,
      x = "log2 Fold Change",
      y = "-log10(Q-value)"
    ) +
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )
  
  ggsave(paste0(out_prefix, ".png"), p, width = 8.2, height = 6.8, dpi = 320)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 8.2, height = 6.8)
  
  target_only_df <- df[df$is_target, , drop = FALSE]
  
  if (nrow(target_only_df) > 0) {
    p2 <- ggplot(target_only_df, aes(x = logFC, y = minusLog10Q)) +
      geom_hline(yintercept = -log10(q_cutoff), linetype = "dashed", color = "grey40") +
      geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
      geom_point(aes(fill = Significance), shape = 21, color = "black", size = 4, stroke = 0.6) +
      geom_label_repel(
        aes(label = italic_gene_label(gene_display)),
        parse = TRUE,
        show.legend = FALSE,
        size = 5.2,
        max.overlaps = 100,
        box.padding = 0.35,
        point.padding = 0.25,
        label.size = 0.2
      ) +
      scale_fill_manual(values = c("Up" = "#D6604D", "Down" = "#3C78D8", "NS" = "grey75")) +
      labs(
        title = paste0(title_text, " : target genes only"),
        x = "log2 Fold Change",
        y = "-log10(Q-value)",
        fill = ""
      ) +
      theme_bw(base_size = 18) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black")
      )
    
    ggsave(
      file.path(dirname(out_prefix), "Target_only", paste0(basename(out_prefix), "_target_only.png")),
      p2, width = 8.0, height = 6.4, dpi = 320
    )
    ggsave(
      file.path(dirname(out_prefix), "Target_only", paste0(basename(out_prefix), "_target_only.pdf")),
      p2, width = 8.0, height = 6.4
    )
  }
  
  write.csv(df, paste0(out_prefix, "_plot_data.csv"), row.names = FALSE)
}

# -----------------------------
# 14. MA plot (requested style)
# -----------------------------
plot_ma_requested <- function(res_df, out_prefix, title_text,
                              q_cutoff = 0.05, logfc_cutoff = 1) {
  
  df <- res_df
  df$QValue[is.na(df$QValue)] <- 1
  df$Significance <- "NS"
  df$Significance[df$QValue < q_cutoff & df$logFC >= logfc_cutoff] <- "Up"
  df$Significance[df$QValue < q_cutoff & df$logFC <= -logfc_cutoff] <- "Down"
  
  bg_df <- df[df$Significance == "NS", , drop = FALSE]
  down_df <- df[df$Significance == "Down", , drop = FALSE]
  up_df <- df[df$Significance == "Up", , drop = FALSE]
  
  p <- ggplot() +
    geom_point(
      data = bg_df,
      aes(x = logCPM, y = logFC),
      color = "grey75", size = 2.4, alpha = 0.8
    ) +
    geom_point(
      data = down_df,
      aes(x = logCPM, y = logFC),
      color = "#3C78D8", size = 2.6, alpha = 0.95
    ) +
    geom_point(
      data = up_df,
      aes(x = logCPM, y = logFC),
      color = "#D6604D", size = 2.6, alpha = 0.95
    ) +
    geom_hline(yintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
    labs(
      title = title_text,
      x = "Average expression (logCPM)",
      y = "log2 Fold Change"
    ) +
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )
  
  ggsave(paste0(out_prefix, ".png"), p, width = 8.2, height = 6.8, dpi = 320)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 8.2, height = 6.8)
  
  write.csv(df, paste0(out_prefix, "_plot_data.csv"), row.names = FALSE)
}

# -----------------------------
# 15. Heatmap function
# -----------------------------
plot_ranked_heatmap <- function(res_df, expr_mat, meta, out_prefix, title_text,
                                top_n = 50, rank_by = "QValue") {
  
  df <- res_df
  df <- df[complete.cases(df[, c("logFC", "QValue")]), , drop = FALSE]
  
  if (nrow(df) == 0) {
    message("No valid rows available for heatmap: ", title_text)
    return(NULL)
  }
  
  if (rank_by == "QValue") {
    ord <- order(df$QValue, -abs(df$logFC), na.last = NA)
  } else if (rank_by == "absLogFC") {
    ord <- order(-abs(df$logFC), df$QValue, na.last = NA)
  } else {
    stop("rank_by must be 'QValue' or 'absLogFC'")
  }
  
  df2 <- df[ord, , drop = FALSE]
  genes_use <- rownames(df2)[1:min(top_n, nrow(df2))]
  genes_use <- genes_use[genes_use %in% rownames(expr_mat)]
  
  if (length(genes_use) == 0) {
    message("No genes available for heatmap: ", title_text)
    return(NULL)
  }
  
  mat <- expr_mat[genes_use, , drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0
  
  ann_col <- data.frame(
    genotype = meta$genotype,
    diet = meta$diet
  )
  rownames(ann_col) <- meta$sample
  
  ann_colors <- list(
    genotype = geno_cols,
    diet = diet_cols
  )
  
  png(paste0(out_prefix, ".png"), width = 1800, height = 2200, res = 220)
  pheatmap(
    mat_z,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    scale = "none",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    labels_row = rownames(mat_z),
    fontsize_row = 8,
    fontsize_col = 10,
    main = as.character(title_text)[1],
    border_color = NA
  )
  dev.off()
  
  pdf(paste0(out_prefix, ".pdf"), width = 10, height = 12)
  pheatmap(
    mat_z,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    scale = "none",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    labels_row = rownames(mat_z),
    fontsize_row = 8,
    fontsize_col = 10,
    main = as.character(title_text)[1],
    border_color = NA
  )
  dev.off()
  
  write.table(
    mat,
    file = paste0(out_prefix, "_expression_matrix.tsv"),
    sep = "\t", quote = FALSE, col.names = NA
  )
  
  write.table(
    data.frame(gene = genes_use),
    file = paste0(out_prefix, "_gene_list.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

# -----------------------------
# 16. Main contrast analysis
# -----------------------------
run_contrast_analysis <- function(contrast_name, contrast_vector, fit, norm_cpm, logCPM, meta,
                                  outdir_deg, outdir_volcano, outdir_maplot, outdir_heatmap,
                                  q_cutoff = 0.05, logfc_cutoff = 1,
                                  top_n_heatmap = 50,
                                  heatmap_rank_by = "QValue") {
  
  lrt <- glmLRT(fit, contrast = contrast_vector)
  tab <- lrt$table
  
  pval <- as.numeric(tab$PValue)
  qval <- calc_qvalue_safe(pval)
  
  outdata <- data.frame(
    track_id = rownames(tab),
    logFC = as.numeric(tab$logFC),
    logCPM = as.numeric(tab$logCPM),
    LR = as.numeric(tab$LR),
    PValue = pval,
    QValue = qval,
    norm_cpm[rownames(tab), , drop = FALSE],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  rownames(outdata) <- rownames(tab)
  outdata$track_id <- normalize_mouse_gene_case(outdata$track_id)
  
  outdata$Significance <- "NS"
  outdata$Significance[outdata$QValue < q_cutoff & outdata$logFC >= logfc_cutoff] <- "Up"
  outdata$Significance[outdata$QValue < q_cutoff & outdata$logFC <= -logfc_cutoff] <- "Down"
  
  outdata <- outdata[order(outdata$PValue, na.last = TRUE), , drop = FALSE]
  
  write.table(
    outdata,
    file = file.path(outdir_deg, paste0(contrast_name, "_edgeR_qvalue_full_results.txt")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  write.csv(
    outdata,
    file = file.path(outdir_deg, paste0(contrast_name, "_edgeR_qvalue_full_results.csv")),
    row.names = FALSE
  )
  
  summary_df <- data.frame(
    contrast = contrast_name,
    total_genes_tested = nrow(outdata),
    PValue_lt_0.05 = sum(outdata$PValue < 0.05, na.rm = TRUE),
    QValue_lt_0.05 = sum(outdata$QValue < q_cutoff, na.rm = TRUE),
    QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & abs(outdata$logFC) > logfc_cutoff, na.rm = TRUE),
    Up_QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & outdata$logFC > logfc_cutoff, na.rm = TRUE),
    Down_QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & outdata$logFC < -logfc_cutoff, na.rm = TRUE),
    mean_abs_logFC = mean(abs(outdata$logFC), na.rm = TRUE),
    median_abs_logFC = median(abs(outdata$logFC), na.rm = TRUE)
  )
  
  write.csv(
    summary_df,
    file = file.path(outdir_deg, paste0(contrast_name, "_summary.csv")),
    row.names = FALSE
  )
  
  res_df <- data.frame(
    logFC = outdata$logFC,
    logCPM = outdata$logCPM,
    PValue = outdata$PValue,
    QValue = outdata$QValue,
    row.names = rownames(outdata),
    check.names = FALSE
  )
  
  plot_volcano_requested(
    res_df = res_df,
    out_prefix = file.path(outdir_volcano, paste0(contrast_name, "_volcano")),
    title_text = paste0(contrast_name, " (edgeR + qvalue)"),
    q_cutoff = q_cutoff,
    logfc_cutoff = logfc_cutoff
  )
  
  plot_ma_requested(
    res_df = res_df,
    out_prefix = file.path(outdir_maplot, paste0(contrast_name, "_MAplot")),
    title_text = paste0(contrast_name, " MA plot"),
    q_cutoff = q_cutoff,
    logfc_cutoff = logfc_cutoff
  )
  
  plot_ranked_heatmap(
    res_df = res_df,
    expr_mat = logCPM,
    meta = meta,
    out_prefix = file.path(outdir_heatmap, paste0(contrast_name, "_heatmap_topRanked")),
    title_text = paste0(contrast_name, " top ranked genes heatmap"),
    top_n = top_n_heatmap,
    rank_by = heatmap_rank_by
  )
  
  return(list(summary = summary_df, full = outdata, lrt = lrt))
}

# -----------------------------
# 17. Run all interaction-model contrasts
# -----------------------------
all_summaries <- list()
all_results_full <- list()
all_lrt <- list()

for (nm in names(contrast_list)) {
  message("Running contrast: ", nm)
  tmp <- run_contrast_analysis(
    contrast_name = nm,
    contrast_vector = contrast_list[[nm]],
    fit = fit,
    norm_cpm = norm_cpm,
    logCPM = logCPM,
    meta = meta,
    outdir_deg = file.path(outdir, "DEG_tables"),
    outdir_volcano = file.path(outdir, "Volcano"),
    outdir_maplot = file.path(outdir, "MAplot"),
    outdir_heatmap = file.path(outdir, "Heatmap"),
    q_cutoff = q_cutoff,
    logfc_cutoff = logfc_cutoff,
    top_n_heatmap = top_n_heatmap,
    heatmap_rank_by = heatmap_rank_by
  )
  all_summaries[[nm]] <- tmp$summary
  all_results_full[[nm]] <- tmp$full
  all_lrt[[nm]] <- tmp$lrt
}

all_summaries_df <- do.call(rbind, all_summaries)
write.csv(
  all_summaries_df,
  file = file.path(outdir, "DEG_tables", "all_contrasts_summary.csv"),
  row.names = FALSE
)

# -----------------------------
# 18. Main effect model (additive)
# -----------------------------
design_main <- model.matrix(~ genotype + diet, data = meta)
colnames(design_main) <- c(
  "Intercept",
  "genotypeSlc26a7_KO",
  "genotypeSlc5a5_KO",
  "dietHID"
)

write.table(
  design_main,
  file = file.path(outdir, "Main_effects", "design_matrix_main_effects.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

y_main <- estimateGLMCommonDisp(y, design_main)
y_main <- estimateGLMTrendedDisp(y_main, design_main)
y_main <- estimateGLMTagwiseDisp(y_main, design_main)
fit_main <- glmFit(y_main, design_main)

main_effect_summary_list <- list()

run_main_effect_analysis <- function(coef_name, pretty_name) {
  lrt <- glmLRT(fit_main, coef = which(colnames(design_main) == coef_name))
  tab <- lrt$table
  
  pval <- as.numeric(tab$PValue)
  qval <- calc_qvalue_safe(pval)
  
  outdata <- data.frame(
    track_id = normalize_mouse_gene_case(rownames(tab)),
    logFC = as.numeric(tab$logFC),
    logCPM = as.numeric(tab$logCPM),
    LR = as.numeric(tab$LR),
    PValue = pval,
    QValue = qval,
    norm_cpm[rownames(tab), , drop = FALSE],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  rownames(outdata) <- rownames(tab)
  outdata$Significance <- "NS"
  outdata$Significance[outdata$QValue < q_cutoff & outdata$logFC >= logfc_cutoff] <- "Up"
  outdata$Significance[outdata$QValue < q_cutoff & outdata$logFC <= -logfc_cutoff] <- "Down"
  
  outdata <- outdata[order(outdata$PValue, na.last = TRUE), , drop = FALSE]
  
  write.table(
    outdata,
    file = file.path(outdir, "Main_effects", paste0(pretty_name, "_full_results.txt")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.csv(
    outdata,
    file = file.path(outdir, "Main_effects", paste0(pretty_name, "_full_results.csv")),
    row.names = FALSE
  )
  
  summary_df <- data.frame(
    effect = pretty_name,
    total_genes_tested = nrow(outdata),
    PValue_lt_0.05 = sum(outdata$PValue < 0.05, na.rm = TRUE),
    QValue_lt_0.05 = sum(outdata$QValue < q_cutoff, na.rm = TRUE),
    QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & abs(outdata$logFC) > logfc_cutoff, na.rm = TRUE),
    Up_QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & outdata$logFC > logfc_cutoff, na.rm = TRUE),
    Down_QValue_lt_0.05_abslogFC_gt_1 = sum(outdata$QValue < q_cutoff & outdata$logFC < -logfc_cutoff, na.rm = TRUE),
    mean_abs_logFC = mean(abs(outdata$logFC), na.rm = TRUE),
    median_abs_logFC = median(abs(outdata$logFC), na.rm = TRUE)
  )
  
  write.csv(
    summary_df,
    file = file.path(outdir, "Main_effects", paste0(pretty_name, "_summary.csv")),
    row.names = FALSE
  )
  
  res_df <- data.frame(
    logFC = outdata$logFC,
    logCPM = outdata$logCPM,
    PValue = outdata$PValue,
    QValue = outdata$QValue,
    row.names = rownames(outdata),
    check.names = FALSE
  )
  
  plot_volcano_requested(
    res_df = res_df,
    out_prefix = file.path(outdir, "Main_effects", paste0(pretty_name, "_volcano")),
    title_text = paste0(pretty_name, " (main effect)"),
    q_cutoff = q_cutoff,
    logfc_cutoff = logfc_cutoff
  )
  
  plot_ma_requested(
    res_df = res_df,
    out_prefix = file.path(outdir, "Main_effects", paste0(pretty_name, "_MAplot")),
    title_text = paste0(pretty_name, " MA plot"),
    q_cutoff = q_cutoff,
    logfc_cutoff = logfc_cutoff
  )
  
  return(summary_df)
}

main_effect_summary_list[["main_effect_diet_HID_vs_ND"]] <-
  run_main_effect_analysis("dietHID", "main_effect_diet_HID_vs_ND")

main_effect_summary_list[["main_effect_genotype_Slc26a7KO_vs_WT"]] <-
  run_main_effect_analysis("genotypeSlc26a7_KO", "main_effect_genotype_Slc26a7KO_vs_WT")

main_effect_summary_list[["main_effect_genotype_Slc5a5KO_vs_WT"]] <-
  run_main_effect_analysis("genotypeSlc5a5_KO", "main_effect_genotype_Slc5a5KO_vs_WT")

main_effect_summary_df <- do.call(rbind, main_effect_summary_list)
write.csv(
  main_effect_summary_df,
  file = file.path(outdir, "Main_effects", "main_effects_summary_all.csv"),
  row.names = FALSE
)

# -----------------------------
# 19. Global heatmap
# -----------------------------
top_var_n <- min(100, nrow(logCPM))
top_var_genes100 <- names(sort(apply(logCPM, 1, var, na.rm = TRUE), decreasing = TRUE))[1:top_var_n]

heatmap_mat <- logCPM[top_var_genes100, , drop = FALSE]
heatmap_mat_z <- t(scale(t(heatmap_mat)))
heatmap_mat_z[is.na(heatmap_mat_z)] <- 0

ann_col <- data.frame(
  genotype = meta$genotype,
  diet = meta$diet
)
rownames(ann_col) <- meta$sample

ann_colors <- list(
  genotype = geno_cols,
  diet = diet_cols
)

draw_pheatmap_plain(
  mat = heatmap_mat_z,
  title_text = "Global heatmap: top variable genes",
  file_png = file.path(outdir, "Heatmap", "Global_top_variable_genes_heatmap.png"),
  file_pdf = file.path(outdir, "Heatmap", "Global_top_variable_genes_heatmap.pdf"),
  width_png = 1800,
  height_png = 2200,
  res_png = 220,
  width_pdf = 10,
  height_pdf = 12,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  labels_row = rownames(heatmap_mat_z),
  fontsize_row = 8,
  fontsize_col = 10,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA
)

# -----------------------------
# 20. Objective interaction summaries and plots
# -----------------------------
interaction_names <- c(
  "Interaction_Slc26a7KO_vs_WT_HID_response",
  "Interaction_Slc5a5KO_vs_WT_HID_response"
)

interaction_summary_df <- all_summaries_df[all_summaries_df$contrast %in% interaction_names, , drop = FALSE]
write.csv(
  interaction_summary_df,
  file = file.path(outdir, "Interaction_summary", "interaction_summary.csv"),
  row.names = FALSE
)

# Barplot: DEG counts across all contrasts
deg_bar_df <- all_summaries_df
deg_bar_df$contrast <- factor(deg_bar_df$contrast, levels = deg_bar_df$contrast)

p_deg <- ggplot(deg_bar_df, aes(x = contrast, y = QValue_lt_0.05_abslogFC_gt_1)) +
  geom_col(fill = "grey40") +
  coord_flip() +
  scale_x_discrete(labels = function(x) as_plotmath_expression(x)) +
  labs(
    title = "DEG counts across contrasts",
    x = "",
    y = "Number of DEGs (|log2FC| > 1, Q < 0.05)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    axis.text = element_text(color = "black")
  )

ggsave(file.path(outdir, "Interaction_summary", "DEG_counts_all_contrasts.png"),
       p_deg, width = 9, height = 6.8, dpi = 320)
ggsave(file.path(outdir, "Interaction_summary", "DEG_counts_all_contrasts.pdf"),
       p_deg, width = 9, height = 6.8)

# Interaction top genes dot plot
for (iname in interaction_names) {
  res <- all_results_full[[iname]]
  df <- res
  df$gene <- df$track_id
  df$minusLog10Q <- -log10(pmax(df$QValue, 1e-300))
  df <- df[order(df$QValue, -abs(df$logFC)), , drop = FALSE]
  top_df <- head(df, 20)
  if (nrow(top_df) > 0) {
    top_df$gene <- factor(top_df$gene, levels = rev(top_df$gene))
    p_top <- ggplot(top_df, aes(x = logFC, y = gene, size = minusLog10Q, color = logFC)) +
      geom_point(alpha = 0.9) +
      scale_color_gradient2(low = "#3C78D8", mid = "grey65", high = "#D6604D", midpoint = 0) +
      labs(
        title = paste0(iname, ": top interaction genes"),
        x = "Interaction log2FC",
        y = ""
      ) +
      scale_y_discrete(labels = function(x) parse(text = italic_gene_label(x))) +
      theme_bw(base_size = 14) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black")
      )
    ggsave(file.path(outdir, "Interaction_summary", paste0(iname, "_top_interaction_genes.png")),
           p_top, width = 8.8, height = 7.5, dpi = 320)
    ggsave(file.path(outdir, "Interaction_summary", paste0(iname, "_top_interaction_genes.pdf")),
           p_top, width = 8.8, height = 7.5)
  }
}

# WT vs KO HID-response scatter for intuitive interaction assessment
make_delta_scatter <- function(wt_name, ko_name, outfile_prefix, title_text) {
  df_wt <- all_results_full[[wt_name]]
  df_ko <- all_results_full[[ko_name]]
  
  common_genes <- intersect(rownames(df_wt), rownames(df_ko))
  if (length(common_genes) == 0) return(NULL)
  
  scatter_df <- data.frame(
    gene = normalize_mouse_gene_case(common_genes),
    WT_logFC = df_wt[common_genes, "logFC"],
    KO_logFC = df_ko[common_genes, "logFC"],
    WT_Q = df_wt[common_genes, "QValue"],
    KO_Q = df_ko[common_genes, "QValue"],
    stringsAsFactors = FALSE
  )
  
  scatter_df$is_target <- scatter_df$gene %in% target_genes_mouse_style
  
  p <- ggplot(scatter_df, aes(x = WT_logFC, y = KO_logFC)) +
    geom_point(color = "grey70", alpha = 0.65, size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red3") +
    geom_point(
      data = scatter_df[scatter_df$is_target, , drop = FALSE],
      shape = 21, fill = "gold", color = "black", size = 3.2, stroke = 0.7
    ) +
    geom_label_repel(
      data = scatter_df[scatter_df$is_target, , drop = FALSE],
      aes(label = italic_gene_label(gene)),
      parse = TRUE,
      show.legend = FALSE,
      size = 3.8,
      max.overlaps = 100,
      box.padding = 0.35,
      point.padding = 0.25,
      label.size = 0.2
    ) +
    labs(
      title = title_text,
      x = "WT HID response (log2FC: HID vs ND)",
      y = "KO HID response (log2FC: HID vs ND)"
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )
  
  ggsave(paste0(outfile_prefix, ".png"), p, width = 8.2, height = 6.8, dpi = 320)
  ggsave(paste0(outfile_prefix, ".pdf"), p, width = 8.2, height = 6.8)
  write.csv(scatter_df, paste0(outfile_prefix, "_data.csv"), row.names = FALSE)
}

make_delta_scatter(
  wt_name = "WT_HID_vs_ND",
  ko_name = "Slc26a7KO_HID_vs_ND",
  outfile_prefix = file.path(outdir, "Interaction_summary", "WT_vs_Slc26a7KO_HID_response_scatter"),
  title_text = "WT vs Slc26a7KO HID response"
)

make_delta_scatter(
  wt_name = "WT_HID_vs_ND",
  ko_name = "Slc5a5KO_HID_vs_ND",
  outfile_prefix = file.path(outdir, "Interaction_summary", "WT_vs_Slc5a5KO_HID_response_scatter"),
  title_text = "WT vs Slc5a5KO HID response"
)

# Focused target-gene summary table across key contrasts
key_contrasts <- c(
  "WT_HID_vs_ND",
  "Slc26a7KO_HID_vs_ND",
  "Slc5a5KO_HID_vs_ND",
  "Slc26a7KO_vs_WT_at_ND",
  "Slc5a5KO_vs_WT_at_ND",
  "Slc26a7KO_vs_WT_at_HID",
  "Slc5a5KO_vs_WT_at_HID",
  "Interaction_Slc26a7KO_vs_WT_HID_response",
  "Interaction_Slc5a5KO_vs_WT_HID_response"
)

target_summary_list <- list()
for (nm in key_contrasts) {
  tmp <- all_results_full[[nm]]
  tmp$gene_symbol <- normalize_mouse_gene_case(tmp$track_id)
  tmp2 <- tmp[tmp$gene_symbol %in% target_genes_mouse_style,
              c("gene_symbol", "logFC", "LR", "PValue", "QValue", "Significance")]
  if (nrow(tmp2) > 0) {
    tmp2$contrast <- nm
    target_summary_list[[nm]] <- tmp2[, c("contrast", "gene_symbol", "logFC", "LR", "PValue", "QValue", "Significance")]
  }
}
if (length(target_summary_list) > 0) {
  target_summary_df <- do.call(rbind, target_summary_list)
  write.csv(
    target_summary_df,
    file = file.path(outdir, "Interaction_summary", "target_genes_summary_across_contrasts.csv"),
    row.names = FALSE
  )
}


# -----------------------------
# 21. Combined target-gene expression plots across genotypes
# -----------------------------
plot_combined_target_expression_all_genotypes <- function(expr_mat,
                                                          meta,
                                                          result_list,
                                                          genes_use = target_genes_mouse_style,
                                                          out_prefix,
                                                          q_cutoff = 0.05,
                                                          y_limits = NULL) {
  genes_use <- intersect(genes_use, rownames(expr_mat))
  if (length(genes_use) == 0) {
    message("No target genes found in expression matrix for combined plot.")
    return(NULL)
  }
  
  plot_df <- data.frame(
    gene = rep(genes_use, times = ncol(expr_mat)),
    sample = rep(colnames(expr_mat), each = length(genes_use)),
    expression = as.vector(expr_mat[genes_use, colnames(expr_mat), drop = FALSE]),
    stringsAsFactors = FALSE
  )
  plot_df$genotype <- meta[plot_df$sample, "genotype"]
  plot_df$diet <- meta[plot_df$sample, "diet"]
  plot_df$genotype_label <- factor(
    genotype_pretty(plot_df$genotype),
    levels = c("WT", "Slc5a5KO", "Slc26a7KO")
  )
  plot_df$diet <- factor(plot_df$diet, levels = c("ND", "HID"))
  plot_df$gene <- factor(plot_df$gene, levels = genes_use)
  
  mean_df <- aggregate(
    expression ~ gene + diet + genotype_label,
    data = plot_df,
    FUN = mean
  )
  
  anno_list <- list()
  contrast_map <- c(
    "WT" = "WT_HID_vs_ND",
    "Slc5a5KO" = "Slc5a5KO_HID_vs_ND",
    "Slc26a7KO" = "Slc26a7KO_HID_vs_ND"
  )
  for (gname in names(contrast_map)) {
    cname <- contrast_map[[gname]]
    if (!cname %in% names(result_list)) next
    tmp <- result_list[[cname]]
    if (nrow(tmp) == 0) next
    tmp$gene_symbol <- normalize_mouse_gene_case(rownames(tmp))
    tmp <- tmp[tmp$gene_symbol %in% genes_use & !is.na(tmp$QValue) & tmp$QValue < q_cutoff, , drop = FALSE]
    if (nrow(tmp) == 0) next
    anno_list[[gname]] <- data.frame(
      gene = tmp$gene_symbol,
      genotype_label = gname,
      label_expr = build_anno_label_expr(gname, tmp$logFC, tmp$QValue),
      stringsAsFactors = FALSE
    )
  }
  anno_df <- if (length(anno_list) > 0) do.call(rbind, anno_list) else NULL
  
  gene_ymax <- aggregate(expression ~ gene, data = plot_df, FUN = max)
  colnames(gene_ymax)[2] <- "panel_ymax"
  if (!is.null(anno_df) && nrow(anno_df) > 0) {
    anno_df <- merge(anno_df, gene_ymax, by = "gene", all.x = TRUE)
    anno_df$x <- 0.82 + (match(anno_df$genotype_label, c("WT", "Slc5a5KO", "Slc26a7KO")) - 1) * 0.34
    anno_df$y <- anno_df$panel_ymax + 0.6
  }
  
  dodge_w <- 0.52
  base_size <- 19
  if (is.null(y_limits)) {
    ymax <- max(plot_df$expression, na.rm = TRUE)
    if (!is.null(anno_df) && nrow(anno_df) > 0) ymax <- max(ymax, anno_df$y, na.rm = TRUE)
    y_limits <- c(floor(min(plot_df$expression, na.rm = TRUE)), ceiling(ymax + 0.4))
  }
  
  p <- ggplot(plot_df, aes(x = diet, y = expression, color = genotype_label)) +
    geom_boxplot(
      aes(group = interaction(diet, genotype_label)),
      position = position_dodge(width = dodge_w),
      width = 0.46,
      outlier.shape = NA,
      fill = NA,
      linewidth = 0.9,
      show.legend = FALSE
    ) +
    geom_point(
      aes(shape = diet, group = interaction(diet, genotype_label)),
      position = position_jitterdodge(jitter.width = 0.06, dodge.width = dodge_w),
      size = 3.4,
      alpha = 0.95,
      stroke = 0.2
    ) +
    geom_point(
      data = mean_df,
      inherit.aes = FALSE,
      aes(x = diet, y = expression, color = genotype_label, group = genotype_label),
      position = position_dodge(width = dodge_w),
      shape = 23,
      fill = "white",
      size = 4.2,
      stroke = 1.1,
      show.legend = FALSE
    ) +
    geom_text(
      data = anno_df,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label_expr, color = genotype_label),
      parse = TRUE,
      size = 3.7,
      lineheight = 0.95,
      hjust = 0,
      vjust = 1,
      show.legend = FALSE
    ) +
    facet_wrap(~ gene, scales = "fixed", labeller = facet_gene_labeller) +
    scale_color_manual(
      values = c("WT" = geno_cols[["WT"]], "Slc5a5KO" = geno_cols[["Slc5a5_KO"]], "Slc26a7KO" = geno_cols[["Slc26a7_KO"]]),
      labels = genotype_label_expr(c("WT", "Slc5a5KO", "Slc26a7KO"))
    ) +
    scale_shape_manual(values = c("ND" = 16, "HID" = 17)) +
    scale_y_continuous(limits = y_limits, expand = expansion(mult = c(0.02, 0.08))) +
    guides(
      shape = guide_legend(order = 1, title = NULL, override.aes = list(color = "black", size = 4)),
      color = guide_legend(order = 2, title = NULL, override.aes = list(shape = 22, fill = "white", size = 4))
    ) +
    labs(
      title = "WT / Slc5a5KO / Slc26a7KO target genes on the same figure",
      subtitle = "Fixed y-scale across all facets; labels shown only for Q < 0.05",
      x = NULL,
      y = "log2(CPM + 1)"
    ) +
    theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 4),
      plot.subtitle = element_text(hjust = 0.5, size = base_size),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title.y = element_text(face = "bold", size = base_size + 1),
      axis.text = element_text(color = "black", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      legend.key = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey85"),
      plot.margin = margin(14, 14, 14, 14)
    )
  
  ggsave(paste0(out_prefix, ".png"), p, width = 16, height = 11, dpi = 320)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 16, height = 11)
  write.csv(plot_df, paste0(out_prefix, "_plot_data.csv"), row.names = FALSE)
  invisible(p)
}

plot_common_target_genes_across_all_genotypes <- function(expr_mat,
                                                          meta,
                                                          result_list,
                                                          q_cutoff = 0.05,
                                                          out_prefix,
                                                          y_limits = NULL) {
  contrast_names <- c("WT_HID_vs_ND", "Slc5a5KO_HID_vs_ND", "Slc26a7KO_HID_vs_ND")
  sig_lists <- lapply(contrast_names, function(nm) {
    if (!nm %in% names(result_list)) return(character(0))
    tmp <- result_list[[nm]]
    normalize_mouse_gene_case(rownames(tmp)[!is.na(tmp$QValue) & tmp$QValue < q_cutoff])
  })
  common_genes <- Reduce(intersect, sig_lists)
  common_genes <- common_genes[common_genes %in% rownames(expr_mat)]
  common_genes <- common_genes[common_genes %in% target_genes_mouse_style | common_genes %in% common_genes]
  if (length(common_genes) == 0) {
    message("No common significant genes found across WT / Slc5a5KO / Slc26a7KO.")
    return(NULL)
  }
  plot_combined_target_expression_all_genotypes(
    expr_mat = expr_mat,
    meta = meta,
    result_list = result_list,
    genes_use = common_genes,
    out_prefix = out_prefix,
    q_cutoff = q_cutoff,
    y_limits = y_limits
  )
}

plot_combined_target_expression_all_genotypes(
  expr_mat = logCPM,
  meta = meta,
  result_list = all_results_full,
  genes_use = target_genes_mouse_style,
  out_prefix = file.path(outdir, "Interaction_summary", "Combined_target_expression_facetplot_fixedY_allGenotypes"),
  q_cutoff = q_cutoff,
  y_limits = c(-1, 22)
)

plot_common_target_genes_across_all_genotypes(
  expr_mat = logCPM,
  meta = meta,
  result_list = all_results_full,
  q_cutoff = q_cutoff,
  out_prefix = file.path(outdir, "Interaction_summary", "Combined_commonTargetGenes_fixedY_allGenotypes"),
  y_limits = c(-1, 22)
)

# -----------------------------
# 21. Dispersion summary collector
# -----------------------------
collect_dispersion_summaries <- function(dir_path) {
  files <- list.files(dir_path, pattern = "_summary\\.csv$", full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) return(NULL)
  lst <- lapply(files, function(f) {
    x <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    x
  })
  lst <- Filter(Negate(is.null), lst)
  if (length(lst) == 0) return(NULL)
  do.call(rbind, lst)
}

disp_sum_all <- collect_dispersion_summaries(file.path(outdir, "Dispersion"))
if (!is.null(disp_sum_all)) {
  write.csv(
    disp_sum_all,
    file = file.path(outdir, "Dispersion", "all_dispersion_summaries_combined.csv"),
    row.names = FALSE
  )
}

# -----------------------------
# 22. Readme for interpretation
# -----------------------------
readme_lines <- c(
  "edgeR integrated RNA-seq output summary",
  "",
  "[QC]",
  "- metadata_used.csv : inferred sample annotation",
  "- filtering_summary.tsv : number of genes before/after filtering",
  "- normalized_CPM.tsv : normalized CPM matrix",
  "- logCPM_TMM_filtered.tsv : logCPM matrix used in PCA/heatmap/dispersion",
  "- BCV_plot : biological coefficient of variation plot",
  "- MDS_plot : sample-level multidimensional scaling plot",
  "",
  "[PCA]",
  "- PCA_all_filtered_genes : PCA using all filtered genes",
  "- PCA_top_variable_genes : PCA using top variable genes",
  "",
  "[DEG_tables / Volcano / MAplot / Heatmap]",
  "- For each contrast, full DEG table, summary table, volcano plot, MA plot, and top-ranked heatmap are generated",
  "- DEG definition used in summaries/plots: QValue < q_cutoff and |logFC| > logfc_cutoff",
  "",
  "[Main_effects]",
  "- Main effects from additive model (~ genotype + diet)",
  "",
  "[Interaction_summary]",
  "- interaction_summary.csv : summary of interaction contrasts",
  "- DEG_counts_all_contrasts : barplot of DEG counts across contrasts",
  "- top_interaction_genes : dotplot of top interaction genes",
  "- WT_vs_*_HID_response_scatter : scatter showing WT vs KO HID responses",
  "- target_genes_summary_across_contrasts.csv : requested target genes across key contrasts",
  "",
  "[Dispersion]",
  "- HID_genotype : genotype-wise within-group variability under HID only",
  "- ND_genotype : genotype-wise within-group variability under ND only",
  "- all6groups : variability across all genotype*diet groups",
  "- distance_to_centroid plot : larger y means larger within-group variability",
  "- betadisper plot : PCoA-like plot showing group centroids and distances",
  "- summary.csv : ANOVA and permutation statistics",
  "- TukeyHSD.csv : pairwise post-hoc comparisons",
  "- *_statistics_full.txt : full statistics text export for each dispersion analysis",
  "- Figures display only significant statistics to avoid covering the graph",
  "",
  "[Interpretation of dispersion]",
  "- If HID_genotype shows no significant difference, variability under HID is similar across WT / Slc26a7_KO / Slc5a5_KO",
  "- If HID_genotype is significant, one genotype has more heterogeneous HID response than others",
  "- ND_genotype provides baseline variability under control diet",
  "- Compare HID vs ND results together to judge whether one genotype becomes specifically unstable under HID"
)

writeLines(readme_lines, file.path(outdir, "README_results_summary.txt"))

# -----------------------------
# 23. Save session info
# -----------------------------
writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "QC", "sessionInfo.txt")
)

cat("\nAnalysis completed successfully.\n")
cat("Results saved in:", outdir, "\n")

# -----------------------------
# 24. Exact permutation analysis of DEG counts
#     (added without altering the original DEG workflow)
# -----------------------------
dir.create(file.path(outdir, "DEG_count_exact_permutation"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "DEG_count_exact_permutation", "Within_genotype"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "DEG_count_exact_permutation", "Pairwise_genotype"), showWarnings = FALSE, recursive = TRUE)

run_two_group_deg_same_style <- function(count_mat_sub,
                                         group_labels,
                                         q_cutoff = 0.05,
                                         logfc_cutoff = 1) {
  group_labels <- as.character(group_labels)
  if (!all(c("ND", "HID") %in% unique(group_labels))) {
    stop("Both ND and HID are required in run_two_group_deg_same_style().")
  }

  group_factor <- factor(group_labels, levels = c("ND", "HID"))
  y_sub <- DGEList(counts = count_mat_sub)
  keep_sub <- filterByExpr(y_sub, group = group_factor)
  y_sub <- y_sub[keep_sub, , keep.lib.sizes = FALSE]
  y_sub <- calcNormFactors(y_sub)

  design_sub <- model.matrix(~ group_factor)
  y_sub <- estimateGLMCommonDisp(y_sub, design_sub)
  y_sub <- estimateGLMTrendedDisp(y_sub, design_sub)
  y_sub <- estimateGLMTagwiseDisp(y_sub, design_sub)
  fit_sub <- glmFit(y_sub, design_sub)
  lrt_sub <- glmLRT(fit_sub, coef = 2)

  tab_sub <- lrt_sub$table
  qv_sub <- calc_qvalue_safe(tab_sub$PValue)

  out_sub <- data.frame(
    track_id = normalize_mouse_gene_case(rownames(tab_sub)),
    logFC = as.numeric(tab_sub$logFC),
    logCPM = as.numeric(tab_sub$logCPM),
    LR = as.numeric(tab_sub$LR),
    PValue = as.numeric(tab_sub$PValue),
    QValue = as.numeric(qv_sub),
    stringsAsFactors = FALSE,
    row.names = rownames(tab_sub)
  )

  out_sub$DEG <- !is.na(out_sub$QValue) & out_sub$QValue < q_cutoff & abs(out_sub$logFC) > logfc_cutoff

  list(
    deg_count = sum(out_sub$DEG, na.rm = TRUE),
    full_table = out_sub,
    filtered_gene_n = nrow(out_sub)
  )
}

make_exact_unique_labelings <- function(group_labels, hid_label = "HID") {
  n <- length(group_labels)
  n_hid <- sum(group_labels == hid_label)
  idx <- seq_len(n)
  cmb <- combn(idx, n_hid, simplify = FALSE)

  # remove complement duplicates by forcing the first sample to be in HID set
  cmb <- Filter(function(z) 1 %in% z, cmb)

  out <- lapply(cmb, function(hid_idx) {
    lab <- rep("ND", n)
    lab[hid_idx] <- "HID"
    lab
  })
  out
}

plot_exact_perm_hist <- function(null_counts, observed_count, title_text, subtitle_text = NULL) {
  df <- data.frame(DEG_count = null_counts)
  ggplot(df, aes(x = DEG_count)) +
    geom_histogram(bins = min(30, max(10, length(unique(df$DEG_count)))), fill = "grey80", color = "black") +
    geom_vline(xintercept = observed_count, linetype = "dashed", linewidth = 1) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = "DEG count under exact relabeling",
      y = "Frequency"
    ) +
    theme_bw(base_size = 13)
}

plot_pairwise_null_box <- function(null_diff_df, observed_diff, title_text, ylab = "Null DEG-count difference") {
  ggplot(null_diff_df, aes(x = comparison, y = null_diff)) +
    geom_boxplot(fill = "grey85", color = "black", width = 0.45, outlier.size = 0.7) +
    geom_jitter(width = 0.12, alpha = 0.18, size = 0.8) +
    geom_hline(yintercept = observed_diff, linetype = "dashed", linewidth = 1) +
    labs(
      title = title_text,
      subtitle = paste0("Dashed line = observed difference: ", observed_diff),
      x = NULL,
      y = ylab
    ) +
    theme_bw(base_size = 13)
}

perm_target_contrasts <- c("WT_HID_vs_ND", "Slc26a7KO_HID_vs_ND", "Slc5a5KO_HID_vs_ND")
missing_perm_targets <- setdiff(perm_target_contrasts, all_summaries_df$contrast)
if (length(missing_perm_targets) > 0) {
  stop("Missing expected contrasts for exact permutation analysis: ",
       paste(missing_perm_targets, collapse = ", "))
}

perm_genotype_map <- c(
  "WT_HID_vs_ND" = "WT",
  "Slc26a7KO_HID_vs_ND" = "Slc26a7_KO",
  "Slc5a5KO_HID_vs_ND" = "Slc5a5_KO"
)

within_perm_summary <- list()
within_perm_tables <- list()

for (contrast_nm in perm_target_contrasts) {
  genotype_internal <- unname(perm_genotype_map[[contrast_nm]])
  genotype_pretty_nm <- plain_genotype_label(genotype_internal)

  meta_g <- meta[meta$genotype == genotype_internal, , drop = FALSE]
  meta_g <- droplevels(meta_g)

  if (!all(c("ND", "HID") %in% unique(as.character(meta_g$diet)))) {
    stop("Genotype ", genotype_pretty_nm, " does not contain both ND and HID samples.")
  }

  count_mat_g <- counts[, rownames(meta_g), drop = FALSE]
  observed_from_main <- all_summaries_df$QValue_lt_0.05_abslogFC_gt_1[match(contrast_nm, all_summaries_df$contrast)]

  exact_labels <- make_exact_unique_labelings(as.character(meta_g$diet), hid_label = "HID")
  exact_counts <- numeric(length(exact_labels))
  exact_details <- vector("list", length(exact_labels))

  for (i in seq_along(exact_labels)) {
    res_i <- run_two_group_deg_same_style(
      count_mat_sub = count_mat_g,
      group_labels = exact_labels[[i]],
      q_cutoff = q_cutoff,
      logfc_cutoff = logfc_cutoff
    )
    exact_counts[i] <- res_i$deg_count
    exact_details[[i]] <- data.frame(
      genotype = genotype_pretty_nm,
      permutation_id = i,
      sample = rownames(meta_g),
      assigned_diet = exact_labels[[i]],
      stringsAsFactors = FALSE
    )
  }

  empirical_p_one_sided <- (sum(exact_counts >= observed_from_main) + 1) / (length(exact_counts) + 1)
  empirical_p_two_sided_centered <- (sum(abs(exact_counts - median(exact_counts)) >= abs(observed_from_main - median(exact_counts))) + 1) / (length(exact_counts) + 1)

  within_perm_summary[[contrast_nm]] <- data.frame(
    contrast = contrast_nm,
    genotype = genotype_pretty_nm,
    observed_deg_count_main_analysis = observed_from_main,
    exact_null_mean = mean(exact_counts),
    exact_null_median = median(exact_counts),
    exact_null_sd = sd(exact_counts),
    exact_null_min = min(exact_counts),
    exact_null_max = max(exact_counts),
    n_exact_unique_relabelings = length(exact_counts),
    empirical_p_one_sided = empirical_p_one_sided,
    empirical_p_two_sided_centered = empirical_p_two_sided_centered,
    stringsAsFactors = FALSE
  )

  write.csv(
    data.frame(permutation_id = seq_along(exact_counts), null_deg_count = exact_counts),
    file = file.path(outdir, "DEG_count_exact_permutation", "Within_genotype",
                     paste0(genotype_pretty_nm, "_exact_null_DEG_counts.csv")),
    row.names = FALSE
  )

  write.csv(
    do.call(rbind, exact_details),
    file = file.path(outdir, "DEG_count_exact_permutation", "Within_genotype",
                     paste0(genotype_pretty_nm, "_exact_null_labelings.csv")),
    row.names = FALSE
  )

  p_hist <- plot_exact_perm_hist(
    null_counts = exact_counts,
    observed_count = observed_from_main,
    title_text = paste0(genotype_pretty_nm, " HID vs ND: exact permutation of DEG count"),
    subtitle_text = paste0("Observed (main analysis) = ", observed_from_main,
                           "; exact unique relabelings = ", length(exact_counts),
                           "; one-sided p = ", format(empirical_p_one_sided, digits = 3))
  )

  ggsave(
    filename = file.path(outdir, "DEG_count_exact_permutation", "Within_genotype",
                         paste0(genotype_pretty_nm, "_exact_permutation_histogram.png")),
    plot = p_hist, width = 7.2, height = 5.2, dpi = 320
  )
  ggsave(
    filename = file.path(outdir, "DEG_count_exact_permutation", "Within_genotype",
                         paste0(genotype_pretty_nm, "_exact_permutation_histogram.pdf")),
    plot = p_hist, width = 7.2, height = 5.2
  )

  within_perm_tables[[genotype_pretty_nm]] <- exact_counts
}

within_perm_summary_df <- do.call(rbind, within_perm_summary)
write.csv(
  within_perm_summary_df,
  file = file.path(outdir, "DEG_count_exact_permutation", "Within_genotype", "within_genotype_exact_permutation_summary.csv"),
  row.names = FALSE
)

observed_deg_bar_df <- within_perm_summary_df
observed_deg_bar_df$genotype <- factor(observed_deg_bar_df$genotype, levels = c("WT", "Slc26a7KO", "Slc5a5KO"))

p_obs_deg <- ggplot(observed_deg_bar_df, aes(x = genotype, y = observed_deg_count_main_analysis)) +
  geom_col(fill = "grey65", color = "black", width = 0.7) +
  geom_text(aes(label = observed_deg_count_main_analysis), vjust = -0.3, size = 4.2) +
  scale_x_discrete(labels = genotype_label_expr(levels(observed_deg_bar_df$genotype))) +
  labs(
    title = "Observed DEG counts from the main edgeR analysis",
    subtitle = "HID vs ND within each genotype",
    x = NULL,
    y = "Number of DEGs (|log2FC| > 1, Q < 0.05)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    axis.text = element_text(color = "black")
  )

ggsave(
  filename = file.path(outdir, "DEG_count_exact_permutation", "observed_DEG_counts_main_analysis.png"),
  plot = p_obs_deg, width = 6.8, height = 5.0, dpi = 320
)
ggsave(
  filename = file.path(outdir, "DEG_count_exact_permutation", "observed_DEG_counts_main_analysis.pdf"),
  plot = p_obs_deg, width = 6.8, height = 5.0
)

pairwise_defs <- list(
  c("WT", "Slc26a7KO"),
  c("WT", "Slc5a5KO"),
  c("Slc5a5KO", "Slc26a7KO")
)

pairwise_summary_list <- list()

for (cmp in pairwise_defs) {
  g1 <- cmp[1]
  g2 <- cmp[2]
  obs1 <- within_perm_summary_df$observed_deg_count_main_analysis[match(g1, within_perm_summary_df$genotype)]
  obs2 <- within_perm_summary_df$observed_deg_count_main_analysis[match(g2, within_perm_summary_df$genotype)]
  observed_diff <- obs1 - obs2

  null1 <- within_perm_tables[[g1]]
  null2 <- within_perm_tables[[g2]]
  null_grid <- expand.grid(null1 = null1, null2 = null2)
  null_grid$null_diff <- null_grid$null1 - null_grid$null2

  p_two_sided <- (sum(abs(null_grid$null_diff) >= abs(observed_diff)) + 1) / (nrow(null_grid) + 1)

  cmp_name <- paste0(g1, "_vs_", g2)
  pairwise_summary_list[[cmp_name]] <- data.frame(
    comparison = cmp_name,
    genotype1 = g1,
    genotype2 = g2,
    observed_deg1 = obs1,
    observed_deg2 = obs2,
    observed_diff = observed_diff,
    null_mean_diff = mean(null_grid$null_diff),
    null_median_diff = median(null_grid$null_diff),
    null_sd_diff = sd(null_grid$null_diff),
    n_null_pairs = nrow(null_grid),
    empirical_p_two_sided = p_two_sided,
    stringsAsFactors = FALSE
  )

  write.csv(
    null_grid,
    file = file.path(outdir, "DEG_count_exact_permutation", "Pairwise_genotype",
                     paste0(cmp_name, "_exact_null_difference_grid.csv")),
    row.names = FALSE
  )

  p_pair <- plot_pairwise_null_box(
    null_diff_df = data.frame(comparison = cmp_name, null_diff = null_grid$null_diff),
    observed_diff = observed_diff,
    title_text = paste0(cmp_name, ": exact null distribution of DEG-count difference")
  )

  ggsave(
    filename = file.path(outdir, "DEG_count_exact_permutation", "Pairwise_genotype",
                         paste0(cmp_name, "_exact_null_difference_boxplot.png")),
    plot = p_pair, width = 7.4, height = 5.3, dpi = 320
  )
  ggsave(
    filename = file.path(outdir, "DEG_count_exact_permutation", "Pairwise_genotype",
                         paste0(cmp_name, "_exact_null_difference_boxplot.pdf")),
    plot = p_pair, width = 7.4, height = 5.3
  )
}

pairwise_summary_df <- do.call(rbind, pairwise_summary_list)
pairwise_summary_df$BH_FDR <- p.adjust(pairwise_summary_df$empirical_p_two_sided, method = "BH")
write.csv(
  pairwise_summary_df,
  file = file.path(outdir, "DEG_count_exact_permutation", "Pairwise_genotype", "pairwise_exact_permutation_summary.csv"),
  row.names = FALSE
)

perm_readme <- c(
  "DEG count exact permutation analysis (added section)",
  "",
  "[Purpose]",
  "- To evaluate whether the observed DEG counts for WT_HID_vs_ND, Slc26a7KO_HID_vs_ND, and Slc5a5KO_HID_vs_ND are larger than expected under exact within-genotype relabeling of HID/ND.",
  "- To compare DEG-count differences between genotypes using exact null distributions derived from all pairwise combinations of genotype-specific null DEG counts.",
  "",
  "[Important note]",
  "- The original main edgeR workflow is unchanged. The observed DEG counts used here are taken directly from the original main-analysis summary table (all_contrasts_summary.csv).",
  "- The permutation module is an additional analysis and does not overwrite any original outputs.",
  "",
  "[Within_genotype]",
  "- *_exact_null_DEG_counts.csv : null DEG counts for each exact unique relabeling within genotype",
  "- *_exact_null_labelings.csv : exact relabeling assignments",
  "- *_exact_permutation_histogram : histogram with observed DEG count shown as dashed line",
  "- within_genotype_exact_permutation_summary.csv : observed DEG counts and empirical p-values",
  "",
  "[Pairwise_genotype]",
  "- *_exact_null_difference_grid.csv : exact null grid of DEG-count differences between two genotypes",
  "- *_exact_null_difference_boxplot : boxplot of null differences with observed difference shown as dashed line",
  "- pairwise_exact_permutation_summary.csv : empirical two-sided p-values and BH-FDR",
  "",
  "[Interpretation]",
  "- Small one-sided p-value within genotype: observed DEG count is larger than expected under exact relabeling.",
  "- Small pairwise p-value: observed DEG-count difference between genotypes is larger than expected from the genotype-specific exact null distributions."
)
writeLines(perm_readme, file.path(outdir, "DEG_count_exact_permutation", "README_exact_permutation.txt"))

