# =========================================================
# Revised Figure 6 outputs for Scientific Reports revision
# - Figure 6a-c volcano plots: label original 8 thyroid genes plus
#   reviewer-requested genes Tshr, Cftr, Clcn5, and Ano1.
# - Figure 6h: combined expression plot including all 12 genes.
# - Interaction ("difference of differences") significance for the
#   12 genes is summarized and shown when q < 0.05.
# =========================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

out_root <- "Scirep20260804_revision_RNAseq"
res_dir <- file.path(out_root, "results")
outdir <- file.path(res_dir, "figure6_revised_12genes")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

q_cutoff <- 0.05
logfc_cutoff <- 1

original_target_genes <- c("Duox2", "Duoxa2", "Iyd", "Slc26a4", "Slc26a7", "Slc5a5", "Tg", "Tpo")
reviewer_target_genes <- c("Tshr", "Cftr", "Clcn5", "Ano1")
target_genes_12 <- c(original_target_genes, reviewer_target_genes)

within_contrasts <- c("WT_HID_vs_ND", "Slc5a5KO_HID_vs_ND", "Slc26a7KO_HID_vs_ND")
interaction_contrasts <- c(
  "Interaction_Slc26a7KO_vs_WT_HID_response",
  "Interaction_Slc5a5KO_vs_WT_HID_response",
  "Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response"
)

contrast_labels <- c(
  "WT_HID_vs_ND" = "WT",
  "Slc5a5KO_HID_vs_ND" = "Slc5a5KO",
  "Slc26a7KO_HID_vs_ND" = "Slc26a7KO",
  "Interaction_Slc26a7KO_vs_WT_HID_response" = "Interaction: Slc26a7KO vs WT",
  "Interaction_Slc5a5KO_vs_WT_HID_response" = "Interaction: Slc5a5KO vs WT",
  "Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response" = "Interaction: Slc26a7KO vs Slc5a5KO"
)

genotype_cols <- c(
  "WT" = "#4D4D4D",
  "Slc5a5KO" = "#4C72B0",
  "Slc26a7KO" = "#C44E52"
)

diet_shape_map <- c("ND" = 16, "HID" = 17)
genotype_dodge_offsets <- c("WT" = -0.22, "Slc5a5KO" = 0, "Slc26a7KO" = 0.22)

format_q <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < 1e-4, formatC(x, format = "e", digits = 2), sprintf("%.4f", x)))
}

format_fc <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.2f", x))
}

sig_stars <- function(q) {
  ifelse(
    is.na(q), "",
    ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "")))
  )
}

italic_gene_label <- function(x) {
  x <- as.character(x)
  sprintf("italic('%s')", gsub("'", "\\\\'", x))
}

read_res <- function(contrast_name) {
  f <- file.path(res_dir, "tables", paste0(contrast_name, "_edgeR_full_results.csv"))
  if (!file.exists(f)) stop("Missing result table: ", f)
  read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
}

all_res <- lapply(c(within_contrasts, interaction_contrasts), read_res)
names(all_res) <- c(within_contrasts, interaction_contrasts)

normalize_mouse_gene_case <- function(x) {
  x <- as.character(x)
  ifelse(
    grepl("^[A-Za-z][A-Za-z0-9]*$", x),
    paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x)))),
    x
  )
}

plot_volcano_12genes <- function(res, contrast_name, panel_label) {
  df <- res
  df$gene_display <- normalize_mouse_gene_case(df$gene)
  df$minusLog10Q <- -log10(pmax(df$QValue, 1e-300))
  df$Significance <- "NS"
  df$Significance[df$QValue < q_cutoff & df$logFC >= logfc_cutoff] <- "Up"
  df$Significance[df$QValue < q_cutoff & df$logFC <= -logfc_cutoff] <- "Down"
  df$is_target12 <- df$gene_display %in% target_genes_12

  target_df <- df[df$is_target12, , drop = FALSE]
  bg_df <- df[!df$Significance %in% c("Up", "Down"), , drop = FALSE]
  sig_df <- df[df$Significance %in% c("Up", "Down"), , drop = FALSE]

  p <- ggplot() +
    geom_point(data = bg_df, aes(x = logFC, y = minusLog10Q), color = "grey75", size = 1.6, alpha = 0.8) +
    geom_point(data = sig_df[sig_df$Significance == "Down", ], aes(x = logFC, y = minusLog10Q), color = "#3C78D8", size = 1.8, alpha = 0.9) +
    geom_point(data = sig_df[sig_df$Significance == "Up", ], aes(x = logFC, y = minusLog10Q), color = "#D6604D", size = 1.8, alpha = 0.9) +
    geom_point(
      data = target_df,
      aes(x = logFC, y = minusLog10Q),
      shape = 21, fill = "gold", color = "black", stroke = 0.7, size = 3.3
    ) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(q_cutoff), linetype = "dashed", color = "grey40") +
    geom_label_repel(
      data = target_df,
      aes(x = logFC, y = minusLog10Q, label = italic_gene_label(gene_display)),
      parse = TRUE,
      show.legend = FALSE,
      size = 4.4,
      max.overlaps = Inf,
      min.segment.length = 0,
      box.padding = 0.55,
      point.padding = 0.35,
      label.size = 0.18,
      label.padding = unit(0.10, "lines"),
      force = 5,
      force_pull = 0.7,
      seed = 2607
    ) +
    labs(
      title = paste0(panel_label, " ", contrast_labels[[contrast_name]], " HID vs ND"),
      subtitle = "Labeled genes: original Figure 6 genes plus Tshr, Cftr, Clcn5, and Ano1/TMEM16A",
      x = "log2 Fold Change",
      y = "-log10(Q-value)"
    ) +
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, size = 12),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )

  ggsave(file.path(outdir, paste0("Figure6", panel_label, "_", contrast_name, "_volcano_12genes.png")), p, width = 9.4, height = 7.4, dpi = 360)
  ggsave(file.path(outdir, paste0("Figure6", panel_label, "_", contrast_name, "_volcano_12genes.pdf")), p, width = 9.4, height = 7.4)
  invisible(p)
}

plot_volcano_12genes(all_res[["WT_HID_vs_ND"]], "WT_HID_vs_ND", "a")
plot_volcano_12genes(all_res[["Slc5a5KO_HID_vs_ND"]], "Slc5a5KO_HID_vs_ND", "b")
plot_volcano_12genes(all_res[["Slc26a7KO_HID_vs_ND"]], "Slc26a7KO_HID_vs_ND", "c")

expr_file <- file.path(res_dir, "tables", "normalized_CPM_TMM.tsv")
meta_file <- file.path(res_dir, "tables", "metadata_used.csv")
if (!file.exists(expr_file)) stop("Missing normalized CPM table: ", expr_file)
if (!file.exists(meta_file)) stop("Missing metadata table: ", meta_file)

norm_cpm <- read.delim(expr_file, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_file, row.names = 1, check.names = FALSE)

genes_found <- intersect(target_genes_12, rownames(norm_cpm))
missing_genes <- setdiff(target_genes_12, rownames(norm_cpm))
if (length(missing_genes) > 0) warning("Missing target genes after filtering: ", paste(missing_genes, collapse = ", "))

plot_df <- data.frame(
  gene = rep(genes_found, times = ncol(norm_cpm)),
  sample = rep(colnames(norm_cpm), each = length(genes_found)),
  normalized_CPM = as.vector(as.matrix(norm_cpm[genes_found, , drop = FALSE])),
  stringsAsFactors = FALSE
)
plot_df$log2_CPM_plus_1 <- log2(plot_df$normalized_CPM + 1)
plot_df$genotype <- meta[plot_df$sample, "genotype"]
plot_df$diet <- meta[plot_df$sample, "diet"]
plot_df$genotype_label <- as.character(plot_df$genotype)
plot_df$genotype_label[plot_df$genotype_label == "Slc5a5_KO"] <- "Slc5a5KO"
plot_df$genotype_label[plot_df$genotype_label == "Slc26a7_KO"] <- "Slc26a7KO"
plot_df$genotype_label <- factor(plot_df$genotype_label, levels = c("WT", "Slc5a5KO", "Slc26a7KO"))
plot_df$diet <- factor(plot_df$diet, levels = c("ND", "HID"))
plot_df$gene <- factor(plot_df$gene, levels = target_genes_12)

write.csv(plot_df, file.path(outdir, "Figure6h_12gene_expression_plot_data.csv"), row.names = FALSE)

target_stats <- do.call(rbind, lapply(names(all_res), function(nm) {
  res <- all_res[[nm]]
  sub <- res[match(genes_found, normalize_mouse_gene_case(res$gene)), c("gene", "logFC", "PValue", "FDR", "QValue")]
  sub$gene <- normalize_mouse_gene_case(sub$gene)
  sub$contrast <- nm
  sub$contrast_label <- contrast_labels[nm]
  sub$significant_q_0.05 <- sub$QValue < 0.05
  sub$stars <- sig_stars(sub$QValue)
  sub
}))
write.csv(target_stats, file.path(outdir, "Figure6_12gene_edgeR_within_and_interaction_statistics.csv"), row.names = FALSE)
write.table(target_stats, file.path(outdir, "Figure6_12gene_edgeR_within_and_interaction_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

mean_df <- aggregate(log2_CPM_plus_1 ~ gene + genotype_label + diet, data = plot_df, FUN = mean)
mean_df$gene <- factor(as.character(mean_df$gene), levels = target_genes_12)

within_anno <- target_stats[target_stats$contrast %in% within_contrasts & target_stats$QValue < 0.05, ]
within_anno$genotype_label <- factor(contrast_labels[within_anno$contrast], levels = c("WT", "Slc5a5KO", "Slc26a7KO"))
within_anno$diet <- factor("HID", levels = c("ND", "HID"))
within_anno$label <- paste0(within_anno$genotype_label, "\nFC=", format_fc(within_anno$logFC), "\nQ=", format_q(within_anno$QValue))

gene_ymax <- aggregate(log2_CPM_plus_1 ~ gene, data = plot_df, FUN = max)
colnames(gene_ymax)[2] <- "panel_ymax"
within_anno <- merge(within_anno, gene_ymax, by = "gene", all.x = TRUE)
within_anno$gene <- factor(as.character(within_anno$gene), levels = target_genes_12)
within_anno$geno_rank <- as.integer(within_anno$genotype_label)
within_anno$x <- 0.82 + (within_anno$geno_rank - 1) * 0.34
within_anno$y <- within_anno$panel_ymax + 0.55 + (3 - within_anno$geno_rank) * 0.45

interaction_sig <- target_stats[target_stats$contrast %in% interaction_contrasts & target_stats$QValue < 0.05, ]
interaction_sig$short_contrast <- interaction_sig$contrast
interaction_sig$short_contrast[interaction_sig$short_contrast == "Interaction_Slc26a7KO_vs_WT_HID_response"] <- "Slc26a7KO vs WT"
interaction_sig$short_contrast[interaction_sig$short_contrast == "Interaction_Slc5a5KO_vs_WT_HID_response"] <- "Slc5a5KO vs WT"
interaction_sig$short_contrast[interaction_sig$short_contrast == "Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response"] <- "Slc26a7KO vs Slc5a5KO"

interaction_anno <- aggregate(
  paste0(short_contrast, " ", stars, " Q=", format_q(QValue)) ~ gene,
  data = interaction_sig,
  FUN = paste,
  collapse = "\n"
)
colnames(interaction_anno)[2] <- "label"
if (nrow(interaction_anno) > 0) {
  interaction_anno <- merge(interaction_anno, gene_ymax, by = "gene", all.x = TRUE)
  interaction_anno$gene <- factor(as.character(interaction_anno$gene), levels = target_genes_12)
  interaction_anno$x <- 1.18
  interaction_anno$y <- interaction_anno$panel_ymax + 2.15
}

max_y <- max(plot_df$log2_CPM_plus_1, na.rm = TRUE)
if (nrow(within_anno) > 0) max_y <- max(max_y, within_anno$y, na.rm = TRUE)
if (nrow(interaction_anno) > 0) max_y <- max(max_y, interaction_anno$y, na.rm = TRUE)

p_h <- ggplot(plot_df, aes(x = diet, y = log2_CPM_plus_1, color = genotype_label)) +
  geom_boxplot(
    aes(group = interaction(diet, genotype_label)),
    position = position_dodge(width = 0.64),
    width = 0.48,
    outlier.shape = NA,
    fill = NA,
    linewidth = 0.75
  ) +
  geom_point(
    aes(shape = diet, group = interaction(diet, genotype_label)),
    position = position_jitterdodge(jitter.width = 0.055, dodge.width = 0.64),
    size = 2.8,
    alpha = 0.94
  ) +
  geom_point(
    data = mean_df,
    inherit.aes = FALSE,
    aes(x = diet, y = log2_CPM_plus_1, color = genotype_label, group = genotype_label),
    position = position_dodge(width = 0.64),
    shape = 23,
    fill = "white",
    size = 3.5,
    stroke = 0.85,
    show.legend = FALSE
  )

if (nrow(within_anno) > 0) {
  p_h <- p_h +
    geom_label(
      data = within_anno,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label, color = genotype_label),
      size = 2.2,
      lineheight = 0.88,
      fill = "white",
      alpha = 0.96,
      label.size = 0.15,
      label.padding = unit(0.06, "lines"),
      show.legend = FALSE
    )
}

if (nrow(interaction_anno) > 0) {
  p_h <- p_h +
    geom_label(
      data = interaction_anno,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label),
      size = 2.05,
      lineheight = 0.86,
      color = "black",
      fill = "#FFF7D6",
      alpha = 0.98,
      label.size = 0.15,
      label.padding = unit(0.06, "lines"),
      show.legend = FALSE
    )
}

p_h <- p_h +
  facet_wrap(~ gene, scales = "fixed", ncol = 4) +
  scale_color_manual(values = genotype_cols, name = NULL) +
  scale_shape_manual(values = diet_shape_map, name = NULL) +
  coord_cartesian(xlim = c(0.70, 2.30), ylim = c(0, ceiling(max_y + 0.3)), clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(color = "black", size = 4)),
    color = guide_legend(order = 2, override.aes = list(shape = 22, fill = "white", size = 4))
  ) +
  labs(
    title = "Figure 6h revised: thyroid-related genes plus reviewer-requested genes",
    subtitle = "White labels: significant HID vs ND within genotype (q < 0.05); yellow labels: significant interaction (q < 0.05)",
    x = NULL,
    y = "log2(normalized CPM + 1)"
  ) +
  theme_bw(base_size = 15) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    strip.text = element_text(face = "bold.italic", size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey86"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(12, 18, 12, 18)
  )

ggsave(file.path(outdir, "Figure6h_revised_12genes_with_interaction_significance.png"), p_h, width = 15.5, height = 11.2, dpi = 320)
ggsave(file.path(outdir, "Figure6h_revised_12genes_with_interaction_significance.pdf"), p_h, width = 15.5, height = 11.2)

# Compact publication-oriented version: stars in the figure, details in tables.
within_star_anno <- within_anno
if (nrow(within_star_anno) > 0) {
  within_star_anno$label <- within_star_anno$stars
  within_star_anno$y <- within_star_anno$panel_ymax + 0.50 + (3 - within_star_anno$geno_rank) * 0.35
}

interaction_anno_compact <- interaction_sig
if (nrow(interaction_anno_compact) > 0) {
  interaction_anno_compact$label <- paste0("Int ", interaction_anno_compact$stars)
  interaction_anno_compact <- interaction_anno_compact[order(interaction_anno_compact$gene, interaction_anno_compact$contrast), ]
  interaction_anno_compact <- merge(interaction_anno_compact, gene_ymax, by = "gene", all.x = TRUE)
  interaction_anno_compact$gene <- factor(as.character(interaction_anno_compact$gene), levels = target_genes_12)
  interaction_anno_compact$gene_rank <- ave(
    seq_len(nrow(interaction_anno_compact)),
    interaction_anno_compact$gene,
    FUN = seq_along
  )
  interaction_anno_compact$x <- 0.82 + (interaction_anno_compact$gene_rank - 1) * 0.30
  interaction_anno_compact$y <- interaction_anno_compact$panel_ymax + 2.60
}

max_y_compact <- max(plot_df$log2_CPM_plus_1, na.rm = TRUE)
if (nrow(within_star_anno) > 0) max_y_compact <- max(max_y_compact, within_star_anno$y, na.rm = TRUE)
if (nrow(interaction_anno_compact) > 0) max_y_compact <- max(max_y_compact, interaction_anno_compact$y, na.rm = TRUE)

p_h_compact <- ggplot(plot_df, aes(x = diet, y = log2_CPM_plus_1, color = genotype_label)) +
  geom_boxplot(
    aes(group = interaction(diet, genotype_label)),
    position = position_dodge(width = 0.64),
    width = 0.48,
    outlier.shape = NA,
    fill = NA,
    linewidth = 0.75
  ) +
  geom_point(
    aes(shape = diet, group = interaction(diet, genotype_label)),
    position = position_jitterdodge(jitter.width = 0.055, dodge.width = 0.64),
    size = 2.8,
    alpha = 0.94
  ) +
  geom_point(
    data = mean_df,
    inherit.aes = FALSE,
    aes(x = diet, y = log2_CPM_plus_1, color = genotype_label, group = genotype_label),
    position = position_dodge(width = 0.64),
    shape = 23,
    fill = "white",
    size = 3.5,
    stroke = 0.85,
    show.legend = FALSE
  )

if (nrow(within_star_anno) > 0) {
  p_h_compact <- p_h_compact +
    geom_text(
      data = within_star_anno,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label, color = genotype_label),
      size = 4.0,
      fontface = "bold",
      show.legend = FALSE
    )
}

if (nrow(interaction_anno_compact) > 0) {
  p_h_compact <- p_h_compact +
    geom_label(
      data = interaction_anno_compact,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label),
      size = 2.4,
      color = "black",
      fill = "#FFF7D6",
      alpha = 0.98,
      label.size = 0.15,
      label.padding = unit(0.06, "lines"),
      show.legend = FALSE
    )
}

p_h_compact <- p_h_compact +
  facet_wrap(~ gene, scales = "fixed", ncol = 4) +
  scale_color_manual(values = genotype_cols, name = NULL) +
  scale_shape_manual(values = diet_shape_map, name = NULL) +
  coord_cartesian(xlim = c(0.70, 2.30), ylim = c(0, ceiling(max_y_compact + 0.3)), clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(color = "black", size = 4)),
    color = guide_legend(order = 2, override.aes = list(shape = 22, fill = "white", size = 4))
  ) +
  labs(
    title = "Figure 6h revised: 12 thyroid-related genes",
    subtitle = "Stars: HID vs ND within genotype; yellow Int labels: significant interaction",
    x = NULL,
    y = "log2(normalized CPM + 1)"
  ) +
  theme_bw(base_size = 15) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    strip.text = element_text(face = "bold.italic", size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey86"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(12, 18, 12, 18)
  )

ggsave(file.path(outdir, "Figure6h_revised_12genes_compact_significance.png"), p_h_compact, width = 15.5, height = 11.2, dpi = 320)
ggsave(file.path(outdir, "Figure6h_revised_12genes_compact_significance.pdf"), p_h_compact, width = 15.5, height = 11.2)

# Large, reader-oriented version: explicit brackets for within-genotype ND-HID
# comparisons and larger interaction labels.
within_bracket_anno <- within_anno
if (nrow(within_bracket_anno) > 0) {
  within_bracket_anno$offset <- genotype_dodge_offsets[as.character(within_bracket_anno$genotype_label)]
  within_bracket_anno$xstart <- 1 + within_bracket_anno$offset
  within_bracket_anno$xend <- 2 + within_bracket_anno$offset
  within_bracket_anno$xmid <- (within_bracket_anno$xstart + within_bracket_anno$xend) / 2
  within_bracket_anno$y <- within_bracket_anno$panel_ymax + 0.82 + (3 - within_bracket_anno$geno_rank) * 1.35
  within_bracket_anno$ytick <- within_bracket_anno$y - 0.22
  within_bracket_anno$label_y <- within_bracket_anno$y + 0.72
  within_bracket_anno$label <- paste0(within_bracket_anno$genotype_label, " ", within_bracket_anno$stars)
  within_bracket_anno$gene <- factor(as.character(within_bracket_anno$gene), levels = target_genes_12)
}

interaction_anno_large <- interaction_sig
if (nrow(interaction_anno_large) > 0) {
  interaction_anno_large$label <- paste0("Interaction: ", interaction_anno_large$short_contrast, " ", interaction_anno_large$stars)
  interaction_anno_large <- interaction_anno_large[order(interaction_anno_large$gene, interaction_anno_large$contrast), ]
  interaction_anno_large <- aggregate(
    label ~ gene,
    data = interaction_anno_large,
    FUN = paste,
    collapse = "\n"
  )
  interaction_anno_large <- merge(interaction_anno_large, gene_ymax, by = "gene", all.x = TRUE)
  interaction_anno_large$gene <- factor(as.character(interaction_anno_large$gene), levels = target_genes_12)
  interaction_anno_large$x <- 1.50
  interaction_anno_large$y <- interaction_anno_large$panel_ymax + 6.00
}

max_y_large <- max(plot_df$log2_CPM_plus_1, na.rm = TRUE)
if (nrow(within_bracket_anno) > 0) max_y_large <- max(max_y_large, within_bracket_anno$label_y, na.rm = TRUE)
if (nrow(interaction_anno_large) > 0) max_y_large <- max(max_y_large, interaction_anno_large$y, na.rm = TRUE)

p_h_large <- ggplot(plot_df, aes(x = diet, y = log2_CPM_plus_1, color = genotype_label)) +
  geom_boxplot(
    aes(group = interaction(diet, genotype_label)),
    position = position_dodge(width = 0.64),
    width = 0.48,
    outlier.shape = NA,
    fill = NA,
    linewidth = 1.0
  ) +
  geom_point(
    aes(shape = diet, group = interaction(diet, genotype_label)),
    position = position_jitterdodge(jitter.width = 0.055, dodge.width = 0.64),
    size = 3.5,
    alpha = 0.94
  ) +
  geom_point(
    data = mean_df,
    inherit.aes = FALSE,
    aes(x = diet, y = log2_CPM_plus_1, color = genotype_label, group = genotype_label),
    position = position_dodge(width = 0.64),
    shape = 23,
    fill = "white",
    size = 4.2,
    stroke = 1.0,
    show.legend = FALSE
  )

if (nrow(within_bracket_anno) > 0) {
  p_h_large <- p_h_large +
    geom_segment(
      data = within_bracket_anno,
      inherit.aes = FALSE,
      aes(x = xstart, xend = xend, y = y, yend = y, color = genotype_label),
      linewidth = 1.0,
      show.legend = FALSE
    ) +
    geom_segment(
      data = within_bracket_anno,
      inherit.aes = FALSE,
      aes(x = xstart, xend = xstart, y = ytick, yend = y, color = genotype_label),
      linewidth = 1.0,
      show.legend = FALSE
    ) +
    geom_segment(
      data = within_bracket_anno,
      inherit.aes = FALSE,
      aes(x = xend, xend = xend, y = ytick, yend = y, color = genotype_label),
      linewidth = 1.0,
      show.legend = FALSE
    ) +
    geom_label(
      data = within_bracket_anno,
      inherit.aes = FALSE,
      aes(x = xmid, y = label_y, label = label, color = genotype_label),
      size = 4.2,
      fontface = "bold",
      fill = "white",
      alpha = 0.88,
      label.size = 0,
      label.padding = unit(0.04, "lines"),
      show.legend = FALSE
    )
}

if (nrow(interaction_anno_large) > 0) {
  p_h_large <- p_h_large +
    geom_label(
      data = interaction_anno_large,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = label),
      size = 3.5,
      lineheight = 0.95,
      color = "black",
      fill = "#FFF2A8",
      alpha = 0.98,
      label.size = 0.22,
      label.padding = unit(0.14, "lines"),
      show.legend = FALSE
    )
}

p_h_large <- p_h_large +
  facet_wrap(~ gene, scales = "fixed", ncol = 4) +
  scale_color_manual(values = genotype_cols, name = NULL) +
  scale_shape_manual(values = diet_shape_map, name = NULL) +
  coord_cartesian(xlim = c(0.62, 2.38), ylim = c(0, ceiling(max_y_large + 0.45)), clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(color = "black", size = 5)),
    color = guide_legend(order = 2, override.aes = list(shape = 22, fill = "white", size = 5))
  ) +
  labs(
    title = "Figure 6h revised: 12 thyroid-related genes",
    subtitle = "Colored brackets: significant ND vs HID change within genotype; yellow labels: significant interaction",
    x = NULL,
    y = "log2(normalized CPM + 1)"
  ) +
  theme_bw(base_size = 19) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 17),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 24),
    plot.subtitle = element_text(hjust = 0.5, size = 15),
    strip.text = element_text(face = "bold.italic", size = 18),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey86"),
    axis.text = element_text(color = "black", size = 16),
    axis.title.y = element_text(size = 20, face = "bold"),
    plot.margin = margin(14, 20, 14, 20)
  )

ggsave(file.path(outdir, "Figure6h_revised_12genes_large_bracket_significance.png"), p_h_large, width = 18.5, height = 13.8, dpi = 320)
ggsave(file.path(outdir, "Figure6h_revised_12genes_large_bracket_significance.pdf"), p_h_large, width = 18.5, height = 13.8)

writeLines(
  c(
    "Revised Figure 6 outputs",
    "",
    "Genes included:",
    paste0("  ", paste(target_genes_12, collapse = ", ")),
    "",
    "Volcano panels:",
    "  Figure6a_WT_HID_vs_ND_volcano_12genes.png/pdf",
    "  Figure6b_Slc5a5KO_HID_vs_ND_volcano_12genes.png/pdf",
    "  Figure6c_Slc26a7KO_HID_vs_ND_volcano_12genes.png/pdf",
    "",
    "Figure 6h replacement:",
    "  Figure6h_revised_12genes_with_interaction_significance.png/pdf",
    "  Figure6h_revised_12genes_compact_significance.png/pdf",
    "  Figure6h_revised_12genes_large_bracket_significance.png/pdf",
    "",
    "Statistics table:",
    "  Figure6_12gene_edgeR_within_and_interaction_statistics.tsv/csv",
    "",
    "Significance display:",
    "  White labels show within-genotype HID vs ND edgeR q < 0.05.",
    "  Colored brackets in the large-bracket version show significant ND vs HID changes within genotype.",
    "  Yellow labels show interaction q < 0.05, i.e. significant differences in HID-vs-ND response between genotypes."
  ),
  con = file.path(outdir, "README_revised_Figure6_12genes.txt")
)

cat("Revised Figure 6 outputs created in:", outdir, "\n")
