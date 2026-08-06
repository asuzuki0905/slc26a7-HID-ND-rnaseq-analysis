# =========================================================
# 16. WT / Slc5a5KO / Slc26a7KO target-gene expression plots
#    - keeps the original per-genotype outputs
#    - adds FIXED-scale versions
#    - adds combined 3-genotype plots on the same figure
#    - adds interaction plots
#    - outputs summary tables for all panels
#    - revised for readability:
#        * stronger typography
#        * smaller / less dominant mean diamonds
#        * sample points kept visible
#        * annotation layers do not contaminate legends
#        * gene labels/facet strips are italicized
#        * fixed-y plots use coord_cartesian() to avoid dropping data
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(scales)
  library(ggplot2)
  library(grid)
})

# -----------------------------
# 16-1. User settings
# -----------------------------
wt_deg_file <- "~/RNAseq_Analysis/Rstudio/iodide_exp_male/WT_Slc26a7KO_Slc5a5KO_6group_for_paper/edgeR_qvalue_results/DEG_tables/WT_HID_vs_ND_edgeR_qvalue_full_results.txt"

slc5a5ko_deg_file <- "~/RNAseq_Analysis/Rstudio/iodide_exp_male/WT_Slc26a7KO_Slc5a5KO_6group_for_paper/edgeR_qvalue_results/DEG_tables/Slc5a5KO_HID_vs_ND_edgeR_qvalue_full_results.txt"

slc26a7ko_deg_file <- "~/RNAseq_Analysis/Rstudio/iodide_exp_male/WT_Slc26a7KO_Slc5a5KO_6group_for_paper/edgeR_qvalue_results/DEG_tables/Slc26a7KO_HID_vs_ND_edgeR_qvalue_full_results.txt"

# This script assumes "outdir" already exists in the parent workflow.
# If not, it will create a default directory under the working directory.
if (!exists("outdir")) {
  outdir <- "edgeR_qvalue_results"
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

all_target_genes <- c("Duox2", "Duoxa2", "Iyd", "Slc26a4", "Slc26a7", "Slc5a5", "Tg", "Tpo")

# WT sample columns
wt_nd_cols  <- c("WT641ND", "WT714ND", "WT798ND")
wt_hid_cols <- c("WT622HID", "WT638HID", "WT678HID")

# Slc5a5KO sample columns
slc5a5ko_nd_cols  <- c("5a5KO270ND", "5a5KO358ND", "5a5KO428ND")
slc5a5ko_hid_cols <- c("5a5KO217HID", "5a5KO521HID", "5a5KO801HID")

# Slc26a7KO sample columns
slc26a7ko_nd_cols  <- c("26a7KO315ND", "26a7KO404ND", "26a7KO795ND")
slc26a7ko_hid_cols <- c("26a7KO215HID", "26a7KO223HID", "26a7KO770HID")

# ---- annotation display policy ----
qvalue_cutoff <- 0.05

# 図中ラベルは「有意なものだけ」にする
show_only_significant_labels_per_genotype <- TRUE
show_only_significant_labels_combined     <- TRUE
show_only_significant_labels_interaction  <- TRUE

# -----------------------------
# 16-2. Plot appearance tuning
# -----------------------------
# mean diamonds are intentionally smaller than before so they do not hide sample points
mean_diamond_fill   <- alpha("white", 0.88)
mean_diamond_color  <- "black"
mean_diamond_size_single   <- 3.0
mean_diamond_size_combined <- 2.8
mean_diamond_stroke_single <- 0.80
mean_diamond_stroke_combined <- 0.70

sample_point_size_single   <- 3.7
sample_point_size_combined <- 2.8
sample_point_alpha_single  <- 0.96
sample_point_alpha_combined <- 0.92

box_alpha_single   <- 0.14
box_alpha_combined <- 0.10

# -----------------------------
# 16-3. Helper functions
# -----------------------------
format_q_label <- function(x) {
  ifelse(
    is.na(x), "NA",
    ifelse(x < 1e-4, formatC(x, format = "e", digits = 2), sprintf("%.4f", x))
  )
}

format_fc_label <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.2f", x))
}

normalize_gene_symbol_mouse <- function(x) {
  x <- as.character(x)
  ifelse(
    grepl("^[A-Za-z][A-Za-z0-9]*$", x),
    paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x)))),
    x
  )
}

italic_gene_label <- function(x) {
  x <- as.character(x)
  sprintf("italic('%s')", gsub("'", "\\\\'", x))
}

facet_gene_labeller <- as_labeller(function(x) {
  vapply(x, italic_gene_label, character(1))
}, label_parsed)

save_plot_pdf_png <- function(p, filename_base, width = 10, height = 8, dpi = 450) {
  ggsave(
    paste0(filename_base, ".pdf"),
    p,
    width = width,
    height = height,
    bg = "white",
    device = cairo_pdf
  )
  ggsave(
    paste0(filename_base, ".png"),
    p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

detect_gene_col <- function(df, dataset_name = "dataset") {
  candidate_cols <- c("Gene", "gene", "track_id", "GeneSymbol")
  hit <- candidate_cols[candidate_cols %in% colnames(df)]
  if (length(hit) == 0) {
    stop("Could not detect gene-name column in ", dataset_name, ".")
  }
  hit[1]
}

validate_sample_columns <- function(df, nd_cols, hid_cols, dataset_label) {
  req <- c(nd_cols, hid_cols)
  missing <- setdiff(req, colnames(df))
  if (length(missing) > 0) {
    stop(
      "Missing required sample columns in ", dataset_label, " DEG table:\n",
      paste(missing, collapse = ", "), "\n\n",
      "Available columns are:\n",
      paste(colnames(df), collapse = ", ")
    )
  }
}

q_is_sig <- function(q, cutoff = qvalue_cutoff) {
  !is.na(q) & q < cutoff
}

make_compact_fcq_label <- function(prefix, fc, q, cutoff = qvalue_cutoff) {
  paste0(prefix, "\nFC=", format_fc_label(fc), "\nQ=", format_q_label(q))
}

make_delta_label <- function(prefix, delta) {
  paste0(prefix, "\nΔ=", sprintf("%.2f", delta))
}

paper_theme_common <- theme_bw(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 24, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, margin = margin(b = 3)),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.9),
    strip.text = element_text(face = "bold.italic", size = 15),
    axis.title = element_text(face = "bold", size = 17),
    axis.text = element_text(size = 13.5, color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.40),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 13.5),
    legend.key.width = unit(0.9, "lines"),
    plot.margin = margin(18, 24, 16, 16)
  )

fill_cols_common <- c(
  "ND"  = "#B8BEC7",
  "HID" = "#D96C59"
)

line_cols_common <- c(
  "ND"  = "#6B737C",
  "HID" = "#B24C39"
)

genotype_cols <- c(
  "WT" = "#4D4D4D",
  "Slc5a5KO" = "#4C72B0",
  "Slc26a7KO" = "#C44E52"
)

diet_shape_map <- c(
  "ND" = 16,
  "HID" = 17
)

genotype_order <- c("WT", "Slc5a5KO", "Slc26a7KO")

# -----------------------------
# helper: bold/plain labels separately
# -----------------------------
add_split_geom_label <- function(p, df, mapping, size = 3.8, fill = "white",
                                 alpha = 0.95, label.size = 0.15,
                                 lineheight = 1.0,
                                 label.padding = unit(0.10, "lines")) {
  df_plain <- df %>% filter(fontface_use == "plain")
  df_bold  <- df %>% filter(fontface_use == "bold")

  if (nrow(df_plain) > 0) {
    p <- p + geom_label(
      data = df_plain,
      mapping = mapping,
      inherit.aes = FALSE,
      size = size,
      fontface = "plain",
      label.size = label.size,
      fill = fill,
      alpha = alpha,
      lineheight = lineheight,
      label.padding = label.padding,
      show.legend = FALSE
    )
  }

  if (nrow(df_bold) > 0) {
    p <- p + geom_label(
      data = df_bold,
      mapping = mapping,
      inherit.aes = FALSE,
      size = size,
      fontface = "bold",
      label.size = label.size,
      fill = fill,
      alpha = alpha,
      lineheight = lineheight,
      label.padding = label.padding,
      show.legend = FALSE
    )
  }

  p
}

# mean-point helper:
# shape is fixed to 23 and inherit.aes = FALSE so diet/genotype mappings do not overwrite it
make_mean_df_grouped <- function(df, group_cols, value_col) {
  agg <- stats::aggregate(
    x = df[[value_col]],
    by = df[group_cols],
    FUN = mean
  )
  colnames(agg)[ncol(agg)] <- value_col
  agg
}

# -----------------------------
# 16-4. Data extractor
# -----------------------------
extract_target_expression_data <- function(
    deg_file,
    dataset_label,
    nd_cols,
    hid_cols,
    target_genes,
    exclude_gene = NULL
) {
  if (!file.exists(deg_file)) {
    stop(dataset_label, " DEG full-result file not found: ", deg_file)
  }

  target_genes_use <- target_genes
  if (!is.null(exclude_gene)) {
    target_genes_use <- setdiff(target_genes_use, exclude_gene)
  }

  deg <- read.delim(
    deg_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  gene_col <- detect_gene_col(deg, dataset_name = dataset_label)
  deg[[gene_col]] <- normalize_gene_symbol_mouse(deg[[gene_col]])

  required_base_cols <- c("logFC", "QValue")
  missing_base_cols <- setdiff(required_base_cols, colnames(deg))
  if (length(missing_base_cols) > 0) {
    stop(
      "Missing required base columns in ", dataset_label, " DEG table: ",
      paste(missing_base_cols, collapse = ", ")
    )
  }

  validate_sample_columns(
    df = deg,
    nd_cols = nd_cols,
    hid_cols = hid_cols,
    dataset_label = dataset_label
  )

  target_df <- deg %>%
    filter(.data[[gene_col]] %in% target_genes_use) %>%
    distinct(.data[[gene_col]], .keep_all = TRUE) %>%
    mutate(
      GeneSymbol = factor(.data[[gene_col]], levels = all_target_genes),
      Genotype = dataset_label
    )

  missing_target_genes <- setdiff(target_genes_use, as.character(target_df[[gene_col]]))
  if (length(missing_target_genes) > 0) {
    warning(
      "The following target genes were not found in ", dataset_label, " DEG results: ",
      paste(missing_target_genes, collapse = ", ")
    )
  }

  target_summary <- target_df %>%
    transmute(
      Genotype = dataset_label,
      Gene = as.character(GeneSymbol),
      logFC = logFC,
      QValue = QValue,
      Significant = q_is_sig(QValue),
      across(all_of(c(nd_cols, hid_cols)))
    )

  plot_df <- target_df %>%
    select(
      GeneSymbol, Genotype, logFC, QValue,
      all_of(c(nd_cols, hid_cols))
    ) %>%
    pivot_longer(
      cols = all_of(c(nd_cols, hid_cols)),
      names_to = "Sample",
      values_to = "CPM"
    ) %>%
    mutate(
      Diet = case_when(
        Sample %in% nd_cols  ~ "ND",
        Sample %in% hid_cols ~ "HID",
        TRUE ~ NA_character_
      ),
      Diet = factor(Diet, levels = c("ND", "HID")),
      Genotype = factor(Genotype, levels = genotype_order),
      GeneSymbol = factor(as.character(GeneSymbol), levels = all_target_genes),
      CPM = as.numeric(CPM),
      log2CPM1 = log2(CPM + 1)
    )

  list(
    target_summary = target_summary,
    plot_df = plot_df,
    target_genes_use = target_genes_use
  )
}

# -----------------------------
# 16-5. Per-genotype plot maker
# -----------------------------
make_target_expression_plots <- function(
    plot_df,
    target_summary,
    dataset_label,
    outdir,
    target_genes_use
) {
  out_subdir <- file.path(
    outdir,
    paste0(dataset_label, "_target", length(target_genes_use), "_expression_plots")
  )
  dir.create(out_subdir, recursive = TRUE, showWarnings = FALSE)

  write.table(
    target_summary,
    file = file.path(out_subdir, paste0(dataset_label, "_target_summary_table.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  write.csv(
    target_summary,
    file = file.path(out_subdir, paste0(dataset_label, "_target_summary_table.csv")),
    row.names = FALSE
  )

  write.table(
    plot_df,
    file = file.path(out_subdir, paste0(dataset_label, "_target_longformat_expression.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  plot_df_use <- plot_df %>%
    filter(as.character(GeneSymbol) %in% target_genes_use)

  mean_df_use <- make_mean_df_grouped(
    df = plot_df_use,
    group_cols = c("GeneSymbol", "Diet"),
    value_col = "log2CPM1"
  )

  anno_df_all <- plot_df_use %>%
    group_by(GeneSymbol) %>%
    summarise(
      y_min = min(log2CPM1, na.rm = TRUE),
      y_max = max(log2CPM1, na.rm = TRUE),
      logFC = unique(logFC)[1],
      QValue = unique(QValue)[1],
      .groups = "drop"
    ) %>%
    mutate(
      label = paste0("FC=", format_fc_label(logFC), "\nQ=", format_q_label(QValue)),
      x = 1.50,
      y = y_max + pmax((y_max - y_min) * 0.20, 0.40),
      fontface_use = ifelse(q_is_sig(QValue), "bold", "plain")
    )

  anno_df <- anno_df_all
  if (show_only_significant_labels_per_genotype) {
    anno_df <- anno_df %>% filter(q_is_sig(QValue))
  }

  # free_y version
  p_facet_free <- ggplot(plot_df_use, aes(x = Diet, y = log2CPM1, fill = Diet, color = Diet)) +
    geom_boxplot(
      width = 0.54,
      alpha = box_alpha_single,
      outlier.shape = NA,
      linewidth = 0.85
    ) +
    geom_point(
      aes(shape = Diet),
      position = position_jitter(width = 0.070, height = 0),
      size = sample_point_size_single,
      alpha = sample_point_alpha_single
    ) +
    geom_point(
      data = mean_df_use,
      aes(x = Diet, y = log2CPM1),
      inherit.aes = FALSE,
      shape = 23,
      size = mean_diamond_size_single,
      fill = mean_diamond_fill,
      color = mean_diamond_color,
      stroke = mean_diamond_stroke_single,
      show.legend = FALSE
    )

  p_facet_free <- add_split_geom_label(
    p = p_facet_free,
    df = anno_df,
    mapping = aes(x = x, y = y, label = label),
    size = 3.8,
    fill = "white",
    alpha = 0.93,
    label.size = 0.15,
    lineheight = 0.95
  ) +
    facet_wrap(~ GeneSymbol, scales = "free_y", ncol = 4, labeller = facet_gene_labeller) +
    scale_fill_manual(values = fill_cols_common) +
    scale_color_manual(values = line_cols_common) +
    scale_shape_manual(values = diet_shape_map) +
    labs(
      title = paste0(dataset_label, " thyroid-related genes: ND vs HID"),
      subtitle = if (show_only_significant_labels_per_genotype) {
        "Sample-level expression shown as log2(CPM + 1); labels shown only for Q < 0.05"
      } else {
        "Sample-level expression shown as log2(CPM + 1); * Q < 0.05"
      },
      x = NULL,
      y = "log2(CPM + 1)"
    ) +
    coord_cartesian(clip = "off") +
    paper_theme_common

  save_plot_pdf_png(
    p_facet_free,
    file.path(out_subdir, paste0(dataset_label, "_target_expression_facetplot")),
    width = 13.8,
    height = 10.2,
    dpi = 450
  )

  # fixed_y version
  fixed_y_max <- max(anno_df_all$y, na.rm = TRUE) * 1.04
  fixed_y_min <- min(plot_df_use$log2CPM1, na.rm = TRUE) - 0.15

  p_facet_fixed <- ggplot(plot_df_use, aes(x = Diet, y = log2CPM1, fill = Diet, color = Diet)) +
    geom_boxplot(
      width = 0.54,
      alpha = box_alpha_single,
      outlier.shape = NA,
      linewidth = 0.85
    ) +
    geom_point(
      aes(shape = Diet),
      position = position_jitter(width = 0.070, height = 0),
      size = sample_point_size_single,
      alpha = sample_point_alpha_single
    ) +
    geom_point(
      data = mean_df_use,
      aes(x = Diet, y = log2CPM1),
      inherit.aes = FALSE,
      shape = 23,
      size = mean_diamond_size_single,
      fill = mean_diamond_fill,
      color = mean_diamond_color,
      stroke = mean_diamond_stroke_single,
      show.legend = FALSE
    )

  p_facet_fixed <- add_split_geom_label(
    p = p_facet_fixed,
    df = anno_df,
    mapping = aes(x = x, y = y, label = label),
    size = 3.8,
    fill = "white",
    alpha = 0.93,
    label.size = 0.15,
    lineheight = 0.95
  ) +
    facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 4, labeller = facet_gene_labeller) +
    scale_fill_manual(values = fill_cols_common) +
    scale_color_manual(values = line_cols_common) +
    scale_shape_manual(values = diet_shape_map) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    coord_cartesian(ylim = c(fixed_y_min, fixed_y_max), clip = "off") +
    labs(
      title = paste0(dataset_label, " thyroid-related genes: ND vs HID (fixed y-scale)"),
      subtitle = if (show_only_significant_labels_per_genotype) {
        "Sample-level expression shown as log2(CPM + 1); labels shown only for Q < 0.05"
      } else {
        "Sample-level expression shown as log2(CPM + 1); * Q < 0.05"
      },
      x = NULL,
      y = "log2(CPM + 1)"
    ) +
    paper_theme_common

  save_plot_pdf_png(
    p_facet_fixed,
    file.path(out_subdir, paste0(dataset_label, "_target_expression_facetplot_fixedY")),
    width = 13.8,
    height = 10.2,
    dpi = 450
  )

  # per-gene plots
  for (g in target_genes_use) {
    sub_df <- plot_df_use %>% filter(GeneSymbol == g)
    if (nrow(sub_df) == 0) next

    sub_mean_df <- make_mean_df_grouped(
      df = sub_df,
      group_cols = c("Diet"),
      value_col = "log2CPM1"
    )

    sub_anno_all <- anno_df_all %>% filter(GeneSymbol == g)
    sub_anno <- sub_anno_all
    if (show_only_significant_labels_per_genotype) {
      sub_anno <- sub_anno %>% filter(q_is_sig(QValue))
    }

    p_gene <- ggplot(sub_df, aes(x = Diet, y = log2CPM1, fill = Diet, color = Diet)) +
      geom_boxplot(
        width = 0.50,
        alpha = box_alpha_single,
        outlier.shape = NA,
        linewidth = 0.90
      ) +
      geom_point(
        aes(shape = Diet),
        position = position_jitter(width = 0.07, height = 0),
        size = 4.0,
        alpha = 0.97
      ) +
      geom_point(
        data = sub_mean_df,
        aes(x = Diet, y = log2CPM1),
        inherit.aes = FALSE,
        shape = 23,
        size = 3.2,
        fill = mean_diamond_fill,
        color = mean_diamond_color,
        stroke = 0.85,
        show.legend = FALSE
      )

    p_gene <- add_split_geom_label(
      p = p_gene,
      df = sub_anno,
      mapping = aes(x = x, y = y, label = label),
      size = 4.0,
      fill = "white",
      alpha = 0.94,
      label.size = 0.15,
      lineheight = 0.95
    ) +
      scale_fill_manual(values = fill_cols_common) +
      scale_color_manual(values = line_cols_common) +
      scale_shape_manual(values = diet_shape_map) +
      labs(
        title = italic_gene_label(g),
        subtitle = if (show_only_significant_labels_per_genotype) {
          "Sample-level expression shown as log2(CPM + 1); label shown only if Q < 0.05"
        } else {
          "Sample-level expression shown as log2(CPM + 1); * Q < 0.05"
        },
        x = NULL,
        y = "log2(CPM + 1)"
      ) +
      coord_cartesian(clip = "off") +
      paper_theme_common +
      theme(
        legend.position = "none",
        plot.title = element_text(face = "bold.italic", size = 20, hjust = 0.5)
      )

    save_plot_pdf_png(
      p_gene,
      file.path(out_subdir, paste0(dataset_label, "_", g, "_expression")),
      width = 5.8,
      height = 5.6,
      dpi = 450
    )
  }

  # ranked summary
  rank_df <- target_summary %>%
    transmute(
      GeneSymbol = factor(Gene, levels = all_target_genes),
      logFC = logFC,
      QValue = QValue
    ) %>%
    filter(as.character(GeneSymbol) %in% target_genes_use) %>%
    mutate(
      Direction = ifelse(logFC >= 0, "Up in HID", "Down in HID"),
      q_label = paste0("Q=", format_q_label(QValue), ifelse(q_is_sig(QValue), " *", ""))
    )

  p_rank <- ggplot(rank_df, aes(x = GeneSymbol, y = logFC, fill = Direction)) +
    geom_col(width = 0.68, color = "black", linewidth = 0.3)

  if (nrow(rank_df %>% filter(!q_is_sig(QValue))) > 0) {
    tmp_df <- rank_df %>% filter(!q_is_sig(QValue))
    p_rank <- p_rank +
      geom_text(
        data = tmp_df,
        aes(label = q_label),
        fontface = "plain",
        vjust = ifelse(tmp_df$logFC >= 0, -0.45, 1.25),
        size = 4.0,
        show.legend = FALSE
      )
  }

  if (nrow(rank_df %>% filter(q_is_sig(QValue))) > 0) {
    tmp_df <- rank_df %>% filter(q_is_sig(QValue))
    p_rank <- p_rank +
      geom_text(
        data = tmp_df,
        aes(label = q_label),
        fontface = "bold",
        vjust = ifelse(tmp_df$logFC >= 0, -0.45, 1.25),
        size = 4.0,
        show.legend = FALSE
      )
  }

  p_rank <- p_rank +
    scale_fill_manual(values = c("Up in HID" = "#D96C59", "Down in HID" = "#6B8FD6")) +
    scale_x_discrete(labels = function(x) parse(text = vapply(x, italic_gene_label, character(1)))) +
    labs(
      title = paste0(dataset_label, " target genes: log2FC summary"),
      subtitle = paste0("Direction and magnitude from ", dataset_label, "_HID_vs_ND edgeR + qvalue results   (* Q < 0.05)"),
      x = NULL,
      y = "log2 Fold Change"
    ) +
    theme_bw(base_size = 15) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
      legend.position = "top",
      legend.title = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )

  save_plot_pdf_png(
    p_rank,
    file.path(out_subdir, paste0(dataset_label, "_target_logFC_summary")),
    width = 8.9,
    height = 6.2,
    dpi = 450
  )

  readme_lines <- c(
    paste0(dataset_label, " target-gene expression plots"),
    "",
    "Output files:",
    paste0("  ", dataset_label, "_target_expression_facetplot.pdf/png        : original free_y multi-gene faceted figure"),
    paste0("  ", dataset_label, "_target_expression_facetplot_fixedY.pdf/png : fixed_y multi-gene faceted figure"),
    paste0("  ", dataset_label, "_<Gene>_expression.pdf/png                  : single-gene figures"),
    paste0("  ", dataset_label, "_target_logFC_summary.pdf/png               : ranked logFC summary bar plot"),
    paste0("  ", dataset_label, "_target_summary_table.tsv/csv               : extracted summary table"),
    paste0("  ", dataset_label, "_target_longformat_expression.tsv           : long-format plotting table"),
    "",
    "Revisions included in this version:",
    "  - typography strengthened for titles / strips / axes / legends",
    "  - mean diamonds reduced in size so sample points remain visible",
    "  - annotation layers are removed from legends",
    "  - facet-strip gene labels are italicized",
    "  - fixed-y plots use coord_cartesian() so data are not dropped outside plotting range",
    "",
    "Note:",
    "  Y-axis uses log2(CPM + 1), derived directly from sample CPM columns in the DEG full-result file.",
    "  By default, plot labels are shown only for Q < 0.05 to improve readability.",
    "  All FC and Q values are still preserved in the summary tables."
  )

  writeLines(
    readme_lines,
    con = file.path(out_subdir, paste0("README_", dataset_label, "_target_plots.txt"))
  )

  cat("\n", dataset_label, " target-gene expression plotting completed successfully.\n", sep = "")
  cat("Output folder:\n")
  cat(out_subdir, "\n")

  invisible(out_subdir)
}

# -----------------------------
# 16-6. Extract all datasets
# -----------------------------
dat_wt <- extract_target_expression_data(
  deg_file      = wt_deg_file,
  dataset_label = "WT",
  nd_cols       = wt_nd_cols,
  hid_cols      = wt_hid_cols,
  target_genes  = all_target_genes,
  exclude_gene  = NULL
)

dat_slc5a5ko <- extract_target_expression_data(
  deg_file      = slc5a5ko_deg_file,
  dataset_label = "Slc5a5KO",
  nd_cols       = slc5a5ko_nd_cols,
  hid_cols      = slc5a5ko_hid_cols,
  target_genes  = all_target_genes,
  exclude_gene  = "Slc5a5"
)

dat_slc26a7ko <- extract_target_expression_data(
  deg_file      = slc26a7ko_deg_file,
  dataset_label = "Slc26a7KO",
  nd_cols       = slc26a7ko_nd_cols,
  hid_cols      = slc26a7ko_hid_cols,
  target_genes  = all_target_genes,
  exclude_gene  = "Slc26a7"
)

# Additional combined-plot datasets that keep the KO self genes.
# The original per-genotype and combined outputs above intentionally exclude
# Slc5a5 from Slc5a5KO and Slc26a7 from Slc26a7KO; these are used only for
# the added combined figure requested to show those self-gene expression values.
dat_slc5a5ko_with_self_gene <- extract_target_expression_data(
  deg_file      = slc5a5ko_deg_file,
  dataset_label = "Slc5a5KO",
  nd_cols       = slc5a5ko_nd_cols,
  hid_cols      = slc5a5ko_hid_cols,
  target_genes  = all_target_genes,
  exclude_gene  = NULL
)

dat_slc26a7ko_with_self_gene <- extract_target_expression_data(
  deg_file      = slc26a7ko_deg_file,
  dataset_label = "Slc26a7KO",
  nd_cols       = slc26a7ko_nd_cols,
  hid_cols      = slc26a7ko_hid_cols,
  target_genes  = all_target_genes,
  exclude_gene  = NULL
)

# -----------------------------
# 16-7. Keep original per-genotype outputs
# -----------------------------
res_wt <- make_target_expression_plots(
  plot_df          = dat_wt$plot_df,
  target_summary   = dat_wt$target_summary,
  dataset_label    = "WT",
  outdir           = outdir,
  target_genes_use = dat_wt$target_genes_use
)

res_slc5a5ko <- make_target_expression_plots(
  plot_df          = dat_slc5a5ko$plot_df,
  target_summary   = dat_slc5a5ko$target_summary,
  dataset_label    = "Slc5a5KO",
  outdir           = outdir,
  target_genes_use = dat_slc5a5ko$target_genes_use
)

res_slc26a7ko <- make_target_expression_plots(
  plot_df          = dat_slc26a7ko$plot_df,
  target_summary   = dat_slc26a7ko$target_summary,
  dataset_label    = "Slc26a7KO",
  outdir           = outdir,
  target_genes_use = dat_slc26a7ko$target_genes_use
)

# -----------------------------
# 16-8. Combined dataset across genotypes
# -----------------------------
combined_plot_df <- bind_rows(
  dat_wt$plot_df,
  dat_slc5a5ko$plot_df,
  dat_slc26a7ko$plot_df
) %>%
  mutate(
    GeneSymbol = factor(as.character(GeneSymbol), levels = all_target_genes),
    Genotype = factor(as.character(Genotype), levels = genotype_order),
    Diet = factor(as.character(Diet), levels = c("ND", "HID"))
  )

combined_summary_df <- bind_rows(
  dat_wt$target_summary,
  dat_slc5a5ko$target_summary,
  dat_slc26a7ko$target_summary
) %>%
  mutate(
    Gene = factor(as.character(Gene), levels = all_target_genes),
    Genotype = factor(as.character(Genotype), levels = genotype_order)
  )

combined_outdir <- file.path(outdir, "Combined_target_expression_plots")
dir.create(combined_outdir, recursive = TRUE, showWarnings = FALSE)

write.table(
  combined_plot_df,
  file = file.path(combined_outdir, "Combined_target_longformat_expression.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  combined_summary_df,
  file = file.path(combined_outdir, "Combined_target_summary_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  combined_summary_df,
  file = file.path(combined_outdir, "Combined_target_summary_table.csv"),
  row.names = FALSE
)

# -----------------------------
# 16-9. Combined plot: all genotypes on the same figure
# -----------------------------
combined_anno_df_all <- combined_plot_df %>%
  group_by(GeneSymbol, Genotype) %>%
  summarise(
    logFC = unique(logFC)[1],
    QValue = unique(QValue)[1],
    .groups = "drop"
  ) %>%
  left_join(
    combined_plot_df %>%
      group_by(GeneSymbol) %>%
      summarise(
        y_min = min(log2CPM1, na.rm = TRUE),
        y_max = max(log2CPM1, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "GeneSymbol"
  ) %>%
  mutate(
    Genotype = factor(as.character(Genotype), levels = genotype_order),
    geno_rank = as.integer(Genotype),
    label = make_compact_fcq_label(as.character(Genotype), logFC, QValue),
    fontface_use = ifelse(q_is_sig(QValue), "bold", "plain"),
    x = c(0.88, 1.50, 2.12)[geno_rank],
    base_y = y_max + pmax((y_max - y_min) * 0.18, 0.42),
    step_y = pmax((y_max - y_min) * 0.16, 0.62),
    y = base_y + (max(geno_rank) - geno_rank) * step_y
  )

combined_anno_df <- combined_anno_df_all
if (show_only_significant_labels_combined) {
  combined_anno_df <- combined_anno_df %>% filter(q_is_sig(QValue))
}

combined_y_min <- min(combined_plot_df$log2CPM1, na.rm = TRUE) - 0.15
combined_y_max <- max(combined_anno_df_all$y, na.rm = TRUE) + 0.55

combined_mean_df <- make_mean_df_grouped(
  df = combined_plot_df,
  group_cols = c("GeneSymbol", "Genotype", "Diet"),
  value_col = "log2CPM1"
)

p_combined_fixed <- ggplot(
  combined_plot_df,
  aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet))
) +
  geom_boxplot(
    aes(fill = Genotype),
    position = position_dodge(width = 0.72),
    width = 0.56,
    alpha = box_alpha_combined,
    outlier.shape = NA,
    linewidth = 0.68
  ) +
  geom_point(
    aes(shape = Diet),
    position = position_jitterdodge(
      jitter.width = 0.05,
      dodge.width = 0.72
    ),
    size = sample_point_size_combined,
    alpha = sample_point_alpha_combined
  ) +
  geom_point(
    data = combined_mean_df,
    aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet)),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.72),
    shape = 23,
    size = mean_diamond_size_combined,
    fill = alpha("white", 0.82),
    stroke = mean_diamond_stroke_combined,
    show.legend = FALSE
  )

p_combined_fixed <- add_split_geom_label(
  p = p_combined_fixed,
  df = combined_anno_df,
  mapping = aes(x = x, y = y, label = label, color = Genotype),
  size = 2.90,
  fill = "white",
  alpha = 0.96,
  label.size = 0.15,
  lineheight = 0.90,
  label.padding = unit(0.08, "lines")
) +
  facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 4, labeller = facet_gene_labeller) +
  scale_color_manual(values = genotype_cols) +
  scale_fill_manual(values = genotype_cols) +
  scale_shape_manual(values = diet_shape_map) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(
    xlim = c(0.72, 2.28),
    ylim = c(combined_y_min, combined_y_max),
    clip = "off"
  ) +
  guides(
    shape = guide_legend(order = 1, title = NULL, override.aes = list(color = "black", size = 4.0)),
    color = guide_legend(order = 2, title = NULL, override.aes = list(shape = 22, fill = "white", size = 4.2)),
    fill = "none"
  ) +
  labs(
    title = "WT / Slc5a5KO / Slc26a7KO target genes on the same figure",
    subtitle = if (show_only_significant_labels_combined) {
      "Fixed y-scale across all facets; labels shown only for Q < 0.05"
    } else {
      "Fixed y-scale across all facets; sample-level expression shown as log2(CPM + 1)"
    },
    x = NULL,
    y = "log2(CPM + 1)"
  ) +
  paper_theme_common +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 25, hjust = 0.5),
    plot.subtitle = element_text(size = 14.5, hjust = 0.5)
  )

save_plot_pdf_png(
  p_combined_fixed,
  file.path(combined_outdir, "Combined_target_expression_facetplot_fixedY_allGenotypes"),
  width = 15.2,
  height = 10.9,
  dpi = 450
)

# -----------------------------
# 16-9b. Additional combined plot: include KO self-gene expression
# -----------------------------
combined_plot_df_with_self_genes <- bind_rows(
  dat_wt$plot_df,
  dat_slc5a5ko_with_self_gene$plot_df,
  dat_slc26a7ko_with_self_gene$plot_df
) %>%
  mutate(
    GeneSymbol = factor(as.character(GeneSymbol), levels = all_target_genes),
    Genotype = factor(as.character(Genotype), levels = genotype_order),
    Diet = factor(as.character(Diet), levels = c("ND", "HID"))
  )

combined_summary_df_with_self_genes <- bind_rows(
  dat_wt$target_summary,
  dat_slc5a5ko_with_self_gene$target_summary,
  dat_slc26a7ko_with_self_gene$target_summary
) %>%
  mutate(
    Gene = factor(as.character(Gene), levels = all_target_genes),
    Genotype = factor(as.character(Genotype), levels = genotype_order)
  )

write.table(
  combined_plot_df_with_self_genes,
  file = file.path(combined_outdir, "Combined_target_longformat_expression_KO_self_genes_included.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  combined_summary_df_with_self_genes,
  file = file.path(combined_outdir, "Combined_target_summary_table_KO_self_genes_included.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  combined_summary_df_with_self_genes,
  file = file.path(combined_outdir, "Combined_target_summary_table_KO_self_genes_included.csv"),
  row.names = FALSE
)

combined_anno_df_all_with_self_genes <- combined_plot_df_with_self_genes %>%
  group_by(GeneSymbol, Genotype) %>%
  summarise(
    logFC = unique(logFC)[1],
    QValue = unique(QValue)[1],
    .groups = "drop"
  ) %>%
  left_join(
    combined_plot_df_with_self_genes %>%
      group_by(GeneSymbol) %>%
      summarise(
        y_min = min(log2CPM1, na.rm = TRUE),
        y_max = max(log2CPM1, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "GeneSymbol"
  ) %>%
  mutate(
    Genotype = factor(as.character(Genotype), levels = genotype_order),
    geno_rank = as.integer(Genotype),
    label = make_compact_fcq_label(as.character(Genotype), logFC, QValue),
    fontface_use = ifelse(q_is_sig(QValue), "bold", "plain"),
    x = c(0.88, 1.50, 2.12)[geno_rank],
    base_y = y_max + pmax((y_max - y_min) * 0.18, 0.42),
    step_y = pmax((y_max - y_min) * 0.16, 0.62),
    y = base_y + (max(geno_rank) - geno_rank) * step_y
  )

combined_anno_df_with_self_genes <- combined_anno_df_all_with_self_genes
if (show_only_significant_labels_combined) {
  combined_anno_df_with_self_genes <- combined_anno_df_with_self_genes %>% filter(q_is_sig(QValue))
}

combined_y_min_with_self_genes <- min(combined_plot_df_with_self_genes$log2CPM1, na.rm = TRUE) - 0.15
combined_y_max_with_self_genes <- max(combined_anno_df_all_with_self_genes$y, na.rm = TRUE) + 0.55

combined_mean_df_with_self_genes <- make_mean_df_grouped(
  df = combined_plot_df_with_self_genes,
  group_cols = c("GeneSymbol", "Genotype", "Diet"),
  value_col = "log2CPM1"
)

p_combined_fixed_with_self_genes <- ggplot(
  combined_plot_df_with_self_genes,
  aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet))
) +
  geom_boxplot(
    aes(fill = Genotype),
    position = position_dodge(width = 0.72),
    width = 0.56,
    alpha = box_alpha_combined,
    outlier.shape = NA,
    linewidth = 0.68
  ) +
  geom_point(
    aes(shape = Diet),
    position = position_jitterdodge(
      jitter.width = 0.05,
      dodge.width = 0.72
    ),
    size = sample_point_size_combined,
    alpha = sample_point_alpha_combined
  ) +
  geom_point(
    data = combined_mean_df_with_self_genes,
    aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet)),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.72),
    shape = 23,
    size = mean_diamond_size_combined,
    fill = alpha("white", 0.82),
    stroke = mean_diamond_stroke_combined,
    show.legend = FALSE
  )

p_combined_fixed_with_self_genes <- add_split_geom_label(
  p = p_combined_fixed_with_self_genes,
  df = combined_anno_df_with_self_genes,
  mapping = aes(x = x, y = y, label = label, color = Genotype),
  size = 2.90,
  fill = "white",
  alpha = 0.96,
  label.size = 0.15,
  lineheight = 0.90,
  label.padding = unit(0.08, "lines")
) +
  facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 4, labeller = facet_gene_labeller) +
  scale_color_manual(values = genotype_cols) +
  scale_fill_manual(values = genotype_cols) +
  scale_shape_manual(values = diet_shape_map) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(
    xlim = c(0.72, 2.28),
    ylim = c(combined_y_min_with_self_genes, combined_y_max_with_self_genes),
    clip = "off"
  ) +
  guides(
    shape = guide_legend(order = 1, title = NULL, override.aes = list(color = "black", size = 4.0)),
    color = guide_legend(order = 2, title = NULL, override.aes = list(shape = 22, fill = "white", size = 4.2)),
    fill = "none"
  ) +
  labs(
    title = "WT / Slc5a5KO / Slc26a7KO target genes on the same figure",
    subtitle = if (show_only_significant_labels_combined) {
      "KO self-gene expression included; fixed y-scale; labels shown only for Q < 0.05"
    } else {
      "KO self-gene expression included; sample-level expression shown as log2(CPM + 1)"
    },
    x = NULL,
    y = "log2(CPM + 1)"
  ) +
  paper_theme_common +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 25, hjust = 0.5),
    plot.subtitle = element_text(size = 14.5, hjust = 0.5)
  )

save_plot_pdf_png(
  p_combined_fixed_with_self_genes,
  file.path(combined_outdir, "Combined_target_expression_facetplot_fixedY_allGenotypes_KO_self_genes_included"),
  width = 15.2,
  height = 10.9,
  dpi = 450
)

# -----------------------------
# 16-10. Interaction plot
# -----------------------------
interaction_summary_df <- combined_plot_df %>%
  group_by(GeneSymbol, Genotype, Diet) %>%
  summarise(
    mean_log2CPM1 = mean(log2CPM1, na.rm = TRUE),
    sd_log2CPM1 = sd(log2CPM1, na.rm = TRUE),
    n = dplyr::n(),
    se_log2CPM1 = sd_log2CPM1 / sqrt(n),
    .groups = "drop"
  )

interaction_delta_df <- interaction_summary_df %>%
  select(GeneSymbol, Genotype, Diet, mean_log2CPM1) %>%
  pivot_wider(names_from = Diet, values_from = mean_log2CPM1) %>%
  mutate(delta_HID_minus_ND = HID - ND)

write.table(
  interaction_summary_df,
  file = file.path(combined_outdir, "Interaction_plot_summary_means.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  interaction_summary_df,
  file = file.path(combined_outdir, "Interaction_plot_summary_means.csv"),
  row.names = FALSE
)

write.table(
  interaction_delta_df,
  file = file.path(combined_outdir, "Interaction_plot_delta_HID_minus_ND.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  interaction_delta_df,
  file = file.path(combined_outdir, "Interaction_plot_delta_HID_minus_ND.csv"),
  row.names = FALSE
)

interaction_anno_df_all <- interaction_delta_df %>%
  left_join(
    combined_summary_df %>%
      select(Genotype, Gene, QValue) %>%
      rename(GeneSymbol = Gene),
    by = c("GeneSymbol", "Genotype")
  ) %>%
  left_join(
    interaction_summary_df %>%
      group_by(GeneSymbol) %>%
      summarise(
        y_min = min(mean_log2CPM1, na.rm = TRUE),
        y_max = max(mean_log2CPM1, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "GeneSymbol"
  ) %>%
  mutate(
    Genotype = factor(as.character(Genotype), levels = genotype_order),
    geno_rank = as.integer(Genotype),
    label = make_delta_label(as.character(Genotype), delta_HID_minus_ND),
    fontface_use = ifelse(q_is_sig(QValue), "bold", "plain"),
    x = c(0.88, 1.50, 2.12)[geno_rank],
    base_y = y_max + pmax((y_max - y_min) * 0.18, 0.40),
    step_y = pmax((y_max - y_min) * 0.16, 0.56),
    y = base_y + (max(geno_rank) - geno_rank) * step_y
  )

interaction_anno_df <- interaction_anno_df_all
if (show_only_significant_labels_interaction) {
  interaction_anno_df <- interaction_anno_df %>% filter(q_is_sig(QValue))
}

interaction_y_min <- min(interaction_summary_df$mean_log2CPM1, na.rm = TRUE) - 0.15
interaction_y_max <- max(interaction_anno_df_all$y, na.rm = TRUE) + 0.50

p_interaction <- ggplot(
  interaction_summary_df,
  aes(x = Diet, y = mean_log2CPM1, color = Genotype, group = Genotype)
) +
  geom_line(linewidth = 1.0) +
  geom_point(aes(shape = Diet), size = 3.0) +
  geom_errorbar(
    aes(ymin = mean_log2CPM1 - se_log2CPM1, ymax = mean_log2CPM1 + se_log2CPM1),
    width = 0.08,
    linewidth = 0.7
  )

p_interaction <- add_split_geom_label(
  p = p_interaction,
  df = interaction_anno_df,
  mapping = aes(x = x, y = y, label = label, color = Genotype),
  size = 2.90,
  fill = "white",
  alpha = 0.96,
  label.size = 0.15,
  lineheight = 0.90,
  label.padding = unit(0.08, "lines")
) +
  facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 4, labeller = facet_gene_labeller) +
  scale_color_manual(values = genotype_cols) +
  scale_shape_manual(values = diet_shape_map) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(
    xlim = c(0.72, 2.28),
    ylim = c(interaction_y_min, interaction_y_max),
    clip = "off"
  ) +
  labs(
    title = "Interaction plot: genotype-specific HID response",
    subtitle = if (show_only_significant_labels_interaction) {
      "Lines connect mean log2(CPM + 1) from ND to HID; labels shown only where within-genotype Q < 0.05"
    } else {
      "Lines connect mean log2(CPM + 1) from ND to HID within each genotype"
    },
    x = NULL,
    y = "Mean log2(CPM + 1)"
  ) +
  paper_theme_common

save_plot_pdf_png(
  p_interaction,
  file.path(combined_outdir, "Interaction_plot_target_genes_fixedY"),
  width = 15.0,
  height = 10.8,
  dpi = 450
)

# -----------------------------
# 16-11. Optional common-gene-only versions
#   Genes present in all 3 displayed sets:
#   Duox2, Duoxa2, Iyd, Slc26a4, Tg, Tpo
# -----------------------------
common_target_genes <- c("Duox2", "Duoxa2", "Iyd", "Slc26a4", "Tg", "Tpo")

common_plot_df <- combined_plot_df %>%
  filter(as.character(GeneSymbol) %in% common_target_genes)

common_anno_df_all <- combined_anno_df_all %>%
  filter(as.character(GeneSymbol) %in% common_target_genes)

common_anno_df <- combined_anno_df
if (show_only_significant_labels_combined) {
  common_anno_df <- common_anno_df %>%
    filter(as.character(GeneSymbol) %in% common_target_genes)
} else {
  common_anno_df <- common_anno_df_all
}

common_y_min <- min(common_plot_df$log2CPM1, na.rm = TRUE) - 0.15
common_y_max <- max(common_anno_df_all$y, na.rm = TRUE) + 0.55

common_mean_df <- make_mean_df_grouped(
  df = common_plot_df,
  group_cols = c("GeneSymbol", "Genotype", "Diet"),
  value_col = "log2CPM1"
)

p_common_fixed <- ggplot(
  common_plot_df,
  aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet))
) +
  geom_boxplot(
    aes(fill = Genotype),
    position = position_dodge(width = 0.72),
    width = 0.56,
    alpha = box_alpha_combined,
    outlier.shape = NA,
    linewidth = 0.68
  ) +
  geom_point(
    aes(shape = Diet),
    position = position_jitterdodge(
      jitter.width = 0.05,
      dodge.width = 0.72
    ),
    size = sample_point_size_combined,
    alpha = sample_point_alpha_combined
  ) +
  geom_point(
    data = common_mean_df,
    aes(x = Diet, y = log2CPM1, color = Genotype, group = interaction(Genotype, Diet)),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.72),
    shape = 23,
    size = mean_diamond_size_combined,
    fill = alpha("white", 0.82),
    stroke = mean_diamond_stroke_combined,
    show.legend = FALSE
  )

p_common_fixed <- add_split_geom_label(
  p = p_common_fixed,
  df = common_anno_df,
  mapping = aes(x = x, y = y, label = label, color = Genotype),
  size = 2.90,
  fill = "white",
  alpha = 0.96,
  label.size = 0.15,
  lineheight = 0.90,
  label.padding = unit(0.08, "lines")
) +
  facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 3, labeller = facet_gene_labeller) +
  scale_color_manual(values = genotype_cols) +
  scale_fill_manual(values = genotype_cols) +
  scale_shape_manual(values = diet_shape_map) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(
    xlim = c(0.72, 2.28),
    ylim = c(common_y_min, common_y_max),
    clip = "off"
  ) +
  guides(
    shape = guide_legend(order = 1, title = NULL, override.aes = list(color = "black", size = 4.0)),
    color = guide_legend(order = 2, title = NULL, override.aes = list(shape = 22, fill = "white", size = 4.2)),
    fill = "none"
  ) +
  labs(
    title = "Common target genes across WT / Slc5a5KO / Slc26a7KO",
    subtitle = if (show_only_significant_labels_combined) {
      "Genes shown in all three displayed sets; fixed y-scale; labels shown only for Q < 0.05"
    } else {
      "Genes shown in all three displayed sets; fixed y-scale"
    },
    x = NULL,
    y = "log2(CPM + 1)"
  ) +
  paper_theme_common

save_plot_pdf_png(
  p_common_fixed,
  file.path(combined_outdir, "Combined_commonTargetGenes_fixedY_allGenotypes"),
  width = 13.2,
  height = 9.4,
  dpi = 450
)

common_interaction_summary_df <- interaction_summary_df %>%
  filter(as.character(GeneSymbol) %in% common_target_genes)

common_interaction_anno_df_all <- interaction_anno_df_all %>%
  filter(as.character(GeneSymbol) %in% common_target_genes)

common_interaction_anno_df <- interaction_anno_df
if (show_only_significant_labels_interaction) {
  common_interaction_anno_df <- common_interaction_anno_df %>%
    filter(as.character(GeneSymbol) %in% common_target_genes)
} else {
  common_interaction_anno_df <- common_interaction_anno_df_all
}

common_interaction_y_min <- min(common_interaction_summary_df$mean_log2CPM1, na.rm = TRUE) - 0.15
common_interaction_y_max <- max(common_interaction_anno_df_all$y, na.rm = TRUE) + 0.50

p_interaction_common <- ggplot(
  common_interaction_summary_df,
  aes(x = Diet, y = mean_log2CPM1, color = Genotype, group = Genotype)
) +
  geom_line(linewidth = 1.0) +
  geom_point(aes(shape = Diet), size = 3.0) +
  geom_errorbar(
    aes(ymin = mean_log2CPM1 - se_log2CPM1, ymax = mean_log2CPM1 + se_log2CPM1),
    width = 0.08,
    linewidth = 0.7
  )

p_interaction_common <- add_split_geom_label(
  p = p_interaction_common,
  df = common_interaction_anno_df,
  mapping = aes(x = x, y = y, label = label, color = Genotype),
  size = 2.90,
  fill = "white",
  alpha = 0.96,
  label.size = 0.15,
  lineheight = 0.90,
  label.padding = unit(0.08, "lines")
) +
  facet_wrap(~ GeneSymbol, scales = "fixed", ncol = 3, labeller = facet_gene_labeller) +
  scale_color_manual(values = genotype_cols) +
  scale_shape_manual(values = diet_shape_map) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(
    xlim = c(0.72, 2.28),
    ylim = c(common_interaction_y_min, common_interaction_y_max),
    clip = "off"
  ) +
  labs(
    title = "Interaction plot for common target genes",
    subtitle = if (show_only_significant_labels_interaction) {
      "Fixed y-scale; genotype-specific ND to HID response; labels shown only where Q < 0.05"
    } else {
      "Fixed y-scale; genotype-specific ND to HID response"
    },
    x = NULL,
    y = "Mean log2(CPM + 1)"
  ) +
  paper_theme_common

save_plot_pdf_png(
  p_interaction_common,
  file.path(combined_outdir, "Interaction_plot_commonTargetGenes_fixedY"),
  width = 13.2,
  height = 9.4,
  dpi = 450
)

# -----------------------------
# 16-12. README
# -----------------------------
readme_lines_combined <- c(
  "Combined target-gene expression plots across WT / Slc5a5KO / Slc26a7KO",
  "",
  "Main output files:",
  "  Combined_target_expression_facetplot_fixedY_allGenotypes.pdf/png : all 3 genotypes on one figure, fixed y-scale",
  "  Combined_target_expression_facetplot_fixedY_allGenotypes_KO_self_genes_included.pdf/png : added version including Slc5a5 in Slc5a5KO and Slc26a7 in Slc26a7KO",
  "  Interaction_plot_target_genes_fixedY.pdf/png                     : interaction plot across all target genes",
  "  Combined_commonTargetGenes_fixedY_allGenotypes.pdf/png           : common genes only (Duox2, Duoxa2, Iyd, Slc26a4, Tg, Tpo)",
  "  Interaction_plot_commonTargetGenes_fixedY.pdf/png               : interaction plot for common genes only",
  "  Combined_target_summary_table.tsv/csv                           : combined FC/Q summary table",
  "  Combined_target_summary_table_KO_self_genes_included.tsv/csv     : combined FC/Q summary table for the KO-self-gene-included version",
  "  Combined_target_longformat_expression.tsv                       : combined long-format expression table",
  "  Combined_target_longformat_expression_KO_self_genes_included.tsv : long-format expression table for the KO-self-gene-included version",
  "  Interaction_plot_summary_means.tsv/csv                          : means/SE table for interaction plot",
  "  Interaction_plot_delta_HID_minus_ND.tsv/csv                     : genotype-specific delta table",
  "",
  "Revisions included in this version:",
  "  - stronger typography for titles / axes / legend / strips",
  "  - mean diamonds reduced in size so underlying sample points are easier to see",
  "  - annotation layers are removed from legends (prevents stray 'a' in legends)",
  "  - all facet-strip gene labels are italicized",
  "  - fixed-y plots use coord_cartesian() with scale_y_continuous(expand=...)",
  "",
  "Notes:",
  "  By default, labels are shown only where Q < 0.05.",
  "  KO self-gene panels are excluded in the genotype-specific summaries as originally requested.",
  "  The added KO_self_genes_included combined figure keeps Slc5a5 in Slc5a5KO and Slc26a7 in Slc26a7KO.",
  "  All FC and Q values remain available in the exported summary tables."
)

writeLines(
  readme_lines_combined,
  con = file.path(combined_outdir, "README_Combined_target_expression_plots.txt")
)

cat("\nAll combined target-gene expression plots completed successfully.\n")
cat("Combined output folder:\n")
cat(combined_outdir, "\n")
