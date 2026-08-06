# =========================================================
# Full GSEA pipeline for WT / Slc5a5KO / Slc26a7KO
# - DEG loading
# - rank generation
# - input gene ID auto-detection and ID conversion
# - msigdbr mouse GO:MF gene sets (C5 / GO:MF)
# - fgsea for 3 genotypes
# - WT HID vs ND で padj が低い順の TOP10 GO:MF term を自動抽出（正負込み）
# - dot plots
# - WT-only enrichment plots
# - enrichment plots across all genotypes
# - compact layout for enrichment plots
#   (shared genotype headers, shared row term labels, reduced repetition)
# - UPDATED:
#   * slopegraph uses numbered dots
#   * term labels moved below plot as numbered lists
#   * point size reflects FDR
#   * significant points (FDR < 0.05) have thicker borders
#   * facet_grid syntax fixed
# =========================================================

# -----------------------------
# 0. User settings
# -----------------------------
rnaseq_base <- Sys.getenv("RNASEQ_BASE", unset = "/path/to/RNAseq_Analysis")
project_dir <- file.path(rnaseq_base, "Rstudio", "GSEA_project")
input_dir   <- file.path(project_dir, "input")
output_dir  <- file.path(project_dir, "output")

dir.create(project_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(input_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir,  showWarnings = FALSE, recursive = TRUE)

out_pre   <- file.path(output_dir, "01_preprocessed")
out_fgsea <- file.path(output_dir, "02_fgsea_tables")
out_dot   <- file.path(output_dir, "03_dotplots")
out_wt    <- file.path(output_dir, "04_enrichment_WT_only")
out_all   <- file.path(output_dir, "05_enrichment_all_genotypes")

dir.create(out_pre,   showWarnings = FALSE, recursive = TRUE)
dir.create(out_fgsea, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dot,   showWarnings = FALSE, recursive = TRUE)
dir.create(out_wt,    showWarnings = FALSE, recursive = TRUE)
dir.create(out_all,   showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 1. Input files
# -----------------------------
gsea_files <- list(
  WT = file.path(input_dir, "WT_HID_vs_ND_edgeR_qvalue_full_results.txt"),
  Slc5a5_KO = file.path(input_dir, "Slc5a5KO_HID_vs_ND_edgeR_qvalue_full_results.txt"),
  Slc26a7_KO = file.path(input_dir, "Slc26a7KO_HID_vs_ND_edgeR_qvalue_full_results.txt")
)

species_name <- "Mus musculus"
msig_category <- "C5"
msig_subcategory <- "GO:MF"
minSize_val <- 10
maxSize_val <- 500
top_n_terms <- 10

# -----------------------------
# 2. Libraries
# -----------------------------
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
  library(ggrepel)
  library(patchwork)
  library(msigdbr)
  library(fgsea)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(scales)
})

theme_set(theme_bw(base_size = 16))

# -----------------------------
# 3. Check files
# -----------------------------
for (nm in names(gsea_files)) {
  if (!file.exists(gsea_files[[nm]])) {
    stop("Input file not found for ", nm, ":\n", gsea_files[[nm]])
  }
}

cat("All input files detected.\n\n")

# -----------------------------
# 4. Prepare GO:MF pathways
# -----------------------------
cat("Loading msigdbr GO:MF gene sets for mouse...\n")

msig_df <- msigdbr(
  species = species_name,
  collection = msig_category,
  subcollection = msig_subcategory
)

if (nrow(msig_df) == 0) {
  stop("No gene sets returned from msigdbr.")
}

required_msig_cols <- c("gs_name", "gene_symbol", "ncbi_gene")
missing_msig_cols <- setdiff(required_msig_cols, colnames(msig_df))
if (length(missing_msig_cols) > 0) {
  stop("msigdbr output is missing required columns: ",
       paste(missing_msig_cols, collapse = ", "))
}

readr::write_tsv(
  msig_df,
  file.path(out_pre, "msigdbr_GO_MF_mouse_full_table.tsv")
)

pathways_GO_MF <- split(as.character(msig_df$ncbi_gene), msig_df$gs_name)
pathways_GO_MF <- lapply(pathways_GO_MF, unique)

cat("Pathway count:", length(pathways_GO_MF), "\n\n")

# -----------------------------
# 5. Helper functions
# -----------------------------
clean_ensembl_version <- function(x) {
  x <- as.character(x)
  sub("\\..*$", "", x)
}

detect_gene_col <- function(df) {
  gene_col_candidates <- c(
    "gene", "Gene", "GENE",
    "symbol", "Symbol", "SYMBOL",
    "gene_symbol", "GeneSymbol", "external_gene_name",
    "track_id", "Track_ID", "trackID",
    "ensembl_gene_id", "Ensembl", "ENSEMBL", "ENSEMBLID",
    "entrez", "ENTREZ", "ENTREZID", "ENTREZ_ID"
  )
  hit <- intersect(gene_col_candidates, colnames(df))
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

infer_id_type <- function(x, gene_col_name = "") {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return("SYMBOL")
  
  x2 <- x[seq_len(min(length(x), 100))]
  gene_col_name_lower <- tolower(gene_col_name)
  
  if (grepl("ensembl", gene_col_name_lower) || grepl("^ensmusg", x2[1], ignore.case = TRUE)) {
    return("ENSEMBL")
  }
  if (grepl("entrez", gene_col_name_lower)) {
    return("ENTREZID")
  }
  if (all(grepl("^[0-9]+$", x2))) {
    return("ENTREZID")
  }
  if (grepl("track", gene_col_name_lower)) {
    if (all(grepl("^ENSMUSG", clean_ensembl_version(x2), ignore.case = TRUE))) {
      return("ENSEMBL")
    } else {
      return("SYMBOL")
    }
  }
  if (all(grepl("^ENSMUSG", clean_ensembl_version(x2), ignore.case = TRUE))) {
    return("ENSEMBL")
  }
  
  "SYMBOL"
}

convert_ids_to_entrez <- function(ids, from_type) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids) & ids != ""]
  ids <- unique(ids)
  
  if (from_type == "ENSEMBL") {
    ids <- clean_ensembl_version(ids)
  }
  
  conv <- suppressMessages(
    bitr(
      ids,
      fromType = from_type,
      toType = "ENTREZID",
      OrgDb = org.Mm.eg.db
    )
  )
  
  if (is.null(conv) || nrow(conv) == 0) {
    return(NULL)
  }
  
  conv <- dplyr::distinct(conv)
  
  if ("ENTREZID" %in% colnames(conv)) {
    conv$ENTREZID <- as.character(conv$ENTREZID)
  }
  
  conv
}

make_pathway_label <- function(x) {
  x <- as.character(x)
  out <- tools::toTitleCase(tolower(gsub("_", " ", gsub("^GOMF_", "", x))))
  out <- gsub("Nadh", "NADH", out)
  out <- gsub("Ubquinone", "Ubiquinone", out)
  out
}

wrap_term_label <- function(x, width = 28) {
  vapply(
    x,
    function(xx) paste(strwrap(xx, width = width), collapse = "\n"),
    character(1)
  )
}

make_text_panel <- function(label,
                            size = 6,
                            face = "bold",
                            hjust = 0.5,
                            x = 0.5,
                            y = 0.5) {
  ggplot() +
    annotate("text", x = x, y = y, label = label,
             size = size, fontface = face, hjust = hjust, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void()
}

make_row_label_panel <- function(label) {
  ggplot() +
    annotate("text",
             x = 1, y = 0.5,
             label = label,
             hjust = 1,
             vjust = 0.5,
             size = 4.8,
             fontface = "bold",
             lineheight = 1.0) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void()
}

make_footer_panel <- function(label) {
  ggplot() +
    annotate("text",
             x = 0.5, y = 0.5,
             label = label,
             hjust = 0.5,
             vjust = 0.5,
             size = 4.2) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void()
}

format_fdr_label <- function(x) {
  dplyr::case_when(
    is.na(x) ~ "NA",
    x < 0.001 ~ "<0.001",
    x < 0.01  ~ sprintf("%.3f", x),
    TRUE      ~ sprintf("%.2f", x)
  )
}

safe_neglog10 <- function(x) {
  ifelse(!is.na(x) & x > 0, -log10(x), NA_real_)
}

# FDR -> point size helper
rescale_fdr_size <- function(x, to = c(4.2, 9.2)) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) {
    return(rep(mean(to), length(x)))
  }
  y <- scales::rescale(x, to = to, from = rng)
  y[is.na(y)] <- to[1]
  y
}

make_enrichment_one <- function(pathway_id, ranks_entrez, fgsea_table, title_text = NULL) {
  p <- fgsea::plotEnrichment(pathways_GO_MF[[pathway_id]], ranks_entrez) +
    labs(
      title = ifelse(is.null(title_text), make_pathway_label(pathway_id), title_text),
      x = "Rank in ordered gene list",
      y = "Running enrichment score"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 10),
      panel.grid.minor = element_blank()
    )
  
  info_row <- fgsea_table %>% dplyr::filter(pathway == pathway_id)
  if (nrow(info_row) > 0) {
    nes_txt <- ifelse(is.na(info_row$NES[1]), "NA", sprintf("%.2f", info_row$NES[1]))
    fdr_txt <- format_fdr_label(info_row$padj[1])
    p <- p +
      annotate(
        "text",
        x = Inf, y = Inf,
        label = paste0("NES = ", nes_txt, "\nFDR = ", fdr_txt),
        hjust = 1.04, vjust = 1.2,
        size = 3.5
      )
  }
  p
}

# -----------------------------
# 6. Helper: prepare one DEG file
# -----------------------------
prepare_deg_for_fgsea <- function(file_path, genotype_label, outdir) {
  cat("Processing:", genotype_label, "\n")
  
  deg <- tryCatch(
    data.table::fread(file_path),
    error = function(e) stop("Failed to read ", genotype_label, ": ", e$message)
  )
  
  gene_col <- detect_gene_col(deg)
  
  if (is.na(gene_col)) {
    stop(
      "No gene identifier column found in ", genotype_label, ".\n",
      "Expected columns such as gene / symbol / track_id / ensembl / entrez."
    )
  }
  
  if (!"logFC" %in% colnames(deg)) {
    stop("Missing required column 'logFC' in ", genotype_label)
  }
  
  cat("Using gene identifier column for ", genotype_label, ": ", gene_col, "\n", sep = "")
  
  deg_clean <- deg %>%
    dplyr::rename(gene_id = dplyr::all_of(gene_col)) %>%
    dplyr::filter(!is.na(gene_id), gene_id != "", !is.na(logFC)) %>%
    dplyr::mutate(gene_id = as.character(gene_id)) %>%
    dplyr::distinct(gene_id, .keep_all = TRUE)
  
  id_type <- infer_id_type(deg_clean$gene_id, gene_col)
  cat("Inferred ID type for ", genotype_label, ": ", id_type, "\n", sep = "")
  
  readr::write_tsv(
    deg_clean,
    file.path(outdir, paste0(genotype_label, "_DEG_cleaned.tsv"))
  )
  
  ranks_input <- deg_clean$logFC
  names(ranks_input) <- deg_clean$gene_id
  ranks_input <- sort(ranks_input, decreasing = TRUE)
  
  readr::write_tsv(
    data.frame(
      input_gene_id = names(ranks_input),
      rank_score = as.numeric(ranks_input),
      stringsAsFactors = FALSE
    ),
    file.path(outdir, paste0(genotype_label, "_ranked_inputIDs.tsv"))
  )
  
  gene_conversion <- convert_ids_to_entrez(names(ranks_input), id_type)
  
  if (is.null(gene_conversion) || nrow(gene_conversion) == 0) {
    stop(
      "ID conversion to ENTREZID failed for ", genotype_label, ".\n",
      "Detected input type: ", id_type, "\n",
      "Please confirm whether the gene column contains valid mouse SYMBOL / ENSEMBL / ENTREZ IDs."
    )
  }
  
  from_col <- setdiff(colnames(gene_conversion), "ENTREZID")[1]
  
  gene_conversion <- gene_conversion %>%
    dplyr::mutate(
      input_id = as.character(.data[[from_col]]),
      ENTREZID = as.character(ENTREZID)
    ) %>%
    dplyr::distinct(input_id, .keep_all = TRUE)
  
  readr::write_tsv(
    gene_conversion,
    file.path(outdir, paste0(genotype_label, "_input_to_entrez.tsv"))
  )
  
  matched_ids <- gene_conversion$input_id
  ranks_entrez_df <- data.frame(
    input_id = matched_ids,
    ENTREZID = gene_conversion$ENTREZID[match(matched_ids, gene_conversion$input_id)],
    rank_score = as.numeric(ranks_input[matched_ids]),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(ENTREZID), !is.na(rank_score)) %>%
    dplyr::group_by(ENTREZID) %>%
    dplyr::summarise(rank_score = max(rank_score), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(rank_score))
  
  ranks_entrez <- ranks_entrez_df$rank_score
  names(ranks_entrez) <- ranks_entrez_df$ENTREZID
  ranks_entrez <- sort(ranks_entrez, decreasing = TRUE)
  
  readr::write_tsv(
    ranks_entrez_df,
    file.path(outdir, paste0(genotype_label, "_ranked_ENTREZ.tsv"))
  )
  
  list(
    deg = deg_clean,
    ranks_input = ranks_input,
    ranks_entrez = ranks_entrez,
    conversion = gene_conversion,
    gene_col_used = gene_col,
    id_type = id_type
  )
}

# -----------------------------
# 7. Helper: run fgsea
# -----------------------------
run_fgsea_one <- function(ranks_entrez, genotype_label, pathways_list, outdir) {
  cat("Running fgsea for:", genotype_label, "\n")
  
  fgsea_res <- suppressWarnings(
    fgsea::fgsea(
      pathways = pathways_list,
      stats = ranks_entrez,
      minSize = minSize_val,
      maxSize = maxSize_val
    )
  )
  
  fgsea_res <- as.data.frame(fgsea_res)
  
  if (!"padj" %in% colnames(fgsea_res)) {
    stop("fgsea result for ", genotype_label, " does not contain padj.")
  }
  
  fgsea_res <- fgsea_res %>%
    dplyr::arrange(padj, dplyr::desc(abs(NES)))
  
  readr::write_tsv(
    fgsea_res,
    file.path(outdir, paste0(genotype_label, "_fgsea_GO_MF_results.tsv"))
  )
  
  sig_res <- fgsea_res %>%
    dplyr::filter(!is.na(padj), padj < 0.05)
  
  readr::write_tsv(
    sig_res,
    file.path(outdir, paste0(genotype_label, "_fgsea_GO_MF_significant.tsv"))
  )
  
  fgsea_res
}

# -----------------------------
# 8. Run preprocessing + fgsea for all genotypes
# -----------------------------
prep_list <- list()
fgsea_list <- list()

for (nm in names(gsea_files)) {
  prep_list[[nm]] <- prepare_deg_for_fgsea(
    file_path = gsea_files[[nm]],
    genotype_label = nm,
    outdir = out_pre
  )
  
  fgsea_list[[nm]] <- run_fgsea_one(
    ranks_entrez = prep_list[[nm]]$ranks_entrez,
    genotype_label = nm,
    pathways_list = pathways_GO_MF,
    outdir = out_fgsea
  )
}

cat("\nAll 3 fgsea analyses completed.\n\n")

# -----------------------------
# 9. Select WT TOP10 terms by padj (positive + negative)
# -----------------------------
cat("Selecting WT TOP10 GO:MF terms by padj (positive + negative)...\n")

selected_terms <- fgsea_list$WT %>%
  dplyr::filter(!is.na(padj), padj < 0.05) %>%
  dplyr::arrange(padj, dplyr::desc(abs(NES))) %>%
  dplyr::slice_head(n = top_n_terms) %>%
  dplyr::pull(pathway)

if (length(selected_terms) == 0) {
  stop("No significant WT terms found for TOP selection.")
}

if (length(selected_terms) < top_n_terms) {
  warning("Only ", length(selected_terms), " WT terms met criteria; using available terms.")
}

representative_terms <- selected_terms

cat("Selected WT TOP terms:\n")
print(selected_terms)

selected_terms_info <- fgsea_list$WT %>%
  dplyr::filter(pathway %in% selected_terms) %>%
  dplyr::mutate(
    direction = ifelse(NES > 0, "positive", "negative"),
    label = make_pathway_label(pathway)
  ) %>%
  dplyr::select(pathway, label, NES, padj, direction)

readr::write_tsv(
  selected_terms_info,
  file.path(out_pre, "WT_TOP10_terms_selected_by_padj_positive_and_negative.tsv")
)

# -----------------------------
# 10. Build combined table for selected dot plot terms
# -----------------------------
make_selected_term_table <- function(fgsea_res, genotype_label, genotype_key, selected_terms) {
  df <- fgsea_res %>%
    dplyr::filter(pathway %in% selected_terms) %>%
    dplyr::mutate(
      genotype = genotype_label,
      genotype_key = genotype_key
    )
  
  missing_terms <- setdiff(selected_terms, df$pathway)
  if (length(missing_terms) > 0) {
    fill_df <- data.frame(
      pathway = missing_terms,
      pval = NA_real_,
      padj = NA_real_,
      ES = NA_real_,
      NES = NA_real_,
      size = NA_real_,
      leadingEdge = I(vector("list", length(missing_terms))),
      genotype = genotype_label,
      genotype_key = genotype_key,
      stringsAsFactors = FALSE
    )
    df <- dplyr::bind_rows(df, fill_df)
  }
  
  df %>%
    dplyr::mutate(
      neglog10FDR = ifelse(!is.na(padj) & padj > 0, -log10(padj), NA_real_)
    )
}

selected_plot_df <- dplyr::bind_rows(
  make_selected_term_table(fgsea_list$WT, "WT", "WT", selected_terms),
  make_selected_term_table(fgsea_list$Slc5a5_KO, "Slc5a5 KO", "Slc5a5_KO", selected_terms),
  make_selected_term_table(fgsea_list$Slc26a7_KO, "Slc26a7 KO", "Slc26a7_KO", selected_terms)
)

selected_labels <- setNames(make_pathway_label(selected_terms), selected_terms)

selected_direction_from_wt <- fgsea_list$WT %>%
  dplyr::filter(pathway %in% selected_terms) %>%
  dplyr::mutate(direction_group = ifelse(NES > 0, "HID-up", "HID-down")) %>%
  dplyr::select(pathway, direction_group)

selected_plot_df <- selected_plot_df %>%
  dplyr::left_join(selected_direction_from_wt, by = "pathway") %>%
  dplyr::mutate(
    pathway_label = selected_labels[pathway],
    genotype = factor(genotype, levels = c("WT", "Slc5a5 KO", "Slc26a7 KO"))
  )

# -----------------------------
# 10b. Keep pathway order strictly based on WT padj ranking
#      + assign stable term IDs for numbered plots
#      + derive FDR-based point sizes
# -----------------------------
ordering_df <- fgsea_list$WT %>%
  dplyr::filter(pathway %in% selected_terms) %>%
  dplyr::mutate(
    pathway_label = selected_labels[pathway],
    direction_group = ifelse(NES > 0, "HID-up", "HID-down")
  ) %>%
  dplyr::arrange(padj, dplyr::desc(abs(NES))) %>%
  dplyr::mutate(term_id = dplyr::row_number()) %>%
  dplyr::select(term_id, pathway, pathway_label, direction_group, pval, padj, ES, NES, size)

pathway_order <- rev(ordering_df$pathway_label)
term_id_map   <- setNames(ordering_df$term_id, ordering_df$pathway)

selected_plot_df <- selected_plot_df %>%
  dplyr::mutate(
    term_id = unname(term_id_map[pathway]),
    pathway_label_chr = as.character(pathway_label),
    pathway_label = factor(pathway_label, levels = pathway_order),
    direction_group = factor(direction_group, levels = c("HID-up", "HID-down")),
    sig_flag = !is.na(padj) & padj < 0.05,
    point_stroke = ifelse(sig_flag, 1.1, 0.3),
    neglog10FDR = safe_neglog10(padj)
  )

selected_plot_df$point_size_fdr <- rescale_fdr_size(selected_plot_df$neglog10FDR, to = c(4.2, 10.5))

readr::write_tsv(
  selected_plot_df,
  file.path(out_dot, "Selected_GSEA_terms_summary_WT_TOP10.tsv")
)

readr::write_tsv(
  ordering_df,
  file.path(out_dot, "Selected_GSEA_terms_ordering_metrics_WT_TOP10.tsv")
)

# -----------------------------
# 10c. Quantify attenuation of WT-selected TOP10 terms
# -----------------------------
cat("Quantifying graded attenuation of WT-selected TOP10 terms...\n")

attenuation_df <- selected_plot_df %>%
  dplyr::select(pathway, pathway_label, genotype_key, NES, padj, neglog10FDR) %>%
  tidyr::pivot_wider(
    names_from = genotype_key,
    values_from = c(NES, padj, neglog10FDR),
    names_sep = "__"
  )

attenuation_5a5 <- attenuation_df %>%
  dplyr::filter(!is.na(NES__WT), !is.na(NES__Slc5a5_KO)) %>%
  dplyr::mutate(comparison = "Slc5a5 KO vs WT")

attenuation_26a7 <- attenuation_df %>%
  dplyr::filter(!is.na(NES__WT), !is.na(NES__Slc26a7_KO)) %>%
  dplyr::mutate(comparison = "Slc26a7 KO vs WT")

calc_metrics <- function(df, y_col) {
  x <- df$NES__WT
  y <- df[[y_col]]
  
  cor_pearson <- suppressWarnings(cor(x, y, method = "pearson"))
  cor_spearman <- suppressWarnings(cor(x, y, method = "spearman"))
  
  fit <- lm(y ~ x)
  sm <- summary(fit)
  
  data.frame(
    n_terms = length(x),
    pearson_r = unname(cor_pearson),
    spearman_rho = unname(cor_spearman),
    intercept = unname(coef(fit)[1]),
    slope = unname(coef(fit)[2]),
    r_squared = sm$r.squared,
    p_value_slope = coef(sm)[2, 4],
    stringsAsFactors = FALSE
  )
}

metrics_5a5 <- calc_metrics(attenuation_5a5, "NES__Slc5a5_KO") %>%
  dplyr::mutate(comparison = "Slc5a5 KO vs WT")

metrics_26a7 <- calc_metrics(attenuation_26a7, "NES__Slc26a7_KO") %>%
  dplyr::mutate(comparison = "Slc26a7 KO vs WT")

attenuation_metrics <- dplyr::bind_rows(metrics_5a5, metrics_26a7) %>%
  dplyr::select(
    comparison, n_terms,
    pearson_r, spearman_rho,
    intercept, slope, r_squared, p_value_slope
  )

print(attenuation_metrics)

readr::write_tsv(
  attenuation_metrics,
  file.path(out_dot, "GSEA_TOP10_WT_based_attenuation_metrics.tsv")
)

attenuation_points_5a5 <- attenuation_5a5 %>%
  dplyr::transmute(
    pathway,
    pathway_label = as.character(pathway_label),
    comparison = "Slc5a5 KO vs WT",
    WT_NES = NES__WT,
    KO_NES = NES__Slc5a5_KO,
    WT_padj = padj__WT,
    KO_padj = padj__Slc5a5_KO
  )

attenuation_points_26a7 <- attenuation_26a7 %>%
  dplyr::transmute(
    pathway,
    pathway_label = as.character(pathway_label),
    comparison = "Slc26a7 KO vs WT",
    WT_NES = NES__WT,
    KO_NES = NES__Slc26a7_KO,
    WT_padj = padj__WT,
    KO_padj = padj__Slc26a7_KO
  )

attenuation_points_all <- dplyr::bind_rows(
  attenuation_points_5a5,
  attenuation_points_26a7
)

readr::write_tsv(
  attenuation_points_all,
  file.path(out_dot, "GSEA_TOP10_WT_based_attenuation_points.tsv")
)

label_5a5 <- attenuation_metrics %>%
  dplyr::filter(comparison == "Slc5a5 KO vs WT") %>%
  dplyr::mutate(
    label = paste0(
      "Pearson r = ", sprintf("%.2f", pearson_r),
      "\nSpearman rho = ", sprintf("%.2f", spearman_rho),
      "\nSlope = ", sprintf("%.2f", slope),
      "\nR² = ", sprintf("%.2f", r_squared),
      "\nP(slope) = ", formatC(p_value_slope, format = "e", digits = 2)
    )
  ) %>%
  dplyr::pull(label)

label_26a7 <- attenuation_metrics %>%
  dplyr::filter(comparison == "Slc26a7 KO vs WT") %>%
  dplyr::mutate(
    label = paste0(
      "Pearson r = ", sprintf("%.2f", pearson_r),
      "\nSpearman rho = ", sprintf("%.2f", spearman_rho),
      "\nSlope = ", sprintf("%.2f", slope),
      "\nR² = ", sprintf("%.2f", r_squared),
      "\nP(slope) = ", formatC(p_value_slope, format = "e", digits = 2)
    )
  ) %>%
  dplyr::pull(label)

all_x <- c(attenuation_points_all$WT_NES)
all_y <- c(attenuation_points_all$KO_NES)
xy_lim <- range(c(all_x, all_y), na.rm = TRUE)
xy_pad <- diff(xy_lim) * 0.08
if (is.na(xy_pad) || xy_pad == 0) xy_pad <- 0.3
xy_lim <- c(xy_lim[1] - xy_pad, xy_lim[2] + xy_pad)

p_attn_5a5 <- ggplot(
  attenuation_points_5a5,
  aes(x = WT_NES, y = KO_NES)
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", linewidth = 0.7, colour = "grey50") +
  geom_point(size = 3.8, shape = 21, fill = "#c65d51", colour = "black", stroke = 0.3) +
  ggrepel::geom_text_repel(
    aes(label = pathway_label),
    size = 3.8,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.size = 0.3
  ) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9, colour = "#8f2721") +
  annotate(
    "text",
    x = xy_lim[1] + 0.03 * diff(xy_lim),
    y = xy_lim[2] - 0.03 * diff(xy_lim),
    label = label_5a5,
    hjust = 0, vjust = 1,
    size = 4.2
  ) +
  coord_cartesian(xlim = xy_lim, ylim = xy_lim) +
  labs(
    title = "Attenuation of WT-selected TOP10 terms",
    subtitle = "Slc5a5 KO vs WT",
    x = "WT NES",
    y = "Slc5a5 KO NES"
  ) +
  theme_bw(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 14),
    panel.grid.minor = element_blank()
  )

p_attn_26a7 <- ggplot(
  attenuation_points_26a7,
  aes(x = WT_NES, y = KO_NES)
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", linewidth = 0.7, colour = "grey50") +
  geom_point(size = 3.8, shape = 21, fill = "#d9b7ae", colour = "black", stroke = 0.3) +
  ggrepel::geom_text_repel(
    aes(label = pathway_label),
    size = 3.8,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.size = 0.3
  ) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9, colour = "#8f2721") +
  annotate(
    "text",
    x = xy_lim[1] + 0.03 * diff(xy_lim),
    y = xy_lim[2] - 0.03 * diff(xy_lim),
    label = label_26a7,
    hjust = 0, vjust = 1,
    size = 4.2
  ) +
  coord_cartesian(xlim = xy_lim, ylim = xy_lim) +
  labs(
    title = "Attenuation of WT-selected TOP10 terms",
    subtitle = "Slc26a7 KO vs WT",
    x = "WT NES",
    y = "Slc26a7 KO NES"
  ) +
  theme_bw(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 14),
    panel.grid.minor = element_blank()
  )

p_attn_combined <- p_attn_5a5 + p_attn_26a7 +
  patchwork::plot_annotation(
    title = "Quantification of graded attenuation in WT-selected TOP10 GO:MF terms",
    subtitle = "Directionality is compared by correlation; magnitude attenuation is quantified by regression slope",
    theme = theme(
      plot.title = element_text(face = "bold", size = 20),
      plot.subtitle = element_text(size = 13)
    )
  )

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_combined.pdf"),
  p_attn_combined, width = 16, height = 7, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_combined.png"),
  p_attn_combined, width = 16, height = 7, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_Slc5a5KO_vs_WT.pdf"),
  p_attn_5a5, width = 8, height = 7, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_Slc5a5KO_vs_WT.png"),
  p_attn_5a5, width = 8, height = 7, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_Slc26a7KO_vs_WT.pdf"),
  p_attn_26a7, width = 8, height = 7, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_attenuation_scatter_Slc26a7KO_vs_WT.png"),
  p_attn_26a7, width = 8, height = 7, dpi = 300
)

# -----------------------------
# 10d. Slopegraph / paired plot for WT-selected TOP10 terms
#      UPDATED:
#      - numbered dots
#      - labels moved below plot as genotype-wise lists
#      - point size reflects FDR
#      - significant points have thicker borders
# -----------------------------
cat("Generating slopegraph / paired plot for WT-selected TOP10 terms...\n")

slope_df <- selected_plot_df %>%
  dplyr::filter(!is.na(NES)) %>%
  dplyr::mutate(
    genotype = factor(genotype, levels = c("WT", "Slc5a5 KO", "Slc26a7 KO")),
    pathway_label_chr = as.character(pathway_label),
    stroke_val = ifelse(!is.na(padj) & padj < 0.05, 1.15, 0.30),
    point_size_fdr = ifelse(is.na(point_size_fdr), 4.2, point_size_fdr)
  ) %>%
  dplyr::arrange(term_id, genotype)

readr::write_tsv(
  slope_df %>%
    dplyr::select(
      term_id, pathway, pathway_label = pathway_label_chr,
      genotype, genotype_key, NES, padj, neglog10FDR, point_size_fdr
    ),
  file.path(out_dot, "GSEA_TOP10_slopegraph_input.tsv")
)

make_genotype_label_block <- function(df_one_genotype, x_pos, title_text) {
  label_text <- df_one_genotype %>%
    dplyr::arrange(term_id) %>%
    dplyr::mutate(
      fdr_txt = ifelse(is.na(padj), "NA", format_fdr_label(padj)),
      line_txt = paste0(term_id, ". ", pathway_label_chr, "  [FDR=", fdr_txt, "]")
    ) %>%
    dplyr::pull(line_txt) %>%
    paste(collapse = "\n")
  
  data.frame(
    x = x_pos,
    label = paste0(title_text, "\n", label_text),
    stringsAsFactors = FALSE
  )
}

label_block_df <- dplyr::bind_rows(
  make_genotype_label_block(
    slope_df %>% dplyr::filter(genotype == "WT") %>% dplyr::select(term_id, pathway_label_chr, padj),
    x_pos = 1,
    title_text = "WT"
  ),
  make_genotype_label_block(
    slope_df %>% dplyr::filter(genotype == "Slc5a5 KO") %>% dplyr::select(term_id, pathway_label_chr, padj),
    x_pos = 2,
    title_text = "Slc5a5 KO"
  ),
  make_genotype_label_block(
    slope_df %>% dplyr::filter(genotype == "Slc26a7 KO") %>% dplyr::select(term_id, pathway_label_chr, padj),
    x_pos = 3,
    title_text = "Slc26a7 KO"
  )
)

y_min_main <- min(slope_df$NES, na.rm = TRUE)
y_max_main <- max(slope_df$NES, na.rm = TRUE)
y_span <- y_max_main - y_min_main
if (!is.finite(y_span) || y_span == 0) y_span <- 1

label_block_y <- y_min_main - y_span * 0.42
y_limits_all  <- c(y_min_main - y_span * 0.95, y_max_main + y_span * 0.08)

p_slope <- ggplot(
  slope_df,
  aes(x = genotype, y = NES, group = term_id)
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_line(linewidth = 0.9, alpha = 0.75, colour = "grey40") +
  geom_point(
    aes(fill = NES, size = neglog10FDR, stroke = stroke_val),
    shape = 21, colour = "black"
  ) +
  geom_text(
    aes(label = term_id),
    size = 3.1,
    fontface = "bold",
    colour = "black"
  ) +
  scale_fill_gradient2(
    name = "NES",
    low = "#d9b7ae",
    mid = "white",
    high = "#b1463c",
    midpoint = 0,
    na.value = "grey90"
  ) +
  scale_size_continuous(
    name = expression(-log[10](FDR)),
    range = c(4.2, 9.2)
  ) +
  coord_cartesian(
    ylim = y_limits_all,
    xlim = c(0.55, 3.45),
    clip = "off"
  ) +
  geom_text(
    data = label_block_df,
    aes(x = x, y = label_block_y, label = label),
    inherit.aes = FALSE,
    hjust = 0.5,
    vjust = 1,
    size = 3.1,
    lineheight = 1.02
  ) +
  labs(
    title = "Paired NES trajectories across genotypes",
    subtitle = "WT-selected TOP10 GO:MF terms (numbered; point size reflects FDR)",
    x = NULL,
    y = "Normalized enrichment score (NES)"
  ) +
  theme_bw(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 13),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 13),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.25, colour = "grey88"),
    plot.margin = margin(15, 30, 300, 30),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10)
  )

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_slopegraph_paired_NES_numbered.pdf"),
  p_slope, width = 16, height = 12.5, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_slopegraph_paired_NES_numbered.png"),
  p_slope, width = 16, height = 12.5, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_slopegraph_paired_NES.pdf"),
  p_slope, width = 16, height = 12.5, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_TOP10_slopegraph_paired_NES.png"),
  p_slope, width = 16, height = 12.5, dpi = 300
)

readr::write_tsv(
  slope_df %>%
    dplyr::distinct(term_id, pathway, pathway_label_chr) %>%
    dplyr::arrange(term_id) %>%
    dplyr::rename(pathway_label = pathway_label_chr),
  file.path(out_dot, "GSEA_TOP10_term_number_dictionary.tsv")
)

# -----------------------------
# 11. Dot plot without NES labels
#      UPDATED: significant points have thicker borders
# -----------------------------
p_dot_basic <- ggplot(
  selected_plot_df %>% dplyr::filter(!is.na(NES)),
  aes(x = genotype, y = pathway_label)
) +
  geom_point(
    aes(size = neglog10FDR, fill = NES, stroke = point_stroke),
    shape = 21, color = "black", alpha = 0.90
  ) +
  scale_fill_gradient(
    name = "NES",
    low = "#f3d7d1",
    high = "#8f2721",
    na.value = "grey90"
  ) +
  scale_size_continuous(
    name = expression(-log[10](FDR)),
    range = c(4, 18)
  ) +
  facet_grid(direction_group ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "GSEA dot plot across 3 genotypes",
    subtitle = "Top 10 WT GO molecular function terms ranked by padj (HID vs ND, positive and negative)",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 22),
    plot.subtitle = element_text(size = 14),
    axis.text.x = element_text(size = 15, face = "bold"),
    axis.text.y = element_text(size = 15),
    strip.text.y = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 12)
  )

ggsave(
  file.path(out_dot, "Figure_GSEA_dotplot_3groups_GO_MF_WT_TOP10.pdf"),
  p_dot_basic, width = 14, height = 12, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_dotplot_3groups_GO_MF_WT_TOP10.png"),
  p_dot_basic, width = 14, height = 12, dpi = 300
)

# -----------------------------
# 12. Dot plot with NES labels
#      FIXED: facet_grid syntax
#      UPDATED: significant points have thicker borders
# -----------------------------
p_dot_label <- ggplot(
  selected_plot_df %>% dplyr::filter(!is.na(NES)),
  aes(x = genotype, y = pathway_label)
) +
  geom_point(
    aes(size = neglog10FDR, fill = NES, stroke = point_stroke),
    shape = 21, color = "black", alpha = 0.90
  ) +
  geom_text(aes(label = sprintf("%.2f", NES)), size = 4.2, fontface = "bold") +
  scale_size_continuous(
    name = expression(-log[10](FDR)),
    range = c(4, 18)
  ) +
  scale_fill_gradient(
    name = "NES",
    low = "#f3d7d1",
    high = "#8f2721",
    na.value = "grey90"
  ) +
  facet_grid(direction_group ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "GSEA dot plot with NES labels",
    subtitle = "Top 10 WT GO molecular function terms ranked by padj (HID vs ND, positive and negative)",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 20),
    plot.subtitle = element_text(size = 14),
    axis.text.x = element_text(size = 15, face = "bold"),
    axis.text.y = element_text(size = 15),
    strip.text.y = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 12)
  )

ggsave(
  file.path(out_dot, "Figure_GSEA_dotplot_3groups_GO_MF_WT_TOP10_withNES.pdf"),
  p_dot_label, width = 14, height = 12, dpi = 300
)

ggsave(
  file.path(out_dot, "Figure_GSEA_dotplot_3groups_GO_MF_WT_TOP10_withNES.png"),
  p_dot_label, width = 14, height = 12, dpi = 300
)

# -----------------------------
# 13. WT-only enrichment plots for selected TOP terms
# -----------------------------
cat("Generating WT-only enrichment plots...\n")

wt_plots <- lapply(selected_terms, function(term) {
  make_enrichment_one(
    pathway_id = term,
    ranks_entrez = prep_list$WT$ranks_entrez,
    fgsea_table = fgsea_list$WT,
    title_text = make_pathway_label(term)
  )
})

names(wt_plots) <- selected_terms

p_wt_combined <- wrap_plots(wt_plots, ncol = 2) +
  patchwork::plot_annotation(
    title = "WT-only enrichment plots for WT-selected TOP10 GO:MF terms",
    subtitle = "Terms selected by padj from WT HID vs ND",
    theme = theme(
      plot.title = element_text(face = "bold", size = 20),
      plot.subtitle = element_text(size = 13)
    )
  )

ggsave(
  file.path(out_wt, "Figure_enrichmentplots_WT_only_TOP10.pdf"),
  p_wt_combined, width = 14, height = 28, dpi = 300
)

ggsave(
  file.path(out_wt, "Figure_enrichmentplots_WT_only_TOP10.png"),
  p_wt_combined, width = 14, height = 28, dpi = 300
)

# -----------------------------
# 14. Enrichment plots across all genotypes (compact layout)
# -----------------------------
cat("Generating enrichment plots across all genotypes (compact layout)...\n")

header_blank <- plot_spacer()
header_wt    <- make_text_panel("WT", size = 6, face = "bold")
header_5a5   <- make_text_panel("Slc5a5 KO", size = 6, face = "bold")
header_26a7  <- make_text_panel("Slc26a7 KO", size = 6, face = "bold")

body_plots <- list()

for (term in selected_terms) {
  term_label <- make_pathway_label(term)
  
  row_label <- make_row_label_panel(wrap_term_label(term_label, width = 28))
  
  p_wt <- make_enrichment_one(
    pathway_id = term,
    ranks_entrez = prep_list$WT$ranks_entrez,
    fgsea_table = fgsea_list$WT,
    title_text = NULL
  ) + theme(plot.title = element_blank())
  
  p_5a5 <- make_enrichment_one(
    pathway_id = term,
    ranks_entrez = prep_list$Slc5a5_KO$ranks_entrez,
    fgsea_table = fgsea_list$Slc5a5_KO,
    title_text = NULL
  ) + theme(plot.title = element_blank())
  
  p_26a7 <- make_enrichment_one(
    pathway_id = term,
    ranks_entrez = prep_list$Slc26a7_KO$ranks_entrez,
    fgsea_table = fgsea_list$Slc26a7_KO,
    title_text = NULL
  ) + theme(plot.title = element_blank())
  
  body_plots <- c(body_plots, list(row_label, p_wt, p_5a5, p_26a7))
}

footer_left <- plot_spacer()
footer_main <- make_footer_panel(
  "X-axis: Rank in ordered gene list    |    Y-axis: Running enrichment score"
)
footer_right1 <- plot_spacer()
footer_right2 <- plot_spacer()

p_all_combined <- (
  header_blank + header_wt + header_5a5 + header_26a7
) / wrap_plots(
  body_plots,
  ncol = 4,
  widths = c(0.38, 1, 1, 1)
) / (
  footer_left + footer_main + footer_right1 + footer_right2
) +
  plot_layout(heights = c(0.06, 1, 0.05)) +
  patchwork::plot_annotation(
    title = "Selected GSEA enrichment plots across genotypes",
    subtitle = "Fixed GO molecular function terms selected from WT (compact layout)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 20),
      plot.subtitle = element_text(size = 13)
    )
  )

ggsave(
  file.path(out_all, "Figure_enrichmentplots_selected_3groups_TOP10_compact.pdf"),
  p_all_combined, width = 17, height = 34, dpi = 300
)

ggsave(
  file.path(out_all, "Figure_enrichmentplots_selected_3groups_TOP10_compact.png"),
  p_all_combined, width = 17, height = 34, dpi = 300
)

ggsave(
  file.path(out_all, "Figure_enrichmentplots_selected_3groups_TOP10.pdf"),
  p_all_combined, width = 17, height = 34, dpi = 300
)

ggsave(
  file.path(out_all, "Figure_enrichmentplots_selected_3groups_TOP10.png"),
  p_all_combined, width = 17, height = 34, dpi = 300
)

# -----------------------------
# 15. Export selected term summary across genotypes
# -----------------------------
selected_term_summary <- dplyr::bind_rows(
  fgsea_list$WT %>% dplyr::mutate(genotype = "WT"),
  fgsea_list$Slc5a5_KO %>% dplyr::mutate(genotype = "Slc5a5 KO"),
  fgsea_list$Slc26a7_KO %>% dplyr::mutate(genotype = "Slc26a7 KO")
) %>%
  dplyr::filter(pathway %in% selected_terms) %>%
  dplyr::mutate(
    pathway_label = make_pathway_label(pathway),
    neglog10FDR = ifelse(!is.na(padj) & padj > 0, -log10(padj), NA_real_)
  ) %>%
  dplyr::select(
    genotype, pathway, pathway_label, size, ES, NES, pval, padj, neglog10FDR
  ) %>%
  dplyr::arrange(pathway, genotype)

readr::write_tsv(
  selected_term_summary,
  file.path(out_fgsea, "Selected_WT_TOP10_terms_across_genotypes.tsv")
)

# -----------------------------
# 16. Final message
# -----------------------------
cat("\nAll analyses and plots completed successfully.\n")
cat("Output directories:\n")
cat(" - Preprocessed tables: ", out_pre, "\n", sep = "")
cat(" - fgsea tables:        ", out_fgsea, "\n", sep = "")
cat(" - Dotplots:            ", out_dot, "\n", sep = "")
cat(" - WT enrichments:      ", out_wt, "\n", sep = "")
cat(" - All-genotype plots:  ", out_all, "\n", sep = "")
