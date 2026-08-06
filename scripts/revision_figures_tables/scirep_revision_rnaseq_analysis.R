# =========================================================
# Scientific Reports revision: RNA-seq analyses
# Reviewer-highlighted RNA-seq items addressed:
# 1) expression of thyroid-function/iodide-handling genes:
#    Tshr, Cftr, Clcn5, Ano1
# 2) formal genotype x diet interaction model, including
#    Slc26a7KO vs Slc5a5KO HID response contrast
# 3) pathway analysis based on interaction coefficients
# 4) volcano plots with y-axis correctly labeled as -log10(q-value)
# =========================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(qvalue)
  library(fgsea)
  library(msigdbr)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
})

out_root <- "Scirep20260804_revision_RNAseq"
outdir <- file.path(out_root, "results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "rank_files_for_repository_or_webgestalt"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "pathway_interaction_fgsea"), recursive = TRUE, showWarnings = FALSE)

candidate_count_files <- c("gene_count_matrix.csv", "gene_count_matrix(3).csv")
count_file <- candidate_count_files[file.exists(candidate_count_files)][1]
if (is.na(count_file)) {
  stop("Count file not found: gene_count_matrix.csv or gene_count_matrix(3).csv")
}

q_cutoff <- 0.05
logfc_cutoff <- 1
genes_for_reviewer <- c("Tshr", "Cftr", "Clcn5", "Ano1")

geno_cols <- c(
  "WT" = "#4D4D4D",
  "Slc26a7_KO" = "#C44E52",
  "Slc5a5_KO" = "#4C72B0"
)

geno_cols_pretty <- c(
  "WT" = "#4D4D4D",
  "Slc5a5KO" = "#4C72B0",
  "Slc26a7KO" = "#C44E52"
)

diet_shape_map <- c("ND" = 16, "HID" = 17)

plain_genotype_label <- function(x) {
  x <- as.character(x)
  x[x == "Slc26a7_KO"] <- "Slc26a7KO"
  x[x == "Slc5a5_KO"] <- "Slc5a5KO"
  x
}

normalize_mouse_gene_case <- function(x) {
  x <- as.character(x)
  ifelse(
    grepl("^[A-Za-z][A-Za-z0-9]*$", x),
    paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x)))),
    x
  )
}

format_q <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < 1e-4, formatC(x, format = "e", digits = 2), sprintf("%.4f", x)))
}

make_qvalues <- function(p) {
  q <- tryCatch(
    qvalue::qvalue(p)$qvalues,
    error = function(e) p.adjust(p, method = "BH")
  )
  q
}

read_counts_and_metadata <- function(count_file) {
  counts_raw <- read.csv(count_file, row.names = 1, check.names = FALSE)
  counts <- as.matrix(counts_raw)
  mode(counts) <- "numeric"
  if (anyNA(counts)) stop("Count matrix contains NA values after numeric conversion.")

  sample_names <- colnames(counts)
  meta <- data.frame(sample = sample_names, stringsAsFactors = FALSE, row.names = sample_names)
  meta$genotype <- ifelse(
    grepl("26a7KO", sample_names, ignore.case = TRUE), "Slc26a7_KO",
    ifelse(grepl("5a5KO", sample_names, ignore.case = TRUE), "Slc5a5_KO", "WT")
  )
  meta$diet <- ifelse(grepl("HID", sample_names, ignore.case = TRUE), "HID", "ND")
  meta$genotype <- factor(meta$genotype, levels = c("WT", "Slc26a7_KO", "Slc5a5_KO"))
  meta$diet <- factor(meta$diet, levels = c("ND", "HID"))
  meta$group <- factor(
    paste(meta$genotype, meta$diet, sep = "_"),
    levels = c("WT_ND", "WT_HID", "Slc26a7_KO_ND", "Slc26a7_KO_HID", "Slc5a5_KO_ND", "Slc5a5_KO_HID")
  )
  list(counts = counts, meta = meta)
}

run_lrt_contrast <- function(fit, contrast_vec, contrast_name) {
  lrt <- glmLRT(fit, contrast = contrast_vec)
  res <- topTags(lrt, n = Inf, sort.by = "none")$table
  res$FDR <- p.adjust(res$PValue, method = "BH")
  res$QValue <- make_qvalues(res$PValue)
  res$gene <- rownames(res)
  res$contrast <- contrast_name
  res[, c("gene", setdiff(colnames(res), "gene"))]
}

plot_volcano <- function(res, out_prefix, title_text) {
  df <- res
  df$minusLog10Q <- -log10(pmax(df$QValue, 1e-300))
  df$gene_display <- normalize_mouse_gene_case(df$gene)
  df$Significance <- "NS"
  df$Significance[df$QValue < q_cutoff & df$logFC >= logfc_cutoff] <- "Up"
  df$Significance[df$QValue < q_cutoff & df$logFC <= -logfc_cutoff] <- "Down"
  df$is_reviewer_gene <- df$gene_display %in% genes_for_reviewer

  label_df <- df[df$is_reviewer_gene | df$Significance %in% c("Up", "Down"), , drop = FALSE]
  label_df <- label_df[order(label_df$QValue, -abs(label_df$logFC)), , drop = FALSE]
  label_df <- head(label_df, 20)

  p <- ggplot(df, aes(x = logFC, y = minusLog10Q)) +
    geom_point(data = df[df$Significance == "NS", ], color = "grey75", size = 1.4, alpha = 0.65) +
    geom_point(data = df[df$Significance == "Down", ], color = "#3C78D8", size = 1.7, alpha = 0.9) +
    geom_point(data = df[df$Significance == "Up", ], color = "#D6604D", size = 1.7, alpha = 0.9) +
    geom_point(data = df[df$is_reviewer_gene, ], shape = 21, fill = "gold", color = "black", size = 3.3, stroke = 0.7) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(q_cutoff), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = label_df, aes(label = gene_display), size = 3.4, max.overlaps = 60) +
    labs(
      title = title_text,
      x = "log2 fold change",
      y = expression(-log[10]("q-value"))
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank(),
      axis.text = element_text(color = "black")
    )

  ggsave(paste0(out_prefix, ".png"), p, width = 8.2, height = 6.8, dpi = 320)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 8.2, height = 6.8)
}

obj <- read_counts_and_metadata(count_file)
counts <- obj$counts
meta <- obj$meta

write.csv(meta, file.path(outdir, "tables", "metadata_used.csv"), row.names = TRUE)

y <- DGEList(counts = counts)
group_for_filter <- interaction(meta$genotype, meta$diet, drop = TRUE)
keep <- filterByExpr(y, group = group_for_filter)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

norm_cpm <- cpm(y, normalized.lib.sizes = TRUE)
logCPM <- cpm(y, log = TRUE, prior.count = 2)

write.table(
  data.frame(metric = c("genes_before_filtering", "genes_after_filtering"), value = c(nrow(counts), nrow(y))),
  file = file.path(outdir, "tables", "filtering_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(logCPM, file.path(outdir, "tables", "logCPM_TMM_filtered.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(norm_cpm, file.path(outdir, "tables", "normalized_CPM_TMM.tsv"), sep = "\t", quote = FALSE, col.names = NA)

design <- model.matrix(~ genotype * diet, data = meta)
colnames(design) <- c(
  "Intercept",
  "genotypeSlc26a7_KO",
  "genotypeSlc5a5_KO",
  "dietHID",
  "genotypeSlc26a7_KO.dietHID",
  "genotypeSlc5a5_KO.dietHID"
)
write.table(design, file.path(outdir, "tables", "design_matrix_genotype_x_diet.tsv"), sep = "\t", quote = FALSE, col.names = NA)

y <- estimateGLMCommonDisp(y, design)
y <- estimateGLMTrendedDisp(y, design)
y <- estimateGLMTagwiseDisp(y, design)
fit <- glmFit(y, design)

contrast_list <- list(
  WT_HID_vs_ND = makeContrasts(dietHID, levels = design),
  Slc26a7KO_HID_vs_ND = makeContrasts(dietHID + genotypeSlc26a7_KO.dietHID, levels = design),
  Slc5a5KO_HID_vs_ND = makeContrasts(dietHID + genotypeSlc5a5_KO.dietHID, levels = design),
  Interaction_Slc26a7KO_vs_WT_HID_response = makeContrasts(genotypeSlc26a7_KO.dietHID, levels = design),
  Interaction_Slc5a5KO_vs_WT_HID_response = makeContrasts(genotypeSlc5a5_KO.dietHID, levels = design),
  Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response = makeContrasts(
    genotypeSlc26a7_KO.dietHID - genotypeSlc5a5_KO.dietHID,
    levels = design
  )
)

all_results <- lapply(names(contrast_list), function(nm) {
  res <- run_lrt_contrast(fit, contrast_list[[nm]], nm)
  write.csv(res, file.path(outdir, "tables", paste0(nm, "_edgeR_full_results.csv")), row.names = FALSE)
  write.table(
    res[, c("gene", "logFC", "logCPM", "LR", "PValue", "FDR", "QValue", "contrast")],
    file.path(outdir, "tables", paste0(nm, "_edgeR_full_results.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  plot_volcano(
    res,
    file.path(outdir, "figures", paste0(nm, "_volcano_minusLog10Q")),
    gsub("_", " ", nm)
  )
  res
})
names(all_results) <- names(contrast_list)

summary_df <- do.call(rbind, lapply(names(all_results), function(nm) {
  res <- all_results[[nm]]
  data.frame(
    contrast = nm,
    n_tested = nrow(res),
    q_lt_0.05 = sum(res$QValue < 0.05, na.rm = TRUE),
    q_lt_0.05_abslogFC_gt_1 = sum(res$QValue < 0.05 & abs(res$logFC) > 1, na.rm = TRUE),
    min_qvalue = min(res$QValue, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
write.csv(summary_df, file.path(outdir, "tables", "formal_interaction_and_within_genotype_summary.csv"), row.names = FALSE)

# Reviewer-requested gene expression and statistics
genes_found <- intersect(genes_for_reviewer, rownames(norm_cpm))
missing_genes <- setdiff(genes_for_reviewer, rownames(norm_cpm))
if (length(missing_genes) > 0) {
  warning("Reviewer-requested genes not found after filtering: ", paste(missing_genes, collapse = ", "))
}

expr_df <- data.frame(
  gene = rep(genes_found, times = ncol(norm_cpm)),
  sample = rep(colnames(norm_cpm), each = length(genes_found)),
  normalized_CPM = as.vector(norm_cpm[genes_found, , drop = FALSE]),
  log2_CPM_plus_1 = log2(as.vector(norm_cpm[genes_found, , drop = FALSE]) + 1),
  stringsAsFactors = FALSE
)
expr_df$genotype <- meta[expr_df$sample, "genotype"]
expr_df$diet <- meta[expr_df$sample, "diet"]
expr_df$genotype_label <- factor(plain_genotype_label(expr_df$genotype), levels = c("WT", "Slc5a5KO", "Slc26a7KO"))
expr_df$diet <- factor(expr_df$diet, levels = c("ND", "HID"))
expr_df$gene <- factor(expr_df$gene, levels = genes_for_reviewer)

write.csv(expr_df, file.path(outdir, "tables", "reviewer_requested_gene_expression_long.csv"), row.names = FALSE)
write.table(expr_df, file.path(outdir, "tables", "reviewer_requested_gene_expression_long.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

expr_summary <- aggregate(
  log2_CPM_plus_1 ~ gene + genotype_label + diet,
  data = expr_df,
  FUN = function(x) c(mean = mean(x), sd = sd(x), n = length(x), se = sd(x) / sqrt(length(x)))
)
expr_summary <- do.call(data.frame, expr_summary)
colnames(expr_summary) <- c("gene", "genotype", "diet", "mean_log2_CPM_plus_1", "sd", "n", "se")
write.csv(expr_summary, file.path(outdir, "tables", "reviewer_requested_gene_expression_summary.csv"), row.names = FALSE)

reviewer_gene_stats <- do.call(rbind, lapply(names(all_results), function(nm) {
  res <- all_results[[nm]]
  sub <- res[match(genes_found, res$gene), c("gene", "logFC", "logCPM", "PValue", "FDR", "QValue")]
  sub$contrast <- nm
  sub
}))
write.csv(reviewer_gene_stats, file.path(outdir, "tables", "reviewer_requested_gene_edgeR_statistics.csv"), row.names = FALSE)

mean_expr_df <- aggregate(log2_CPM_plus_1 ~ gene + genotype_label + diet, data = expr_df, FUN = mean)

p_reviewer_genes <- ggplot(expr_df, aes(x = diet, y = log2_CPM_plus_1, color = genotype_label)) +
  geom_boxplot(
    aes(group = interaction(diet, genotype_label)),
    position = position_dodge(width = 0.62),
    width = 0.48,
    outlier.shape = NA,
    fill = NA,
    linewidth = 0.8
  ) +
  geom_point(
    aes(shape = diet, group = interaction(diet, genotype_label)),
    position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.62),
    size = 3.2,
    alpha = 0.95
  ) +
  geom_point(
    data = mean_expr_df,
    inherit.aes = FALSE,
    aes(x = diet, y = log2_CPM_plus_1, color = genotype_label, group = genotype_label),
    position = position_dodge(width = 0.62),
    shape = 23,
    fill = "white",
    size = 3.8,
    stroke = 0.9,
    show.legend = FALSE
  ) +
  facet_wrap(~ gene, scales = "fixed", ncol = 2) +
  scale_color_manual(values = geno_cols_pretty, name = NULL) +
  scale_shape_manual(values = diet_shape_map, name = NULL) +
  labs(
    title = "Reviewer-requested thyroid-function genes",
    subtitle = "Expression of Tshr, Cftr, Clcn5, and Ano1/TMEM16A across genotype and diet",
    x = NULL,
    y = "log2(normalized CPM + 1)"
  ) +
  theme_bw(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text = element_text(color = "black"),
    legend.position = "top"
  )

ggsave(file.path(outdir, "figures", "reviewer_requested_gene_expression_Tshr_Cftr_Clcn5_Ano1.png"), p_reviewer_genes, width = 9.2, height = 7.8, dpi = 320)
ggsave(file.path(outdir, "figures", "reviewer_requested_gene_expression_Tshr_Cftr_Clcn5_Ano1.pdf"), p_reviewer_genes, width = 9.2, height = 7.8)

# Interaction-coefficient pathway analysis using GO:MF / GO:BP / Reactome gene sets.
map_to_entrez_rank <- function(res) {
  gene_symbols <- normalize_mouse_gene_case(res$gene)
  entrez <- AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys = gene_symbols,
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  rank_df <- data.frame(
    gene = res$gene,
    gene_symbol = gene_symbols,
    ENTREZID = unname(entrez),
    rank_score = res$logFC,
    PValue = res$PValue,
    QValue = res$QValue,
    stringsAsFactors = FALSE
  )
  rank_df <- rank_df[!is.na(rank_df$ENTREZID) & is.finite(rank_df$rank_score), ]
  rank_df <- rank_df[order(rank_df$ENTREZID, -abs(rank_df$rank_score)), ]
  rank_df <- rank_df[!duplicated(rank_df$ENTREZID), ]
  ranks <- rank_df$rank_score
  names(ranks) <- rank_df$ENTREZID
  ranks <- sort(ranks, decreasing = TRUE)
  list(rank_df = rank_df, ranks = ranks)
}

get_msig <- function(collection, subcollection = NULL) {
  args <- list(species = "Mus musculus", collection = collection)
  if (!is.null(subcollection)) args$subcollection <- subcollection
  ms <- do.call(msigdbr::msigdbr, args)
  if (!"ncbi_gene" %in% colnames(ms)) {
    stop("msigdbr output does not contain ncbi_gene.")
  }
  pathways <- split(as.character(ms$ncbi_gene), ms$gs_name)
  lapply(pathways, unique)
}

pathway_sets <- list(
  GO_MF = get_msig("C5", "GO:MF"),
  GO_BP = get_msig("C5", "GO:BP"),
  REACTOME = get_msig("C2", "CP:REACTOME")
)

interaction_names <- c(
  "Interaction_Slc26a7KO_vs_WT_HID_response",
  "Interaction_Slc5a5KO_vs_WT_HID_response",
  "Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response"
)

fgsea_all <- list()
for (nm in interaction_names) {
  rank_obj <- map_to_entrez_rank(all_results[[nm]])
  write.table(
    rank_obj$rank_df,
    file.path(outdir, "rank_files_for_repository_or_webgestalt", paste0(nm, "_interaction_logFC_rank_ENTREZ.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(
    data.frame(gene = names(rank_obj$ranks), score = as.numeric(rank_obj$ranks)),
    file.path(outdir, "rank_files_for_repository_or_webgestalt", paste0(nm, "_interaction_logFC.rnk")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  for (set_name in names(pathway_sets)) {
    fg <- suppressWarnings(fgsea::fgsea(pathways = pathway_sets[[set_name]], stats = rank_obj$ranks, minSize = 10, maxSize = 500))
    fg <- as.data.frame(fg)
    fg$contrast <- nm
    fg$gene_set_collection <- set_name
    fg <- fg[order(fg$padj, -abs(fg$NES)), ]
    if ("leadingEdge" %in% colnames(fg)) {
      fg$leadingEdge <- vapply(fg$leadingEdge, paste, character(1), collapse = ";")
    }
    write.table(
      fg,
      file.path(outdir, "pathway_interaction_fgsea", paste0(nm, "_", set_name, "_fgsea_results.tsv")),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    fgsea_all[[paste(nm, set_name, sep = "__")]] <- fg
  }
}

fgsea_combined <- do.call(rbind, fgsea_all)
write.csv(fgsea_combined, file.path(outdir, "pathway_interaction_fgsea", "interaction_coefficient_fgsea_all_results.csv"), row.names = FALSE)
write.table(fgsea_combined, file.path(outdir, "pathway_interaction_fgsea", "interaction_coefficient_fgsea_all_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

top_pathway_df <- do.call(rbind, lapply(split(fgsea_combined, fgsea_combined$contrast), function(df) {
  df <- df[!is.na(df$padj), ]
  head(df[order(df$padj, -abs(df$NES)), ], 10)
}))
top_pathway_df$pathway_short <- gsub("^GOBP_|^GOMF_|^REACTOME_", "", top_pathway_df$pathway)
top_pathway_df$pathway_short <- gsub("_", " ", top_pathway_df$pathway_short)
top_pathway_df$pathway_short <- substr(top_pathway_df$pathway_short, 1, 70)
write.csv(top_pathway_df, file.path(outdir, "pathway_interaction_fgsea", "top10_pathways_by_interaction_contrast.csv"), row.names = FALSE)

p_pathway <- ggplot(top_pathway_df, aes(x = NES, y = reorder(pathway_short, NES), color = -log10(pmax(padj, 1e-300)), size = size)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_point(alpha = 0.9) +
  facet_wrap(~ contrast, scales = "free_y", ncol = 1) +
  scale_color_gradient(low = "grey55", high = "#B2182B", name = "-log10(FDR)") +
  labs(
    title = "Pathway analysis based on genotype x diet interaction coefficients",
    x = "Normalized enrichment score",
    y = NULL,
    size = "Gene set size"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )
ggsave(file.path(outdir, "figures", "interaction_coefficient_fgsea_top_pathways.png"), p_pathway, width = 10.5, height = 13.5, dpi = 320)
ggsave(file.path(outdir, "figures", "interaction_coefficient_fgsea_top_pathways.pdf"), p_pathway, width = 10.5, height = 13.5)

writeLines(
  c(
    "Scientific Reports revision RNA-seq analysis summary",
    "",
    "Input count matrix:",
    paste0("  ", count_file),
    "",
    "Filtering and normalization:",
    paste0("  Genes before filtering: ", nrow(counts)),
    paste0("  Genes after edgeR filterByExpr: ", nrow(y)),
    "  TMM normalization and edgeR logCPM transformation were applied.",
    "",
    "Formal genotype x diet interaction contrasts:",
    paste0("  ", summary_df$contrast, ": q<0.05 & |logFC|>1 = ", summary_df$q_lt_0.05_abslogFC_gt_1, collapse = "\n"),
    "",
    "Reviewer-requested genes:",
    paste0("  Detected after filtering: ", paste(genes_found, collapse = ", ")),
    if (length(missing_genes) > 0) paste0("  Missing after filtering: ", paste(missing_genes, collapse = ", ")) else "  Missing after filtering: none",
    "",
    "Generated outputs:",
    "  tables/formal_interaction_and_within_genotype_summary.csv",
    "  tables/*_edgeR_full_results.tsv/csv",
    "  tables/reviewer_requested_gene_expression_long.tsv/csv",
    "  tables/reviewer_requested_gene_edgeR_statistics.csv",
    "  figures/reviewer_requested_gene_expression_Tshr_Cftr_Clcn5_Ano1.png/pdf",
    "  figures/*_volcano_minusLog10Q.png/pdf",
    "  pathway_interaction_fgsea/*_fgsea_results.tsv",
    "  rank_files_for_repository_or_webgestalt/*_interaction_logFC.rnk"
  ),
  con = file.path(outdir, "README_RNAseq_revision_analysis.txt")
)

cat("Revision RNA-seq analysis complete.\n")
cat("Output:", outdir, "\n")
