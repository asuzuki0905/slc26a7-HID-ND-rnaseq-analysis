# Figure-to-script map

Supplementary Figure S1 is excluded because it is not an RNA-seq analysis
figure.

## Main Figure 5

RNA-seq global differential expression and pathway analyses.

Primary scripts:

- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`
- `scripts/pathway_analysis/GSEA_WT_TOP10_padj_order_fixed_full_script_fully_corrected.R`
- `scripts/pathway_analysis/WT_Slc5a5KO_Slc26a7KO_diet_webgestalt.sh`

Relevant outputs generated locally included DEG tables, DEG-count summaries,
volcano plots, heatmaps, and within-genotype pathway/GSEA dot plots.

## Main Figure 6

Volcano plots and thyroid-related target gene expression panels.

Primary scripts:

- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`
- `scripts/revision_figures_tables/section16_target_expression_plots_revised_readability_20260409.R`
- `scripts/revision_figures_tables/make_revised_figure6_with_reviewer_genes.R`
- `scripts/revision_figures_tables/build_figure6_supplementary_table_xlsx.mjs`

The revised Figure 6 workflow adds `Tshr`, `Cftr`, `Clcn5`, and `Ano1` to the
original thyroid-related gene set and summarizes formal interaction statistics
for selected genes.

## Supplementary Figure S6

PCA of global gene expression profiles across genotype and diet.

Primary scripts:

- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`
- `scripts/revision_figures_tables/ND_only_genotype_PCA_same_method.R`

## Supplementary Figure S7

PCoA/betadisper-based transcriptomic dispersion analyses under ND and HID.

Primary scripts:

- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`

## Supplementary Figure S8

Volcano plots for formal genotype-by-diet interaction contrasts:

- `Interaction_Slc26a7KO_vs_WT_HID_response`
- `Interaction_Slc5a5KO_vs_WT_HID_response`
- `Interaction_Slc26a7KO_vs_Slc5a5KO_HID_response`

Primary scripts:

- `scripts/revision_figures_tables/scirep_revision_rnaseq_analysis.R`
- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`

## Supplementary Figure S9

Pathway analysis based on genotype-by-diet interaction coefficients.

Primary script:

- `scripts/revision_figures_tables/scirep_revision_rnaseq_analysis.R`

This analysis ranks genes by interaction coefficients and applies fgsea to
identify pathways whose HID response differs between genotypes.
