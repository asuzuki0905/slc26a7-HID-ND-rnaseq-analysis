# Slc26a7 thyroid RNA-seq figure analysis code

This repository contains the code used to generate and revise the RNA-seq
analyses and RNA-seq-related figures for the mouse thyroid iodide diet study.

The included scripts cover the pipeline from upstream FASTQ processing through
StringTie count extraction, edgeR count-matrix analysis, PCA/dispersion
analysis, DEG-count permutation analysis, within-genotype pathway analysis,
formal genotype-by-diet interaction analysis, interaction-coefficient fgsea,
and revised Figure 6 target-gene plots.

Supplementary Figure S1 is intentionally excluded because it is not an RNA-seq
analysis figure.

## Directory structure

```text
slc26a7-rnaseq-figure-code/
  README.md
  environment.yml
  LICENSE
  .gitignore
  docs/
    FIGURE_SCRIPT_MAP.md
    REPRODUCIBILITY_NOTES.md
    SCRIPT_MANIFEST.tsv
  example_inputs/
    README.md
    samplelist.example.txt
  scripts/
    upstream_fastq_to_counts/
    edgeR_qvalue_analysis/
    pathway_analysis/
    revision_figures_tables/
```

## Figure coverage

This code package covers the RNA-seq figures in:

- Main Figure 5
- Main Figure 6
- Supplementary Figure S6
- Supplementary Figure S7
- Supplementary Figure S8
- Supplementary Figure S9

See `docs/FIGURE_SCRIPT_MAP.md` for the script-to-figure mapping.

## Main entry points

The scripts included here are the analysis scripts used for the RNA-seq figure
set, excluding Supplementary Figure S1. Their roles are summarized below and in
`docs/SCRIPT_MANIFEST.tsv`.

- `scripts/upstream_fastq_to_counts/RNAseq_mm10_parallel_v2_20260120.sh`
  - FASTQ preprocessing, HISAT2 alignment, BAM processing, and StringTie
    quantification.
- `scripts/upstream_fastq_to_counts/prepDE.py`
  - StringTie transcript/gene count-matrix extraction script used after
    StringTie.
- `scripts/edgeR_qvalue_analysis/edgeR_unified_with_exact_permutation_added.R`
  - Main unified edgeR workflow, including q-value DEG tables, PCA,
    heatmaps, dispersion analyses, target-gene plots, and exact permutation
    DEG-count analysis.
- `scripts/pathway_analysis/GSEA_WT_TOP10_padj_order_fixed_full_script_fully_corrected.R`
  - Within-genotype GSEA/WebGestalt summary figure workflow used for the
    original pathway figure.
- `scripts/revision_figures_tables/scirep_revision_rnaseq_analysis.R`
  - Reviewer-response analysis including formal genotype-by-diet interaction
    contrasts and interaction-coefficient fgsea.
- `scripts/revision_figures_tables/make_revised_figure6_with_reviewer_genes.R`
  - Revised Figure 6 volcano and 12-gene expression panels.
- `scripts/revision_figures_tables/build_figure6_supplementary_table_xlsx.mjs`
  - Supplementary Excel table for Figure 6 selected-gene within-genotype and
    interaction statistics.

Only one script is retained in `scripts/edgeR_qvalue_analysis/`. Earlier local
versions were removed from this GitHub-ready package because the retained script
is the final integrated version used for the submitted/revised RNA-seq figures.

## Inputs not included

This repository is a code repository. It does not include raw FASTQ files, BAM
files, the mm10 reference genome, the mm10 GTF annotation, or the final
`gene_count_matrix.csv`.

To rerun the count-matrix-level analyses, place `gene_count_matrix.csv` in the
working directory with genes as rows and samples as columns. The scripts infer
genotype and diet from sample names containing `26a7KO`, `5a5KO`, and `HID`.

## Environment

An example conda environment is provided:

```bash
conda env create -f environment.yml
conda activate slc26a7-rnaseq
```

For exact reproducibility, also record the local reference files used:

- HISAT2 mm10 genome index
- mm10 GTF annotation used by StringTie
- StringTie/prepDE sample list

Note: the included `prepDE.py` is the Python 2-style StringTie/prepDE script
that was used for this analysis. Run it with a Python 2-capable environment, or
use an equivalent StringTie-compatible prepDE script if rerunning on a modern
system.

## Typical analysis order

1. Run upstream FASTQ processing and StringTie quantification, if starting from
   raw reads.
2. Generate gene-level counts with `prepDE.py`.
3. Run `edgeR_unified_with_exact_permutation_added.R` from the directory
   containing `gene_count_matrix.csv`.
4. Run the pathway scripts in `scripts/pathway_analysis/` for the original
   within-genotype pathway figure.
5. Run `scirep_revision_rnaseq_analysis.R` for reviewer-requested interaction
   analyses and interaction-coefficient fgsea.
6. Run `make_revised_figure6_with_reviewer_genes.R` and
   `build_figure6_supplementary_table_xlsx.mjs` for revised Figure 6 and the
   supplementary selected-gene table.

For the Node.js table-generation script, run from the project root or set:

```bash
export RNASEQ_PROJECT_ROOT=/path/to/WT_Slc26a7KO_Slc5a5KO_6group_for_paper
```

## Notes

Some scripts preserve the local absolute paths and historical filenames used
in the analysis history through configurable path variables. When rerunning on
another computer, set `RNASEQ_BASE` or `RNASEQ_PROJECT_ROOT`, update the path
variables near the top of the scripts, or run from a directory that matches the
expected input layout.
