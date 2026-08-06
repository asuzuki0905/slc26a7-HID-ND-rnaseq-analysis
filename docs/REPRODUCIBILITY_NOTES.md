# Reproducibility notes

## Count generation

The upstream local workflow used:

- Trim Galore for paired-end read trimming.
- FastQC for quality-control reports.
- HISAT2 alignment to mm10 with `--dta` and `--rna-strandness RF`.
- samtools for BAM sorting and indexing.
- StringTie with mm10 GTF annotation.
- StringTie `prepDE.py` for count-matrix generation.

The included `prepDE.py` has a Python 2 shebang, matching the script used in
the original local workflow.

The exact raw FASTQ files, BAM files, reference genome index, and GTF annotation
are not included in this GitHub code package.

## Count-matrix analysis

The primary count-matrix analysis used edgeR with:

- gene filtering by `filterByExpr`
- TMM normalization
- GLM dispersion estimation
- likelihood-ratio tests
- q-value calculation
- DEG thresholding at `q < 0.05` and `|logFC| > 1` where DEG counts were
  summarized

## Exact permutation framework

The exact permutation DEG-count analysis in
`edgeR_unified_with_exact_permutation_added.R` exhaustively relabels HID/ND
status within each genotype while preserving the original group sizes. With
three ND and three HID samples per genotype, 20 label assignments are possible.
Complementary assignments are collapsed because they yield the same DEG count
when an absolute logFC threshold is used, resulting in 10 unique relabelings per
genotype. For each relabeling, the same edgeR workflow is rerun and the DEG
count is recorded.

Pairwise genotype comparisons of DEG-count differences are evaluated using all
pairwise combinations of the genotype-specific null distributions.

## Interaction model

Reviewer-requested formal genotype-by-diet interaction analyses use an edgeR GLM
with:

```r
~ genotype * diet
```

Key interaction contrasts:

- `(Slc26a7KO HID - Slc26a7KO ND) - (WT HID - WT ND)`
- `(Slc5a5KO HID - Slc5a5KO ND) - (WT HID - WT ND)`
- `(Slc26a7KO HID - Slc26a7KO ND) - (Slc5a5KO HID - Slc5a5KO ND)`

## Pathway analysis

Two pathway-analysis styles are retained:

- Original descriptive within-genotype pathway analysis comparing HID vs ND
  separately within WT, `Slc5a5KO`, and `Slc26a7KO`.
- Reviewer-requested interaction-coefficient fgsea, where genes are ranked by
  genotype-by-diet interaction coefficients.

These two analyses answer different questions and should not be interpreted as
identical.
