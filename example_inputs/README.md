# Example input files

This directory contains templates only. Raw FASTQ files, BAM files, reference
files, and the final count matrix are not included.

For upstream processing, prepare a sample list with one sample ID per line.

For edgeR analyses, place `gene_count_matrix.csv` in the working directory. The
matrix should have genes as rows and samples as columns.

Sample names should include enough information for the R scripts to infer group
labels:

- `26a7KO` for `Slc26a7KO`
- `5a5KO` for `Slc5a5KO`
- `HID` for high-iodine diet
- samples without `HID` are treated as ND
- samples without knockout labels are treated as WT

