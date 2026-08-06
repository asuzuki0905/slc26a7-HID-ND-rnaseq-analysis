#!/bin/bash
set -euo pipefail

# バージョンと解析したサンプル名はログファイルにアウトプットされるようにしました。

# Apple M3 Max CPU14 GPU30
# Memory 36GB

RESULTS_DIR="${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/Results"
DATA_DIR="${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/data_to_analyze"
LOG_DIR="${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/log"

cd "$RESULTS_DIR" || exit 1

output_filename="logRNAseq_$(date "+%Y%m%d_%H%M%S").txt"
echo "解析開始時刻: $(date)" >> "$output_filename"

# ================================
# data_to_analyze 内の fastq.gz を全て解凍（pigz優先）
# ================================
echo "data_to_analyze 内 fastq.gz の解凍を開始: $(date)" >> "$output_filename"

shopt -s nullglob
fastq_gz_files=("$DATA_DIR"/*.fastq.gz)

# pigz の有無をチェック（無ければ gunzip にフォールバック）
if command -v pigz >/dev/null 2>&1; then
  DECOMPRESS_CMD="pigz -dk"
  echo "Decompressor: pigz (parallel gzip) を使用します。" >> "$output_filename"
else
  DECOMPRESS_CMD="gunzip -k"
  echo "Decompressor: pigz が見つからないため gunzip を使用します。" >> "$output_filename"
fi

if [ ${#fastq_gz_files[@]} -eq 0 ]; then
  echo "解凍対象の fastq.gz ファイルは見つかりませんでした (data_to_analyze 内)。" >> "$output_filename"
else
  for f in "${fastq_gz_files[@]}"; do
    fq="${f%.gz}"   # .fastq.gz -> .fastq

    if [ -f "$fq" ]; then
      echo "Skip (already exists): $(basename "$fq")" >> "$output_filename"
    else
      echo "Decompressing: $(basename "$f")" >> "$output_filename"
      # pigz -dk or gunzip -k
      $DECOMPRESS_CMD "$f"
    fi
  done
  echo "fastq.gz の解凍が完了しました: $(date)" >> "$output_filename"
fi

# ================================
# samplelist.txt を自動生成
# ================================
ls "$DATA_DIR"/*_1.fastq | sed 's/.*\/\([^/]*\)_1.fastq/\1/' > samplelist.txt
echo "Processing the following samples:" >> "$output_filename"
cat samplelist.txt >> "$output_filename"

export PATH="${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/Scripts/TrimGalore-0.6.10:$PATH"
trim=trim_galore
hisat=hisat2
sam=samtools
str=stringtie

ref1=${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/reference/mm10/genome
ref2=${RNASEQ_BASE:-/path/to/RNAseq_Analysis}/reference/UCSCmm10.gtf

echo "-------trim_galore version-------" >> "$output_filename"
${trim} --version >> "$output_filename"
echo "-------hisat2 version-------" >> "$output_filename"
${hisat} --version >> "$output_filename"
echo "-------samtools version-------" >> "$output_filename"
${sam} --version >> "$output_filename"
echo "-------stringtie version-------" >> "$output_filename"
${str} --version >> "$output_filename"

# ================================
# 並列処理でトリミング
# ================================
parallel -j 6 --bar "
${trim} \
    --paired \
    --fastqc \
    ${DATA_DIR}/{}_1.fastq \
    ${DATA_DIR}/{}_2.fastq
" ::: $(cat samplelist.txt)

echo "trimming complete!" >> "$output_filename"
echo "トリミング終了時刻: $(date)" >> "$output_filename"

# ================================
# 並列処理でマッピング
# ================================
parallel -j 4 --bar "
${hisat} \
    -q \
    -p 16 \
    --dta \
    --rna-strandness RF \
    -x ${ref1} \
    -1 {}_1_val_1.fq \
    -2 {}_2_val_2.fq \
    -S {}.sam
" ::: $(cat samplelist.txt)

echo "mapping complete!" >> "$output_filename"
echo "マッピング終了時刻: $(date)" >> "$output_filename"

parallel -j 4 --bar "
${sam} sort \
    -@ 16 \
    -O bam \
    -o {}.sort.bam \
    {}.sam
" ::: $(cat samplelist.txt)
echo "sort to bam complete!" >> "$output_filename"

parallel -j 6 --bar "
${sam} index \
    {}.sort.bam
" ::: $(cat samplelist.txt)
echo "make bam.bai file complete!" >> "$output_filename"

parallel -j 4 --bar "
${str} \
    {}.sort.bam \
    -o {}.gtf \
    -G ${ref2} \
    -A {}.tab
" ::: $(cat samplelist.txt)
echo "make gtf file complete!" >> "$output_filename"

parallel -j 4 --bar "
mkdir -p ./ballgown/{} && \
${str} \
    {}.sort.bam \
    -e \
    -B \
    -G ${ref2} \
    -o ./ballgown/{}/ball_{}.gtf
" ::: $(cat samplelist.txt)

echo "make ballgown file complete! Please do the PrepDE.py procedure." >> "$output_filename"
echo "解析終了時刻: $(date)" >> "$output_filename"

mkdir -p "$LOG_DIR"
mv "$output_filename" "$LOG_DIR"/
