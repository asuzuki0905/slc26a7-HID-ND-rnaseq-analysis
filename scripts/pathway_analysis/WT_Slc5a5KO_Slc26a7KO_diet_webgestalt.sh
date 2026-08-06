for f in WT_HID_vs_ND_edgeR_qvalue_full_results.txt \
         Slc26a7KO_HID_vs_ND_edgeR_qvalue_full_results.txt \
         Slc5a5KO_HID_vs_ND_edgeR_qvalue_full_results.txt
do
  out="${f%_edgeR_qvalue_full_results.txt}.rnk"
  awk 'BEGIN{FS=OFS="\t"} NR>1 {print $1, $2}' "$f" > "$out"
done