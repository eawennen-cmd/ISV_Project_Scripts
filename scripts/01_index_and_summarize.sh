#!/bin/bash
# Index BAMs and summarize which references were hit
for bam in trimmed.*.bam; do
  s=${bam#trimmed.}; s=${s%-Cxt_ssRNAplus.bam}
  samtools index "$bam"
  samtools idxstats "$bam" | awk -v s="$s" '$1!="*" && ($3>0 || $4>0){print s"\t"$1"\t"$2"\t"$3"\t"$4}'
done > hit_summary.tsv
