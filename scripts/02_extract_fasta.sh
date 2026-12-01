#!/bin/bash
# Extract reads from BAMs, tag with sample name, trim leftover adapter, filter by length
mkdir -p hit_fasta
for bam in trimmed.*.bam; do
  s=${bam#trimmed.}; s=${s%-Cxt_ssRNAplus.bam}
  [ "$(samtools view -c "$bam")" -eq 0 ] && continue
  samtools fasta -F 0x900 "$bam" 2>/dev/null \
    | awk -v s="$s" '/^>/{print ">" s "|" substr($0,2); next}{sub(/AGATCGGAAGAGC.*/,""); print}' \
    > hit_fasta/${s}.fasta
done
cat hit_fasta/*.fasta > all_hits_ssRNAplus.fasta
awk '/^>/{h=$0;next} length($0)>=50{print h; print}' all_hits_ssRNAplus.fasta > all_hits_ssRNAplus.min50.fasta
