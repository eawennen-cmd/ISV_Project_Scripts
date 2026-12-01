#!/bin/bash
# Remote blastx vs nr, then best hit per read
blastx -remote -query all_hits_ssRNAplus.min50.fasta -db nr \
  -evalue 1e-3 -max_target_seqs 5 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore staxids sscinames stitle" \
  -out blastx_nr_remote.tsv
sort -k1,1 -k6,6nr blastx_nr_remote.tsv | awk '!seen[$1]++' > best_hits.tsv
