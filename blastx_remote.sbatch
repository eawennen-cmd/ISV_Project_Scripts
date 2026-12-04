#!/bin/bash
#SBATCH --job-name=blastx_remote
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=blastx_remote_%j.log
#SBATCH --error=blastx_remote_%j.err

BLASTX=/scratch/alpine/c837142097@colostate.edu/conda_envs/blastx/bin/blastx
cd /scratch/alpine/c837142097@colostate.edu/Virus_Alignments/ssRNAplus

$BLASTX -remote \
  -query all_hits_ssRNAplus.min50.fasta -db nr \
  -evalue 1e-3 -max_target_seqs 5 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore staxids sscinames stitle" \
  -out blastx_nr_remote.tsv

sort -k1,1 -k6,6nr blastx_nr_remote.tsv | awk '!seen[$1]++' > best_hits.tsv
