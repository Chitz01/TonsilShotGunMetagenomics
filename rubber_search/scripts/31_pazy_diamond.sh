#!/bin/bash
#SBATCH -A lu2026-2-117
#SBATCH -J pazy_dmnd
#SBATCH -p lu48
#SBATCH -N 1
#SBATCH -n 24
#SBATCH -t 08:00:00
#SBATCH -o /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/pazy/dmnd_%j.out
#SBATCH -e /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/pazy/dmnd_%j.err
set -euo pipefail

module load Anaconda3/2024.02-1
source activate /lunarc/nobackup/projects/lu2025-12-46/CHETANA/envs/rubber_search

W=/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search
cd "$W"

diamond blastp \
  -q pazy/reference_pazy.faa -d diamond/all_MAG_proteins \
  -o pazy/pazy_vs_MAGs.tsv \
  --very-sensitive --evalue 1e-5 --max-target-seqs 100000 --threads 24 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp

echo "PAZy DIAMOND hits: $(wc -l < pazy/pazy_vs_MAGs.tsv)"
