#!/bin/bash
#SBATCH -t 03:00:00
#SBATCH -J rubber_sens
#SBATCH -N 1
#SBATCH --ntasks-per-node=20
#SBATCH -o %j.out
#SBATCH -e %j.err
#SBATCH -A lu2026-2-117
## 03b_sensitivity_search.sh
## Relaxed (sensitivity) version of the searches in 03_search_diamond_hmmer.sh:
## DIAMOND --ultra-sensitive with e-value <= 10, and HMMER without Pfam gathering
## thresholds (E <= 10). Same commands as the job run on 20 Nov 2026 with sbatch --wrap.
## Code drafted with help from Claude (Anthropic); declare per course rules.
set -euo pipefail
module load Anaconda3/2024.02-1
source activate /lunarc/nobackup/projects/lu2025-12-46/CHETANA/envs/rubber_search
W=/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search
mkdir -p $W/sensitivity

diamond blastp -q $W/references/reference_proteins.faa -d $W/diamond/all_MAG_proteins \
  -o $W/sensitivity/diamond_ultrasensitive_e10.tsv --ultra-sensitive --evalue 10 \
  --max-target-seqs 100000 --threads 20 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp

hmmsearch --cpu 20 -E 10 --domE 10 \
  --domtblout $W/sensitivity/hmmer_noGA_E10.domtbl \
  --tblout $W/sensitivity/hmmer_noGA_E10.tbl \
  $W/hmm/rubber_models.hmm $W/proteins/all_MAG_proteins.faa > $W/sensitivity/hmmsearch_noGA.log

echo "DIAMOND e<=10 hits: $(wc -l < $W/sensitivity/diamond_ultrasensitive_e10.tsv)"
echo "HMMER E<=10 proteins: $(grep -vc '^#' $W/sensitivity/hmmer_noGA_E10.tbl)"
