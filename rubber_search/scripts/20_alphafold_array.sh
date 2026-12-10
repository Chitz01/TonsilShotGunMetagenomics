#!/bin/bash
#SBATCH -A lu2026-2-117
#SBATCH -J af2_tyre
#SBATCH -p gpua40
#SBATCH --gres=gpu:a40:1
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 24:00:00
#SBATCH -o /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures/logs/af2_%A_%a.out
#SBATCH -e /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures/logs/af2_%A_%a.err

set -euo pipefail

module purge
module load GCC/11.3.0 OpenMPI/4.1.4
module load AlphaFold/2.3.4-foss-2022a-CUDA-11.7.0-ColabFold

DB=/lunarc/references/AlphaFold
ST=/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures

FASTA=$(ls $ST/af_in/*.fasta | sed -n "${SLURM_ARRAY_TASK_ID}p")
echo "=== task $SLURM_ARRAY_TASK_ID : $FASTA"
date

python3 /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/scripts/rubber_search/run_alphafold_patched.py \
  --fasta_paths="$FASTA" \
  --output_dir="$ST/af_out" \
  --data_dir="$DB" \
  --uniref90_database_path="$DB/uniref90/uniref90.fasta" \
  --mgnify_database_path="$DB/mgnify/mgy_clusters_2022_05.fa" \
  --bfd_database_path="$DB/bfd/bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt" \
  --uniref30_database_path="$DB/uniref30/UniRef30_2021_03" \
  --pdb70_database_path="$DB/pdb70/pdb70" \
  --template_mmcif_dir="$DB/pdb_mmcif/mmcif_files" \
  --obsolete_pdbs_path="$DB/pdb_mmcif/obsolete.dat" \
  --max_template_date=2022-01-01 \
  --model_preset=monomer \
  --db_preset=full_dbs \
  --use_precomputed_msas=true \
  --models_to_relax=none \
  --use_gpu_relax=true

date
echo "=== done $FASTA"
