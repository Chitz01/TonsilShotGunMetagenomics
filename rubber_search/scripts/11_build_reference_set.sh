#!/bin/bash
## 11_build_reference_set.sh
## Turns the rows you marked "Y" in candidate_references.tsv into the two input files
## the search already uses: reference_accessions.tsv and pfam_models.txt.
## The existing entries (the six rubber oxygenases, the two Pfam models) are kept;
## new ones are appended, duplicates skipped. Both files are backed up first.
##
## Run on the COSMOS login node:  bash 11_build_reference_set.sh
## Code drafted with help from Claude (Anthropic); declare per course rules.
set -euo pipefail

SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
CAND="/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/candidates/candidate_references.tsv"
ACC="$SCRIPTS/reference_accessions.tsv"
PFAM="$SCRIPTS/pfam_models.txt"

[ -f "$CAND" ] || { echo "Not found: $CAND (run 10_find_candidate_references.sh first)"; exit 1; }
cp "$ACC" "$ACC.bak"; cp "$PFAM" "$PFAM.bak"
echo "Backed up to $ACC.bak and $PFAM.bak"

# Columns in candidate_references.tsv:
# 1 include  2 class  3 accession  4 id  5 protein_name  6 organism_name  7 length
# 8 ec  9 protein_families  10 xref_pfam  11 xref_pdb  12 xref_alphafolddb
# 13 lit_pubmed_id  14 reviewed  15 cc_function
awk -F'\t' -v acc="$ACC" -v pfam="$PFAM" '
  BEGIN { OFS="\t"
          while ((getline l < acc) > 0) { split(l,parts,"\t"); have_acc[parts[1]]=1 }
          while ((getline m < pfam) > 0) { gsub(/[ \t\r]/,"",m); if (m!="") have_pf[m]=1 }
          # pfam_models.txt already lists these two by NAME; their accessions are the
          # same models, so record them too or hmmfetch would pull each model twice.
          if ("MPAB_Lcp_cat" in have_pf)    have_pf["PF09995"]=1
          if ("RoxA-like_Cyt-c" in have_pf) have_pf["PF21419"]=1
          n_acc=0; n_pf=0 }
  NR==1 { next }
  toupper($1) !~ /^Y/ { next }
  {
    acc_id=$3; cls=$2; org=$6
    # short name for FASTA headers: UniProt entry name, or the accession
    nm=($4!="" ? $4 : acc_id); gsub(/[^A-Za-z0-9_.-]/,"_",nm)
    if (!(acc_id in have_acc)) { print acc_id, nm, cls, org >> acc; have_acc[acc_id]=1; n_acc++ }
    # xref_pfam is a list of Pfam accessions: "PF01083;PF12697;"
    split($10, p, ";")
    for (i in p) { gsub(/[ \t\r]/,"",p[i])
                   if (p[i] ~ /^PF[0-9]+$/ && !(p[i] in have_pf)) {
                     print p[i] >> pfam; have_pf[p[i]]=1; n_pf++ } }
  }
  END { printf "Added %d references and %d Pfam models\n", n_acc, n_pf > "/dev/stderr" }
' "$CAND"

echo
echo "reference_accessions.tsv: $(( $(wc -l < "$ACC") - 1 )) references"
echo "pfam_models.txt:          $(wc -l < "$PFAM") models"
echo
echo "Next, on the login node:"
echo "  bash 01_get_references.sh          # downloads the new sequences and models"
echo "  bash 01b_add_roxb_from_uniparc.sh  # puts RoxB 35Y back (UniProt entry deleted)"
echo "Then rerun the searches:"
echo "  sbatch 03_search_diamond_hmmer.sh"
echo "  sbatch 03b_sensitivity_search.sh"
