#!/bin/bash
## 01b_add_roxb_from_uniparc.sh
## Manual step run after 01_get_references.sh: UniProt deleted RoxB of strain 35Y
## (A0A1S6Q8F9, "Not part of a reference proteome"), so its download was empty.
## The same sequence is still in UniParc (UPI0009C31814, status active); this adds it.
## Run on the COSMOS LOGIN node (needs internet):   bash 01b_add_roxb_from_uniparc.sh
## Code drafted with help from Claude (Anthropic); declare per course rules.
set -euo pipefail
cd /lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/references

curl -s "https://rest.uniprot.org/uniparc/search?query=A0A1S6Q8F9&format=fasta" \
  | awk '/^>/{n++} n==1' > A0A1S6Q8F9.fasta
head -1 A0A1S6Q8F9.fasta                                  # expect >UPI0009C31814 status=active
echo "Length (aa): $(grep -v '>' A0A1S6Q8F9.fasta | tr -d '\n' | wc -c)"

grep -q '^>RoxB_35Y|' reference_proteins.faa \
  || awk 'NR==1{print ">RoxB_35Y|RoxB|A0A1S6Q8F9"; next}{print}' A0A1S6Q8F9.fasta >> reference_proteins.faa
echo "References now: $(grep -c '>' reference_proteins.faa)"
