#!/bin/bash
A=/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS
W=$A/rubber_search
cd $W
grep "^>" derep/NYLC_PAEUR_c95_rep_seq.fasta | awk '{print substr($1,2)}' \
  > catalytic/nylC12_ids.txt
while read -r prot; do
  mag=${prot%%|*}; lt=${prot##*|}
  dir=$(ls -d $A/hmp_*/07_mags/bakta/$mag 2>/dev/null | head -1)
  echo "=================================================================="
  echo "$prot"
  if [ -z "$dir" ]; then echo "  (no bakta directory)"; continue; fi
  awk -F'\t' -v me="$lt" -v win=8 '
    /^#/{next}
    {n++; rows[n]=$0; if($6==me){ctg=$1; mi=n}}
    END{
      if(!mi){print "  (locus tag not found)"; exit}
      for(i=1;i<=n;i++){
        if(i<mi-win || i>mi+win) continue
        split(rows[i],f,"\t")
        if(f[1]!=ctg) continue
        printf "  %-14s %-8s %s\n", f[6], (i==mi?"<<<HIT":""), f[8]
      }
    }' "$dir/$mag.tsv"
done < catalytic/nylC12_ids.txt
