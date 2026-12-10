#!/bin/bash
## 10_find_candidate_references.sh
## Pulls candidate reference enzymes straight out of UniProt, one query per plastic /
## tyre-material class, into ONE screening table. This replaces hand-searching papers
## for accession numbers: you read the table, keep the rows you want, and
## 11_build_reference_set.sh turns them into the search input files.
##
## Run on the COSMOS LOGIN node (needs internet):  bash 10_find_candidate_references.sh
## Code drafted with help from Claude (Anthropic); declare per course rules.
set -euo pipefail

OUT="/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/candidates"
mkdir -p "$OUT"

# Columns pulled for every hit. protein_families and xref_pfam give the Pfam family
# needed for pfam_models.txt; lit_pubmed_id gives the paper to check it against.
FIELDS="accession,id,protein_name,organism_name,length,ec,protein_families,xref_pfam,xref_pdb,xref_alphafolddb,lit_pubmed_id,reviewed,cc_function"

# class<TAB>UniProt query.  reviewed:true = Swiss-Prot (manually curated).
# taxonomy_id:2 = Bacteria.  Edit, add or remove lines freely.
QUERIES=$(cat <<'EOF'
Rubber_Lcp	((protein_name:"latex clearing") OR (ec:1.13.11.87)) AND (taxonomy_id:2)
Rubber_Rox	((protein_name:"rubber oxygenase") OR (ec:1.13.11.85)) AND (taxonomy_id:2)
PET_cutinase	((protein_name:cutinase) OR (protein_name:"PET hydrolase") OR (protein_name:petase) OR (ec:3.1.1.74)) AND (reviewed:true) AND (taxonomy_id:2)
Polyurethane	((protein_name:polyurethane) OR (protein_name:"polyester hydrolase") OR (gene:pueA) OR (gene:pueB) OR (gene:pudA)) AND (taxonomy_id:2)
Phthalate_esterase	(protein_name:phthalate) AND (reviewed:true) AND (taxonomy_id:2)
Styrene_sty	((gene:styA) OR (gene:styB) OR (gene:styC) OR (gene:styD) OR (protein_name:"styrene monooxygenase") OR (protein_name:"styrene oxide isomerase")) AND (reviewed:true)
Polyethylene_alkane	((gene:alkB) OR (protein_name:"alkane 1-monooxygenase") OR (protein_name:CYP153)) AND (reviewed:true) AND (taxonomy_id:2)
Nylon_polyamide	((gene:nylA) OR (gene:nylB) OR (gene:nylC) OR (protein_name:"6-aminohexanoate")) AND (taxonomy_id:2)
Desulfurization_dsz	((gene:dszA) OR (gene:dszB) OR (gene:dszC) OR (protein_name:dibenzothiophene)) AND (reviewed:true) AND (taxonomy_id:2)
EOF
)

TABLE="$OUT/candidate_references.tsv"

# UniProt rate-limits, so a query can fail for no reason other than timing.
# Each class is retried, and a class already downloaded is skipped on a rerun
# (run with FORCE=1 to download everything again).
printf '%-24s %8s  %s\n' "CLASS" "HITS" "STATUS"
while IFS=$'\t' read -r class query; do
    [ -z "${class:-}" ] && continue
    raw="$OUT/raw_${class}.tsv"

    if [ "${FORCE:-0}" != "1" ] && [ -s "$raw" ]; then
        printf '%-24s %8s  %s\n' "$class" "$(( $(wc -l < "$raw") - 1 ))" "kept (already downloaded)"
        continue
    fi

    # -G + --data-urlencode: curl encodes the query, so quotes and spaces are safe.
    # /search with size=500 is lighter on UniProt than /stream.
    code=$(curl -sG "https://rest.uniprot.org/uniprotkb/search" \
            --data-urlencode "query=$query" \
            --data-urlencode "fields=$FIELDS" \
            --data-urlencode "format=tsv" \
            --data-urlencode "size=500" \
            --retry 4 --retry-delay 5 --retry-all-errors --max-time 180 \
            -o "$raw" -w '%{http_code}') || code="000"

    if [ "$code" != "200" ]; then
        printf '%-24s %8s  %s\n' "$class" "-" "FAILED (HTTP $code)"
        echo "    message: $(head -c 300 "$raw" | tr '\n' ' ')" >&2
        rm -f "$raw"
    else
        printf '%-24s %8s  %s\n' "$class" "$(( $(wc -l < "$raw") - 1 ))" "ok"
    fi
    sleep 3                      # be gentle with the UniProt server
done <<< "$QUERIES"

# Build the combined table from every raw file present, so a rerun that fetched
# only the missing classes still produces a complete table.
printf 'include\tclass\t%s\n' "$(echo "$FIELDS" | tr ',' '\t')" > "$TABLE"
for raw in "$OUT"/raw_*.tsv; do
    [ -s "$raw" ] || continue
    class=$(basename "$raw" .tsv); class=${class#raw_}
    tail -n +2 "$raw" | awk -v c="$class" 'BEGIN{OFS="\t"} NF {print "", c, $0}' >> "$TABLE"
done

echo
echo "Candidate table: $TABLE"
echo "Rows: $(( $(wc -l < "$TABLE") - 1 ))"
echo "Classes in the table: $(tail -n +2 "$TABLE" | cut -f2 | sort -u | tr '\n' ' ')"
echo "Any class missing above: just run this script again (it only retries the missing ones)."
echo
echo "Next: open it in Excel, put Y in the 'include' column for the rows you want,"
echo "save it as TSV (same name), then run 11_build_reference_set.sh."
