# Plastic- and rubber-degrading enzyme search in tonsil and oral MAGs

Searches MAGs from HMP BioProject PRJNA48479 (tonsil + 7 oral sites) for
homologues of characterised plastic- and rubber-degrading enzymes.

## Reference set

Nine enzyme classes queried from UniProt (`10_find_candidate_references.sh`):
rubber (Lcp, RoxA/RoxB), PET (cutinases/PETases), polyurethane (polyester
hydrolases), phthalate esterases, styrene (Sty), polyethylene (AlkB/CYP153),
nylon (polyamidases), dibenzothiophene desulfurization.

Candidates curated manually, then `11_build_reference_set.sh` wrote the kept
accessions to `reference_accessions.tsv` and their Pfam models to
`pfam_models.txt`. Final set: 22 reference proteins.

## Sequence search

`03_search_diamond_hmmer.sh`
- DIAMOND blastp, `--very-sensitive`, E <= 1e-5
- HMMER `hmmsearch --cut_ga` against the Pfam models

Filter: >= 30% identity AND >= 70% reference coverage (qcovhsp).

Results: 1318 raw DIAMOND hits -> 209 after filtering (best per protein);
203 HMMER protein-domain hits across 196 proteins; 54 found by both.

Only 2 of 9 classes survive the filter: nylon polyamidase (175) and
desulfurization (34). No hits pass for PET, polyurethane, phthalate,
styrene, polyethylene or rubber.

## Structure search

`20_alphafold_array.sh`, `21_collect_and_search.sh`

Reference structures taken from AlphaFold DB (v6) rather than predicted.
Candidate structures predicted with AlphaFold 2.3.4 (`full_dbs`, monomer,
relaxation disabled). Compared with Foldseek against the reference set.

Shortlist (12 proteins): top 3 DIAMOND hits per surviving class, top 5
PETase-Pfam hits that failed the DIAMOND filter, and one verified
non-candidate as a negative control.

### Pipeline validation

Q3L8N0 (Lcp, Streptomyces sp. K30) re-predicted from sequence and compared
with its own AlphaFold DB model:
- TM-score 0.951, LDDT 0.961
- mean pLDDT 90.3 (AlphaFold DB reports 89.8)

Same-family references score TM 0.90-0.95 against each other; unrelated
references score 0.15-0.29. 

## Notes

`run_alphafold_patched.py` is the LUNARC `run_alphafold.py` with two fixes
for the ColabFold-patched build: `model_runner.predict()` returns a tuple
rather than a dict, and `ranking_debug.json` writing fails on numpy arrays.
