#!/bin/bash
set -euo pipefail
ST=/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures

python3 - <<'PY'
import pickle, glob, os, shutil, numpy as np
ST="/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures"
out=os.path.join(ST,"af_best"); os.makedirs(out, exist_ok=True)
rows=[]
for d in sorted(glob.glob(os.path.join(ST,"af_out","*"))):
    if not os.path.isdir(d): continue
    best=None
    for f in glob.glob(os.path.join(d,"result_model_*.pkl")):
        p=float(np.mean(pickle.load(open(f,'rb'))['plddt']))
        tag=os.path.basename(f)[len("result_"):-len(".pkl")]
        if best is None or p>best[0]: best=(p,tag)
    if best is None:
        print("NO MODELS:", os.path.basename(d)); continue
    shutil.copy(os.path.join(d,"unrelaxed_%s.pdb"%best[1]),
                os.path.join(out, os.path.basename(d)+".pdb"))
    rows.append((os.path.basename(d), best[1], round(best[0],2)))
with open(os.path.join(ST,"plddt_summary.tsv"),"w") as fh:
    fh.write("protein\tbest_model\tmean_plddt\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
print(len(rows), "structures collected")
PY

foldseek easy-search $ST/af_best $ST/refDB $ST/candidates_vs_refs.tsv $ST/fs_tmp \
  --format-output "query,target,alntmscore,lddt,evalue,prob,alnlen,qlen,tlen"
echo "--- done ---"
