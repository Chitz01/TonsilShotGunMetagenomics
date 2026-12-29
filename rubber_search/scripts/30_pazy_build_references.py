import json, re, sys, collections
W = "/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search"
d = json.load(open(W + "/pazy/pazy_verified.json"))
items = d if isinstance(d, list) else d.get("results", d.get("proteins", []))
print("records:", len(items))

def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]", "_", (s or "").strip())[:40] or "unnamed"

fa  = open(W + "/pazy/reference_pazy.faa", "w")
tsv = open(W + "/pazy/reference_pazy.tsv", "w")
tsv.write("pazy_id\tname\tsubstrates\tuniprot\torganism\tlength\talphafold_url\n")
seen, n = {}, 0
for p in items:
    seq = p.get("amino_acid_sequence")
    if not seq:
        continue
    subs = sorted({(s.get("abbreviation") or s.get("name")) for s in p.get("substrates", [])})
    sub  = "+".join(subs) if subs else "NA"
    acc  = p.get("uniprot_accession") or ("PAZY%s" % p.get("id"))
    nm   = clean(p.get("name"))
    org  = p.get("organism")
    org  = org.get("name") if isinstance(org, dict) else (org or "")
    hid = "%s|%s|%s" % (nm, sub, acc)
    seen[hid] = seen.get(hid, 0) + 1
    if seen[hid] > 1:
        hid = "%s_%d" % (hid, seen[hid])
    fa.write(">%s\n%s\n" % (hid, seq))
    tsv.write("\t".join(map(str, [p.get("id"), nm, sub, acc, org,
              p.get("sequence_length"), p.get("alphafold_url") or ""])) + "\n")
    n += 1
fa.close(); tsv.close()
print("wrote", n, "sequences to pazy/reference_pazy.faa")
c = collections.Counter(l.split("\t")[2] for l in
                        open(W + "/pazy/reference_pazy.tsv").readlines()[1:])
for k, v in c.most_common(20):
    print("  %-20s %d" % (k, v))
