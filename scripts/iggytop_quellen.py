"""Leakage-Pruefung: welche EINZELNE Quelle traegt das Signal?

Wenn eine Quelle den TCRvdb-Screen selbst enthaelt, waere n_quellen der
Loesungsschluessel und nicht ein Feature.
"""
import csv, gzip, json, sys, collections, statistics as st

with gzip.open(sys.argv[1], "rt") as fh:
    zellen = json.load(fh)["cells"]
PUB = {"GILGFVFTL","YLQPRTFLL","TTDPSFLGRY","NLVPMVATV","GLCTLVAML"}

quellen = collections.defaultdict(set)
pmid_von = collections.defaultdict(set)
for c in zellen:
    ep = (c.get("epitope_sequence") or "").strip().upper()
    if not ep: continue
    j = {}
    for ch in c.get("chains") or []:
        if ch.get("locus") in ("TRA","TRB") and ch.get("junction_aa"):
            j[ch["locus"]] = ch["junction_aa"].strip().upper()
    if "TRA" in j and "TRB" in j:
        k = (j["TRA"], j["TRB"], ep)
        quellen[k].add(c.get("source") or "?")
        if c.get("PMID"): pmid_von[k].add((c["PMID"], c.get("source")))

recs = {r["name"]: r for r in csv.DictReader(open(sys.argv[2]))}
test = list(csv.DictReader(open(sys.argv[3])))

def auroc(paare):
    w = sorted(paare)
    r, i = {}, 0
    while i < len(w):
        j = i
        while j+1 < len(w) and w[j+1][0]==w[i][0]: j += 1
        for k in range(i,j+1): r[k] = (i+j)/2 + 1
        i = j+1
    n1 = sum(1 for _,y in w if y==1); n0 = len(w)-n1
    if not n1 or not n0: return float("nan")
    rpos = sum(r[k] for k,(s,y) in enumerate(w) if y==1)
    return (rpos - n1*(n1+1)/2)/(n1*n0)

DBS = ["IEDB","TRAIT","CEDAR","BATCAVE","ITRAP","MCPAS","TCR3D","NEOTCR"]
proep = collections.defaultdict(list)
for t in test:
    ep = t["epitope_aa"].strip().upper()
    if ep not in PUB: continue
    rec = recs.get(t["tcr_id"])
    if not rec: continue
    try:
        p, a = float(rec["pos"]), float(rec["ambiguous"])
    except ValueError: continue
    if a == 1.0: continue
    k = (t["cdr3_alpha_aa"].strip().upper(), t["cdr3_beta_aa"].strip().upper(), ep)
    proep[ep].append((quellen.get(k,set()), 1 if p==1.0 else 0))

print(f"{'Quelle':12s} {'Macro':>7s} {'Boden':>7s}  {'Anteil ja':>9s}  {'bei pos':>8s} {'bei neg':>8s}")
for db in DBS:
    per, ja, japos, janeg, npos, nneg = {}, 0, 0, 0, 0, 0
    tot = 0
    for ep, lst in proep.items():
        per[ep] = auroc([(1 if db in q else 0, y) for q,y in lst])
        for q,y in lst:
            tot += 1
            hit = db in q
            ja += hit
            if y==1: npos+=1; japos+=hit
            else:    nneg+=1; janeg+=hit
    gueltig=[v for v in per.values() if v==v]
    print(f"{db:12s} {st.mean(gueltig):7.4f} {min(gueltig):7.4f}  {100*ja/tot:8.1f} %  "
          f"{100*japos/npos:7.1f} % {100*janeg/nneg:7.1f} %")
