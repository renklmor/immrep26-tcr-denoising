"""D1, zweiter Teil: stimmen die Sequenzen in test.csv mit dem Cluster ueberein?

Aufruf (Pfade als Argumente):

    python3 scripts/check_testset.py <test.csv> <records.csv> [<sample_submission.csv>]

`records.csv` ist `immrep26_nettcrfold.csv` mit den Spalten name, A3, B3,
TRA_aa, TRB_aa, epitope_aa, hla_long, vdjdb_score.


Die Frage ist nicht akademisch. Die Betreuung hat die Strukturen aus TRA_aa/TRB_aa
gebaut. Die Organisatoren liefern full_seq_alpha_aa/full_seq_beta_aa und
empfehlen ausdruecklich, diese statt eigener Reassemblierung zu verwenden.
Weichen sie ab, ranken wir Strukturen, die zu anderen Sequenzen gehoeren.
"""
import csv
import sys
from collections import Counter


def rd(p):
    with open(p, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


test_p, seq_p = sys.argv[1:3]
test = {r["tcr_id"]: r for r in rd(test_p)}
clus = {r["name"]: r for r in rd(seq_p)}

print(f"test.csv: {len(test)} Records   Cluster: {len(clus)} Records")
both = sorted(set(test) & set(clus))
print(f"gemeinsam ueber tcr_id: {len(both)}")

checks = [
    ("CDR3alpha", lambda t, c: (t["cdr3_alpha_aa"], c["A3"])),
    ("CDR3beta", lambda t, c: (t["cdr3_beta_aa"], c["B3"])),
    ("TCRalpha voll", lambda t, c: (t["full_seq_alpha_aa"], c["TRA_aa"])),
    ("TCRbeta voll", lambda t, c: (t["full_seq_beta_aa"], c["TRB_aa"])),
    ("Epitop", lambda t, c: (t["epitope_aa"], c["epitope_aa"])),
    ("HLA", lambda t, c: (t["hla_long"], c["hla_long"])),
    ("vdjdb_score", lambda t, c: (str(float(t["vdjdb_score"])),
                                  str(float(c["vdjdb_score"])))),
]

for name, get in checks:
    bad = []
    for k in both:
        a, b = get(test[k], clus[k])
        if a.strip() != b.strip():
            bad.append((k, a, b))
    flag = "OK" if not bad else f"{len(bad)} ABWEICHUNGEN"
    print(f"\n{name:16s} {flag}")
    for k, a, b in bad[:8]:
        print(f"   {k}")
        print(f"     test.csv: {a[:90]}")
        print(f"     Cluster:  {b[:90]}")
    if len(bad) > 8:
        print(f"   ... und {len(bad)-8} weitere")

# Teilstring-Beziehung: ist die Clustersequenz eine getrimmte V-Domaene?
print("\n--- Beziehung full_seq zu TRA_aa/TRB_aa, falls sie abweichen ---")
rel = Counter()
for k in both:
    t, c = test[k], clus[k]
    for lbl, a, b in (("alpha", t["full_seq_alpha_aa"], c["TRA_aa"]),
                      ("beta", t["full_seq_beta_aa"], c["TRB_aa"])):
        a, b = a.strip(), b.strip()
        if a == b:
            rel[f"{lbl}: identisch"] += 1
        elif b in a:
            rel[f"{lbl}: Cluster ist Teilstring von test.csv "
                f"(gekuerzt um {len(a)-len(b)})"] += 1
        elif a in b:
            rel[f"{lbl}: test.csv ist Teilstring des Clusters"] += 1
        else:
            rel[f"{lbl}: unvereinbar"] += 1
for k, v in sorted(rel.items()):
    print(f"  {v:5d}  {k}")

print("\n--- Zeilenreihenfolge von test.csv ---")
order = [r["tcr_id"] for r in rd(test_p)]
eps = [t.rsplit("_", 1)[-1] for t in order]
blocks, prev = [], None
for e in eps:
    if e != prev:
        blocks.append([e, 0])
        prev = e
    blocks[-1][1] += 1
print(f"{len(blocks)} zusammenhaengende Bloecke: "
      + ", ".join(f"{e} {n}" for e, n in blocks))
same = order == [r["tcr_id"] for r in rd(sys.argv[3])] if len(sys.argv) > 3 \
    else None
if same is not None:
    print(f"Reihenfolge identisch zu tcrdist_predictions.csv: {same}")
