"""5a/5b — Pool-Effekt und Well-Index-Artefakt. Reine Hypothesentests.

Prueft die beiden Artefakte, die aus der Zerlegung von `tcr_id` in
pool_platte_well_wellindex_epitop folgen (KAGGLE_IMMREP26.md, Abschnitt 5):

5a  Pool-Effekt an NLVPMVATV, dem einzigen Epitop in beiden Pools.
    Validierender Anteil, Scoreverteilungen, nndist — und als
    entscheidende Kontrolle, ob die *Diskriminierung* sich unterscheidet
    oder nur die Lage.
5b  Well-Index gegen Label, je Public-Epitop, plus Platte als Faktor.

**Hypothesentests, kein Modelltuning.** Es wird nichts ausgewaehlt und
nichts optimiert; Effektgroessen stehen neben den p-Werten, und die
Nachweisgrenze bei den vorliegenden n wird mitberichtet.

Aufruf (Pfade als Argumente, nichts hartkodiert):

    python3 scripts/artefakt_tests.py \
        <tcrdist_predictions.csv> <records.csv> <scores.csv>

`records.csv` ist `immrep26_nettcrfold.csv` (Spalten name, epitope_aa,
pos/neg/ambiguous), `scores.csv` die Ausgabe von `af3_score.py`.
Die Daten liegen lokal bzw. auf dem Cluster, nie im Repo (harte Regel 6).
"""
import csv
import math
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loeo_model import partial_auc  # noqa: E402

kaggle_p, records_p, scores_p = sys.argv[1:4]
PUBLIC = ["GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML"]


def rd(p):
    with open(p, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def split_id(t):
    """pool_platte_well_wellindex_epitop."""
    parts = t.split("_")
    return {"pool": int(parts[0]), "plate": f"{parts[0]}_{parts[1]}",
            "well": parts[2], "wellindex": int(parts[3]),
            "epitope": "_".join(parts[4:])}


nnd = {r["tcr_id"]: float(r["nndist"]) for r in rd(kaggle_p)}
lab = {}
def flag(v):
    try:
        return float(v) == 1.0
    except (TypeError, ValueError):
        return False


for r in rd(records_p):
    if flag(r["pos"]):
        lab[r["name"]] = 1
    elif flag(r["neg"]):
        lab[r["name"]] = 0
    elif flag(r["ambiguous"]):
        lab[r["name"]] = None   # vorhanden, aber aus jeder Bewertung ignoriert
sc = {r["record_id"]: r for r in rd(scores_p)}


def num(d, k):
    v = d.get(k, "")
    try:
        f = float(v)
        return None if math.isnan(f) else f
    except (TypeError, ValueError):
        return None


def cliffs_delta(a, b):
    """Rank-biserial / Cliff's delta aus der Mann-Whitney-U-Statistik."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    u = stats.mannwhitneyu(a, b, alternative="two-sided")
    return 2.0 * u.statistic / (len(a) * len(b)) - 1.0, u.pvalue


def hl_shift(a, b):
    """Hodges-Lehmann-Schaetzer der Lageverschiebung (Median aller Differenzen)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.median(np.subtract.outer(a, b).ravel()))


def prop_ci(k, n):
    if n == 0:
        return (float("nan"),) * 3
    lo, hi = stats.beta.ppf([0.025, 0.975], k + 0.5, n - k + 0.5)
    return k / n, lo, hi


print("=" * 78)
print("5a  POOL-EFFEKT AN NLVPMVATV  —  dasselbe Epitop in beiden Pools")
print("=" * 78)

rows = []
for t in nnd:
    if not t.endswith("_NLVPMVATV"):
        continue
    m = split_id(t)
    rows.append((t, m["pool"], m["plate"], m["wellindex"], lab.get(t, "NA")))

for p in (1, 2):
    sub = [r for r in rows if r[1] == p]
    plates = sorted({r[2] for r in sub})
    print(f"Pool {p}: {len(sub)} Records, Platten {plates}")

print("\n--- (a) validierender Anteil, ambiguous ausgeschlossen ---")
tab = []
for p in (1, 2):
    ys = [r[4] for r in rows if r[1] == p and r[4] in (0, 1)]
    amb = sum(1 for r in rows if r[1] == p and r[4] is None)
    na = sum(1 for r in rows if r[1] == p and r[4] == "NA")
    k, n = sum(ys), len(ys)
    pr, lo, hi = prop_ci(k, n)
    tab.append((k, n - k))
    print(f"  Pool {p}: pos={k:3d} neg={n-k:3d} n={n:3d}  "
          f"Anteil={pr:.3f} [95% {lo:.3f}–{hi:.3f}]   "
          f"(ambiguous {amb}, ohne Label {na})")

odds, pf = stats.fisher_exact([[tab[0][0], tab[0][1]], [tab[1][0], tab[1][1]]])
n1, n2 = sum(tab[0]), sum(tab[1])
p1, p2 = tab[0][0] / n1, tab[1][0] / n2
rd_ = p1 - p2
se = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
h = 2 * math.asin(math.sqrt(p1)) - 2 * math.asin(math.sqrt(p2))
print(f"\n  Risikodifferenz Pool1 - Pool2 = {rd_:+.4f} "
      f"[95% {rd_-1.96*se:+.4f}–{rd_+1.96*se:+.4f}]")
print(f"  Odds Ratio = {odds:.3f}   Fisher exakt p = {pf:.4f}")
print(f"  Cohens h = {h:+.4f}  (|h| 0.2 klein, 0.5 mittel, 0.8 gross)")
nh = (1.96 + 0.8416) ** 2 * (1 / n1 + 1 / n2)
print(f"  Teststaerke: bei n={n1}/{n2} ist mit 80 % Power / alpha=.05 "
      f"erst |h| >= {math.sqrt(nh):.3f} nachweisbar,")
print(f"               das entspricht um p={p2:.2f} herum einer Differenz von "
      f"rund {abs(math.sin((2*math.asin(math.sqrt(p2))+math.sqrt(nh))/2)**2 - p2):.3f}.")

print("\n--- (b) Interface-PAE und (c) nndist zwischen den Pools ---")
feats = [("pae_iface_alpha", "roh, klein = gut"),
         ("pae_iface_beta", "roh, klein = gut"),
         ("pae_iface_tcr", "roh, klein = gut"),
         ("ipsae_d0dom_alpha", "gross = gut"),
         ("ipsae_d0dom_beta", "gross = gut"),
         ("cdr3_plddt", "gross = gut")]
print(f"{'Groesse':20s} {'n1':>4s} {'n2':>4s} {'Median1':>8s} {'Median2':>8s} "
      f"{'HL-Shift':>9s} {'Cliff d':>8s} {'p (MWU)':>9s}")
for f, _note in feats:
    a = [num(sc[r[0]], f) for r in rows if r[1] == 1 and r[0] in sc]
    b = [num(sc[r[0]], f) for r in rows if r[1] == 2 and r[0] in sc]
    a = [x for x in a if x is not None]
    b = [x for x in b if x is not None]
    if len(a) < 5 or len(b) < 5:
        print(f"{f:20s}  zu wenige Werte ({len(a)}/{len(b)})")
        continue
    d, p = cliffs_delta(a, b)
    print(f"{f:20s} {len(a):4d} {len(b):4d} {np.median(a):8.3f} "
          f"{np.median(b):8.3f} {hl_shift(a,b):+9.3f} {d:+8.3f} {p:9.4f}")

a = [nnd[r[0]] for r in rows if r[1] == 1]
b = [nnd[r[0]] for r in rows if r[1] == 2]
d, p = cliffs_delta(a, b)
print(f"{'nndist (tcrdist)':20s} {len(a):4d} {len(b):4d} {np.median(a):8.3f} "
      f"{np.median(b):8.3f} {hl_shift(a,b):+9.3f} {d:+8.3f} {p:9.4f}")
print("  Teststaerke MWU: bei n=171/195 ist |Cliffs d| >= "
      f"{2*(1.96+0.8416)*math.sqrt((171+195+1)/(12.0*171*195)):.3f} nachweisbar.")

print("\n--- (d) Kontrollfrage: diskriminiert der Score in beiden Pools gleich gut? ---")
print(f"{'Groesse':20s} {'pAUC Pool1':>11s} {'pAUC Pool2':>11s} {'Delta':>8s}")
for f, _ in feats:
    out = []
    for p_ in (1, 2):
        y, s = [], []
        for r in rows:
            if r[1] != p_ or r[4] not in (0, 1) or r[0] not in sc:
                continue
            v = num(sc[r[0]], f)
            if v is None:
                continue
            y.append(r[4])
            s.append(-v if f.startswith("pae_") else v)
        out.append(partial_auc(np.array(y), np.array(s), 0.1, "mcclish")
                   if len(set(y)) == 2 else float("nan"))
    print(f"{f:20s} {out[0]:11.4f} {out[1]:11.4f} {out[0]-out[1]:+8.4f}")

print()
print("=" * 78)
print("5b  WELL-INDEX GEGEN LABEL, je Public-Epitop")
print("=" * 78)
print("AUC_0.1 in allen drei Normierungen (K5). Zufall: mcclish 0.5, "
      "frac 0.05, raw 0.005.")

allrows = []
for t in nnd:
    m = split_id(t)
    allrows.append((t, m["pool"], m["plate"], m["wellindex"], m["epitope"],
                    lab.get(t, "NA")))

for e in PUBLIC:
    sub = [r for r in allrows if r[4] == e and r[5] in (0, 1)]
    y = np.array([r[5] for r in sub])
    w = np.array([r[3] for r in sub], float)
    print(f"\n{e}  n={len(sub)}  pos={int(y.sum())}  neg={int((1-y).sum())}")
    for sign, name in ((1.0, "wellindex"), (-1.0, "-wellindex")):
        line = f"  {name:12s}"
        for mode in ("mcclish", "frac", "raw"):
            line += f"  {mode}={partial_auc(y, sign*w, 0.1, mode):.4f}"
        print(line)
    u = stats.mannwhitneyu(w[y == 1], w[y == 0], alternative="two-sided")
    dlt = 2.0 * u.statistic / (int(y.sum()) * int((1 - y).sum())) - 1.0
    print(f"  Mann-Whitney wellindex pos vs neg: U={u.statistic:.0f} "
          f"p={u.pvalue:.4f}  Cliffs d={dlt:+.3f}  "
          f"(vollstaendiges AUC = {(dlt+1)/2:.3f})")
    plates = sorted({r[2] for r in sub})
    if len(plates) > 1:
        ct = [[sum(1 for r in sub if r[2] == pl and r[5] == 1),
               sum(1 for r in sub if r[2] == pl and r[5] == 0)] for pl in plates]
        ct = [c for c in ct if sum(c) >= 5]
        if len(ct) > 1:
            chi = stats.chi2_contingency(np.array(ct))
            print(f"  Platte als Faktor ({len(ct)} Platten mit n>=5): "
                  f"chi2={chi.statistic:.2f} df={chi.dof} p={chi.pvalue:.4f}")
            for pl, c in zip([p for p in plates
                              if sum(1 for r in sub if r[2] == p) >= 5], ct):
                pr, lo, hi = prop_ci(c[0], sum(c))
                print(f"    {pl:6s} n={sum(c):4d} pos-Anteil={pr:.3f} "
                      f"[{lo:.3f}-{hi:.3f}]")
        # Well-Index innerhalb der Platte, also ohne Plattenkonfundierung
        ds, ns = [], 0
        for pl in plates:
            s2 = [r for r in sub if r[2] == pl]
            y2 = np.array([r[5] for r in s2])
            if len(set(y2)) < 2 or len(s2) < 20:
                continue
            w2 = np.array([r[3] for r in s2], float)
            u2 = stats.mannwhitneyu(w2[y2 == 1], w2[y2 == 0])
            ds.append(2.0 * u2.statistic / (y2.sum() * (1 - y2).sum()) - 1.0)
            ns += len(s2)
        if ds:
            print(f"  innerhalb der Platte: Cliffs d = "
                  f"{[round(x,3) for x in ds]} (n={ns})")

print("\n--- nndist-Baseline der Organisatoren auf den Public-Labels ---")
print("Vorzeichen wie eingereicht: prediction = -nndist.")
macro = {m: [] for m in ("mcclish", "frac", "raw")}
for e in PUBLIC:
    sub = [r for r in allrows if r[4] == e and r[5] in (0, 1)]
    y = np.array([r[5] for r in sub])
    s = np.array([-nnd[r[0]] for r in sub])
    line = f"  {e:12s} n={len(sub):4d}"
    for m in ("mcclish", "frac", "raw"):
        v = partial_auc(y, s, 0.1, m)
        macro[m].append(v)
        line += f"  {m}={v:.4f}"
    print(line)
print("  " + "-" * 60)
print("  Macro      " + "       " + "  ".join(
    f"{m}={np.mean(v):.4f}" for m, v in macro.items()))
