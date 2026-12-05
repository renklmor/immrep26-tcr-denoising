"""Komplementaritaet von Sequenzaehnlichkeit und Strukturkonfidenz.

Die Frage, die in der Arbeit traegt: messen `nndist` (tcrdist-Distanz zum
naechsten Nachbarn) und die AF3-Strukturscores **dasselbe** oder
**verschiedene Dinge**? Wenn verschiedene, erklaert das, warum die
Kombination den schlechtesten Epitopwert hebt, obwohl sie im Macro-Mittel
fast nichts gewinnt.

Gerechnet wird pro Epitop, weil die Metrik pro Epitop rankt:

* **Spearman** zwischen `nndist` und jedem Strukturscore, vorzeichenbereinigt
  (beide auf "gross = wahrscheinlicher validierend" gedreht)
* **AUC_0.1 je Verfahren**, damit sichtbar ist, wo welches traegt
* **Anteil gemeinsamer Treffer** im obersten Zehntel — der Bereich, den
  AUC_0.1 ueberhaupt bewertet

Hypothesentests, kein Tuning. Nichts hier waehlt ein Modell aus.

Aufruf:

    python3 scripts/komplementaritaet.py <scores.csv> <records.csv> \\
        <tcrdist_predictions.csv>
"""
from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loeo_model import partial_auc  # noqa: E402

# Richtung: True = gross ist gut, False = klein ist gut
FEATS = {
    "minpae_paper": False,
    "ipsae_d0dom_beta": True,
    "ipsae_d0dom_alpha": True,
    "pae_iface_beta": False,
    "cdr3_plddt": True,
}
CALIB = ["GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML"]


def rd(p):
    with open(p, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def num(v):
    try:
        f = float(v)
        return None if math.isnan(f) else f
    except (TypeError, ValueError):
        return None


def flag(v):
    try:
        return float(v) == 1.0
    except (TypeError, ValueError):
        return False


def main(argv=None):
    argv = argv or sys.argv[1:]
    scores_p, records_p, tcrdist_p = argv[:3]
    sc = {r["record_id"]: r for r in rd(scores_p)}
    nnd = {r["tcr_id"]: float(r["nndist"]) for r in rd(tcrdist_p)}
    lab = {}
    for r in rd(records_p):
        if flag(r["pos"]):
            lab[r["name"]] = 1
        elif flag(r["neg"]):
            lab[r["name"]] = 0

    print("=" * 78)
    print("Spearman zwischen nndist und den Strukturscores, pro Epitop")
    print("beide auf 'gross = wahrscheinlicher validierend' gedreht")
    print("=" * 78)
    print(f"{'Epitop':12s} {'n':>5s} " + " ".join(f"{k[:14]:>15s}" for k in FEATS))
    rows_out = {}
    for ep in CALIB:
        names = [n for n in sc if sc[n]["epitope"] == ep and n in lab and n in nnd]
        line = f"{ep:12s} {len(names):5d} "
        rows_out[ep] = {}
        for f, big_good in FEATS.items():
            xs, ys = [], []
            for n in names:
                v = num(sc[n].get(f))
                if v is None:
                    continue
                xs.append(-nnd[n])                 # klein = gut -> gedreht
                ys.append(v if big_good else -v)
            if len(xs) < 10:
                line += f"{'n/a':>15s}"
                continue
            rho, p = stats.spearmanr(xs, ys)
            rows_out[ep][f] = rho
            star = "*" if p < 0.05 else " "
            line += f"{rho:+14.3f}{star}"
        print(line)
    print("\n* = p < 0.05. Werte nahe 0 heissen: die Verfahren messen "
          "verschiedene Dinge.")
    allr = [r for ep in rows_out for r in rows_out[ep].values()]
    print(f"Spannweite aller Korrelationen: {min(allr):+.3f} bis {max(allr):+.3f}, "
          f"Median {np.median(allr):+.3f}")

    print()
    print("=" * 78)
    print("Ueberlappung im obersten Zehntel — dem Bereich, den AUC_0.1 bewertet")
    print("=" * 78)
    print(f"{'Epitop':12s} {'Top-10%':>8s} {'nndist':>8s} {'Struktur':>9s} "
          f"{'gemeinsam':>10s} {'Jaccard':>8s}")
    for ep in CALIB:
        names = [n for n in sc if sc[n]["epitope"] == ep and n in lab and n in nnd]
        k = max(1, len(names) // 10)
        top_n = set(sorted(names, key=lambda n: nnd[n])[:k])
        f = "minpae_paper"
        have = [n for n in names if num(sc[n].get(f)) is not None]
        top_s = set(sorted(have, key=lambda n: num(sc[n][f]))[:k])
        inter = top_n & top_s
        union = top_n | top_s
        print(f"{ep:12s} {k:8d} {len(top_n):8d} {len(top_s):9d} "
              f"{len(inter):10d} {len(inter)/len(union):8.3f}")
    print("\nJaccard nahe 0: die beiden Verfahren setzen **verschiedene** "
          "Records nach oben.")

    print()
    print("=" * 78)
    print("AUC_0.1 je Verfahren und Epitop (McClish, Zufall 0.5)")
    print("=" * 78)
    print(f"{'Epitop':12s} {'nndist':>8s} {'minpae':>8s} {'ipsae_b':>8s} "
          f"{'besser':>10s}")
    for ep in CALIB:
        names = [n for n in sc if sc[n]["epitope"] == ep and n in lab and n in nnd]
        y = np.array([lab[n] for n in names])
        vals = {}
        vals["nndist"] = partial_auc(y, np.array([-nnd[n] for n in names]), 0.1,
                                     "mcclish")
        for f, big_good in (("minpae_paper", False), ("ipsae_d0dom_beta", True)):
            s = []
            for n in names:
                v = num(sc[n].get(f))
                s.append((v if big_good else -v) if v is not None
                         else -1e9 if big_good else -1e9)
            vals[f] = partial_auc(y, np.array(s), 0.1, "mcclish")
        best = max(vals, key=vals.get)
        print(f"{ep:12s} {vals['nndist']:8.3f} {vals['minpae_paper']:8.3f} "
              f"{vals['ipsae_d0dom_beta']:8.3f} {best[:10]:>10s}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
