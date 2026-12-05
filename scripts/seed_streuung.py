#!/usr/bin/env python3
"""Streuung ueber die drei Seeds als Feature — lohnt sie sich?

Pro Record und pro AF3-Metrik zusaetzlich zur max-Aggregation (E8):
std (ddof=1), range (max-min) und Variationskoeffizient std/|mean| ueber
die drei Seeds. Angehaengt ans AF3-Teilmodell, LOEO ueber die fuenf
Kalibrierungsepitope, Macro-AUROC und Boden gegen das aktuelle
AF3-Teilmodell (0.809 / 0.678).

Geschachtelt heisst hier: welche Streuungsfeatures dazukommen, wird in einer
inneren LOEO **nur auf den vier Trainingsepitopen** bestimmt. Das gewertete
Epitop sieht die Auswahl nicht.

Zusaetzlich: Spearman jeder Streuungsspalte gegen `total_len`. Korreliert
die Streuung mit der Komplexlaenge, ist sie ein Laengenproxy und nicht
brauchbar.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import af3_confidence as ac  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")
ZIEL = ("CINGVCWTV", "LLWNGPMAV", "LTDEMIAQY")


def seedwerte(pfad):
    """Pro Record und Seed die 27 Basisfeatures, namentlich aufgeloest."""
    zeilen = []
    with open(pfad, newline="") as fh:
        for row in csv.DictReader(fh):
            rec = (row.get("pdb_id") or "").strip()
            if not rec:
                continue
            z = {"record_id": rec, "seed": row.get("seed")}
            for name, (cols, wie) in ac.EXPANDED_MAP.items():
                vals = [v for v in (ac.num(row.get(c)) for c in cols) if v is not None]
                z[name] = wie(vals) if vals else np.nan
            # abgeleitete Features wie in af3_confidence.from_expanded
            tcr = [z[k] for k in ("cpiptm_alpha", "cpiptm_beta") if z[k] == z[k]]
            z["cpiptm_tcr"] = max(tcr) if tcr else np.nan
            pae = [z[k] for k in ("cppae_alpha", "cppae_beta") if z[k] == z[k]]
            z["minpae_x"] = min(pae) if pae else np.nan
            zeilen.append(z)
    return pd.DataFrame(zeilen)


def aggregieren(df, basis):
    """max-Aggregation (richtungsbewusst, E8) plus die drei Streuungsmasse."""
    g = df.groupby("record_id")
    out = pd.DataFrame(index=sorted(df["record_id"].unique()))
    for f in basis:
        s = g[f]
        out[f] = s.min() if ac.DIRECTION[f] == "lower_better" else s.max()
        std = s.std(ddof=1)
        mean = s.mean()
        out[f + "__std"] = std
        out[f + "__range"] = s.max() - s.min()
        with np.errstate(divide="ignore", invalid="ignore"):
            out[f + "__cv"] = std / mean.abs()
    out.index.name = "record_id"
    return out.reset_index()


def rangnorm(df, spalten, richtung):
    """Prozentrang innerhalb des Epitops; Richtung nur fuer die Basisfeatures."""
    X = pd.DataFrame(index=df.index)
    for c in spalten:
        r = df.groupby("epitope")[c].rank(pct=True)
        if richtung.get(c) == "lower_better":
            r = 1.0 - r
        X[c] = r.fillna(0.5)
    return X


def loeo(df, spalten, richtung, epitope, C=1.0):
    """Macro-AUROC und Werte je Epitop. Trainiert nie auf dem Zielepitop."""
    X = rangnorm(df, spalten, richtung).to_numpy()
    y = df["label"].to_numpy()
    ep = df["epitope"].to_numpy()
    werte = {}
    for e in epitope:
        tr, te = ep != e, ep == e
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            continue
        m = LogisticRegression(C=C, max_iter=5000).fit(X[tr], y[tr])
        werte[e] = roc_auc_score(y[te], m.predict_proba(X[te])[:, 1])
    return (float(np.mean(list(werte.values()))) if werte else float("nan")), werte


def geschachtelt(df, basis, kandidaten, richtung, epitope, kmax=3, C=0.1):
    """Auswahl der Streuungsfeatures nur auf den vier Trainingsepitopen."""
    werte, gewaehlt = {}, {}
    for e in epitope:
        innen = [x for x in epitope if x != e]
        d_in = df[df["epitope"] != e]
        beste, bestwert = (), -1.0
        for k in range(kmax + 1):
            for komb in itertools.combinations(kandidaten, k):
                m, _ = loeo(d_in, basis + list(komb), richtung, innen, C)
                if m == m and m > bestwert:
                    bestwert, beste = m, komb
        _, w = loeo(df, basis + list(beste), richtung, [e], C)
        if e in w:
            werte[e] = w[e]
            gewaehlt[e] = beste
    return (float(np.mean(list(werte.values()))) if werte else float("nan")), werte, gewaehlt


def bericht(name, macro, werte):
    boden = min(werte.values()) if werte else float("nan")
    je = "  ".join(f"{e[:3]} {werte[e]:.3f}" for e in sorted(werte))
    print(f"{name:<46} Macro {macro:.4f}  Boden {boden:.3f}   {je}")
    return macro, boden


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expanded", required=True)
    ap.add_argument("--metrics", required=True, help="collected_af3metrics.csv, nur zur Gegenpruefung")
    ap.add_argument("--records", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--l2", type=float, default=0.1,
                    help="C der logistischen Regression; 0.1 ist der Wert des\nAF3-Teilmodells in predict_stacking.py (Default: %(default)s)")
    a = ap.parse_args()

    basis = [f for f in ac.EXPANDED_FEATURES]
    sd = seedwerte(a.expanded)
    print(f"{sd['record_id'].nunique()} Records x "
          f"{sd.groupby('record_id').size().unique()} Seeds, {len(basis)} Basisfeatures")

    # Gegenpruefung: die fuenf Spalten, die in beiden Dateien stehen, muessen
    # zeichengleiche Werte haben — sonst stammen die Dateien aus zwei Laeufen.
    gp = pd.read_csv(a.metrics, usecols=["pdb_id", "seed", "af_confidence", "iptm",
                                         "ptm", "mean_plddt", "plddt_cdrpep"])
    sd2 = pd.read_csv(a.expanded, usecols=["pdb_id", "seed", "af_confidence", "iptm",
                                           "ptm", "mean_plddt", "plddt_cdrpep"])
    j = gp.merge(sd2, on=["pdb_id", "seed"], suffixes=("_c", "_e"))
    abw = {c: int((~np.isclose(j[c + "_c"], j[c + "_e"], equal_nan=True)).sum())
           for c in ("af_confidence", "iptm", "ptm", "mean_plddt", "plddt_cdrpep")}
    print(f"Gegenpruefung collected vs expanded, {len(j)} Zeilen: Abweichungen {abw}")

    agg = aggregieren(sd, basis)
    streu = [c for c in agg.columns if c.endswith(("__std", "__range", "__cv"))]

    recs = pd.read_csv(a.records)
    recs = recs.rename(columns={"name": "record_id", "epitope_aa": "epitope"})
    df = agg.merge(recs[["record_id", "epitope", "pos", "neg", "ambiguous", "total_len"]],
                   on="record_id", how="left")

    # ---------- Laengenproxy-Pruefung, auf allen 2 645 Records ----------
    zeilen = []
    for c in streu:
        rho, p = spearmanr(df[c], df["total_len"], nan_policy="omit")
        innen = []
        for e, g in df.groupby("epitope"):
            if g[c].notna().sum() > 20 and g[c].nunique() > 2:
                r, _ = spearmanr(g[c], g["total_len"], nan_policy="omit")
                if r == r:
                    innen.append(r)
        zeilen.append({"feature": c, "rho_gepoolt": rho, "p": p,
                       "rho_median_im_epitop": float(np.median(innen)) if innen else np.nan,
                       "rho_max_abs_im_epitop": float(np.max(np.abs(innen))) if innen else np.nan})
    laenge = pd.DataFrame(zeilen).sort_values("rho_gepoolt", key=np.abs, ascending=False)
    print("\n--- Streuung gegen Komplexlaenge (Spearman) ---")
    print(laenge.head(12).to_string(index=False, float_format=lambda v: f"{v: .3f}"))
    print(f"\n|rho| gepoolt: Median {laenge['rho_gepoolt'].abs().median():.3f}, "
          f"Max {laenge['rho_gepoolt'].abs().max():.3f} "
          f"({laenge.iloc[0]['feature']})")
    print(f"|rho| im Epitop: Max {laenge['rho_max_abs_im_epitop'].abs().max():.3f}")
    # Basisfeatures zum Vergleich
    bl = [abs(spearmanr(df[f], df["total_len"], nan_policy="omit")[0]) for f in basis]
    print(f"Vergleich Basisfeatures: |rho| Median {np.median(bl):.3f}, Max {np.max(bl):.3f}")

    # ---------- LOEO ----------
    lab = df[(df["epitope"].isin(KALIB)) & (df["pos"] + df["neg"] == 1)].copy()
    lab["label"] = lab["pos"].astype(int)
    assert not lab["epitope"].isin(ZIEL).any(), "Zielepitop im Training"
    print(f"\n{len(lab)} gelabelte Records, "
          f"{dict(lab['epitope'].value_counts())}")

    richtung = dict(ac.DIRECTION)  # Streuungsfeatures: Vorzeichen lernt die LR
    streu_ok = [c for c in streu if lab[c].notna().sum() > 0.9 * len(lab)
                and lab[c].nunique() > 10]

    print("\n--- LOEO, Macro-AUROC ---")
    erg = {}
    m, w = loeo(lab, basis, richtung, KALIB, a.l2)
    erg["AF3-Teilmodell (Referenz, 27)"] = bericht("AF3-Teilmodell (Referenz, 27)", m, w)
    m, w = loeo(lab, basis + streu_ok, richtung, KALIB, a.l2)
    erg[f"+ alle Streuungsfeatures ({len(streu_ok)})"] = bericht(
        f"+ alle Streuung ({len(streu_ok)}), ohne Auswahl", m, w)
    for suffix in ("__std", "__range", "__cv"):
        g = [c for c in streu_ok if c.endswith(suffix)]
        m, w = loeo(lab, basis + g, richtung, KALIB, a.l2)
        erg[f"+ nur {suffix} ({len(g)})"] = bericht(f"+ nur {suffix} ({len(g)})", m, w)
    m, w = loeo(lab, streu_ok, richtung, KALIB, a.l2)
    erg["nur Streuung, ohne Basis"] = bericht("nur Streuung, ohne Basis", m, w)

    # Vorauswahl fuer die geschachtelte Suche: die 12 Streuungsspalten mit
    # dem hoechsten Einzel-AUROC, damit die Kombinatorik beherrschbar bleibt.
    einzel = []
    for c in streu_ok:
        mm, _ = loeo(lab, [c], richtung, KALIB, a.l2)
        einzel.append((mm, c))
    einzel.sort(reverse=True)
    print("\n--- beste Streuungsfeatures allein ---")
    for mm, c in einzel[:8]:
        print(f"  {c:<34} {mm:.4f}")
    kand = [c for _, c in einzel[:12]]

    m, w, gew = geschachtelt(lab, basis, kand, richtung, KALIB, kmax=2, C=a.l2)
    erg["geschachtelt (Auswahl nur auf 4 Epitopen)"] = bericht(
        "geschachtelt (Auswahl nur auf 4 Epitopen)", m, w)
    print("  gewaehlt je Fold: " + "; ".join(
        f"{e[:3]}: {gew[e] or '()'}" for e in sorted(gew)))

    # Richtung der Streuung, je Epitop: AUROC der rohen Streuung gegen das
    # Label. Unter 0.5 heisst: viel Streuung -> eher nicht validierend.
    print("\n--- Richtung der Streuung (AUROC roh, <0.5 = Streuung spricht gegen) ---")
    for _, c in einzel[:3]:
        teil = []
        for e, g in lab.groupby("epitope"):
            mk = g[c].notna()
            teil.append(f"{e[:3]} {roc_auc_score(g['label'][mk], g[c][mk]):.3f}")
        print(f"  {c:<22} " + "  ".join(teil))

    with open(a.out, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["modell", "macro_auroc", "boden"])
        for k, (mm, bb) in erg.items():
            wr.writerow([k, f"{mm:.4f}", f"{bb:.4f}"])
    laenge.to_csv(a.out.replace(".csv", "_laenge.csv"), index=False)
    print(f"\ngeschrieben: {a.out}")


if __name__ == "__main__":
    main()
