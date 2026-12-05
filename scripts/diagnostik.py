#!/usr/bin/env python3
"""Diagnostik am fertigen Modell — wo es scheitert und ob es uebertraegt.

Kein Verbesserungsversuch, sondern vier Fragen an das bestehende Stacking,
die vorher nie gestellt wurden. Alles lokal, LOEO ueber die fuenf
Kalibrierungsepitope, Macro-AUROC.

1. **Transferstabilitaet.** Die Einzelfeature-AUROC je Epitop: wie stark
   schwankt sie, und gibt es Features, deren Richtung in einem Epitop
   kippt? Das ist die belastbare Form der Frage „uebertraegt das auf die
   drei privaten Epitope?" — eine Verteilungsverschiebung der Rohwerte
   sagt dazu wenig, weil die Rangnormierung je Epitop sie ohnehin
   einebnet. Was zaehlt, ist die **Richtung**.

2. **Verschiebung Kalibrierung -> Ziel.** KS-Abstand je Feature zwischen
   den fuenf gelabelten und den drei zurueckgehaltenen Epitopen. Nach der
   Rangnormierung nicht direkt wirksam, aber ein Hinweis darauf, wie
   verschieden die Epitope ueberhaupt sind.

3. **`ambiguous`.** 252 Records, heute verworfen (E9). Die Alternative
   „als negativ" ist laut K6 nachweislich die falsche Konvention, aber
   nie unter der Wettbewerbsmetrik gemessen worden. Hier nachgeholt,
   zusaetzlich mit abgeschwaechtem Gewicht.

4. **Uneinigkeit der Teilmodelle** als Fehleranzeiger, und ob eine andere
   Kombinationsregel als das Rangmittel sie besser verarbeitet. Sieben
   parameterfreie Regeln, die Regelwahl geschachtelt gewertet.

Aufruf:

    python3 scripts/diagnostik.py \\
        --records        <clusterdata>/immrep26_nettcrfold.csv \\
        --af3-confidence <data_derived>/af3_confidence.csv \\
        --seq-features   <data_derived>/seq_features.csv \\
        --tcrdist-features <data_derived>/tcrdist_features.csv \\
        --out-prefix docs/ergebnisse_diagnostik \\
        --figure     docs/figures/abb12_diagnostik.png
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import predict_stacking as ps  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")
ZIEL = ("CINGVCWTV", "LLWNGPMAV", "LTDEMIAQY")


def teil(X, y, ep, epis, tr_extra, C=0.1, gew=None):
    """LOEO-Vorhersage eines Teilmodells."""
    p = np.full(len(y), np.nan)
    for e in epis:
        tr, te = tr_extra & (ep != e), ep == e
        if len(set(y[tr])) < 2:
            continue
        sw = None if gew is None else gew[tr]
        p[te] = LogisticRegression(C=C, max_iter=5000).fit(
            X[tr], y[tr], sample_weight=sw).predict_proba(X[te])[:, 1]
    return p


def rang(p, ep):
    return pd.Series(p).groupby(ep).rank(pct=True).to_numpy()


def macro(s, y, ep, epis, maske):
    w = {e: float(roc_auc_score(y[maske & (ep == e)], s[maske & (ep == e)]))
         for e in epis if (maske & (ep == e)).sum() > 10}
    return float(np.mean(list(w.values()))), min(w.values()), w


def regeln(ra, rb):
    """Sieben parameterfreie Kombinationen zweier Rangreihen."""
    c = lambda v: np.clip(v, 1e-6, 1 - 1e-6)          # noqa: E731
    logit = lambda v: np.log(c(v) / (1 - c(v)))       # noqa: E731
    return {
        "Rangmittel (heute)": (ra + rb) / 2,
        "Mittel der Logits": 1 / (1 + np.exp(-(logit(ra) + logit(rb)) / 2)),
        "geometrisches Mittel": np.sqrt(c(ra) * c(rb)),
        "harmonisches Mittel": 2 / (1 / c(ra) + 1 / c(rb)),
        "Maximum (optimistisch)": np.maximum(ra, rb),
        "extremerer Rang gewinnt": np.where(np.abs(ra - .5) >= np.abs(rb - .5),
                                            ra, rb),
        "Minimum (pessimistisch)": np.minimum(ra, rb),
    }


def figur(pfad, stab, ks, amb, reg, dis, epis):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 3, figsize=(16, 9))

    # (a) Transferstabilitaet: Spanne der Einzelfeature-AUROC
    for fam, f in (("AF3", "#1565c0"), ("SEQ", "#ef6c00")):
        v = stab[stab.familie == fam]["spanne"]
        ax[0, 0].hist(v, bins=14, alpha=.6, color=f,
                      label=f"{fam}  Median {v.median():.3f}")
    ax[0, 0].set_xlabel("Spanne der Einzelfeature-AUROC über die 5 Epitope")
    ax[0, 0].set_ylabel("Features")
    ax[0, 0].set_title("(a) Welche Spur ist über Epitope stabiler?\n"
                       "links = überträgt besser")
    ax[0, 0].legend(fontsize=8)

    # (b) Mittel gegen schlechtestes Epitop
    for fam, f in (("AF3", "#1565c0"), ("SEQ", "#ef6c00")):
        s = stab[stab.familie == fam]
        ax[0, 1].scatter(s["mittel"], s["min"], s=26, alpha=.75, color=f, label=fam)
    ax[0, 1].axhline(0.5, color="#9b3022", ls="--", lw=1.2,
                     label="Zufall — darunter kippt die Richtung")
    lim = [0.45, 0.95]
    ax[0, 1].plot(lim, lim, color="gray", lw=.8, ls=":")
    ax[0, 1].set_xlim(*lim)
    ax[0, 1].set_xlabel("mittlere AUROC über die 5 Epitope")
    ax[0, 1].set_ylabel("AUROC im schlechtesten Epitop")
    ax[0, 1].set_title("(b) Jedes Feature: Mittel gegen Worst Case")
    ax[0, 1].legend(fontsize=8)
    ax[0, 1].grid(alpha=.3)

    # (c) Verschiebung Kalibrierung -> Ziel
    for fam, f in (("AF3", "#1565c0"), ("SEQ", "#ef6c00")):
        v = ks[ks.familie == fam]["ks"]
        ax[0, 2].hist(v, bins=14, alpha=.6, color=f,
                      label=f"{fam}  Median {v.median():.3f}")
    ax[0, 2].set_xlabel("KS-Abstand Kalibrierungs- vs. Zielepitope")
    ax[0, 2].set_title("(c) Wie fremd sind die privaten Epitope?")
    ax[0, 2].legend(fontsize=8)

    # (d) Uneinigkeit als Fehleranzeiger
    x = np.arange(len(epis))
    ax[1, 0].bar(x - .2, [dis[e][0] for e in epis], .4, label="einige Hälfte",
                 color="#2f6b4f")
    ax[1, 0].bar(x + .2, [dis[e][1] for e in epis], .4, label="uneinige Hälfte",
                 color="#9b3022")
    ax[1, 0].set_xticks(x)
    ax[1, 0].set_xticklabels([e[:3] for e in epis])
    ax[1, 0].set_ylim(0.6, 1.0)
    ax[1, 0].set_ylabel("AUROC des Stackings")
    ax[1, 0].set_title("(d) Uneinigkeit der Teilmodelle sagt Fehler voraus")
    ax[1, 0].legend(fontsize=8)

    # (e) Kombinationsregeln
    r = reg.sort_values("macro")
    ax[1, 1].barh(r["regel"], r["macro"],
                  color=["#2f6b4f" if n.startswith("Rangmittel") else "#90a4ae"
                         for n in r["regel"]])
    ax[1, 1].set_xlim(0.83, 0.87)
    ax[1, 1].set_xlabel("Macro-AUROC")
    ax[1, 1].set_title("(e) Sieben parameterfreie Kombinationsregeln")
    ax[1, 1].tick_params(labelsize=8)

    # (f) ambiguous
    ax[1, 2].barh(amb["variante"], amb["macro"],
                  color=["#2f6b4f" if "verwerfen" in n else "#90a4ae"
                         for n in amb["variante"]])
    ax[1, 2].set_xlim(0.855, 0.868)
    ax[1, 2].set_xlabel("Macro-AUROC")
    ax[1, 2].set_title("(f) Was tun mit den 252 `ambiguous`?")
    ax[1, 2].tick_params(labelsize=8)

    fig.suptitle("Diagnostik am Einreichungsmodell — Transfer, Fehler, "
                 "Kombination", fontsize=13)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(pfad)) or ".", exist_ok=True)
    fig.savefig(pfad, dpi=150)
    print(f"\nFigur -> {pfad}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True)
    ap.add_argument("--af3-confidence", required=True)
    ap.add_argument("--seq-features", required=True)
    ap.add_argument("--tcrdist-features", default=None)
    ap.add_argument("--out-prefix", default=None)
    ap.add_argument("--figure", default=None)
    ap.add_argument("--l2", type=float, default=0.1)
    a = ap.parse_args(argv)

    rec = pd.read_csv(a.records).rename(columns={"name": "record_id",
                                                 "epitope_aa": "epitope"})
    af3 = pd.read_csv(a.af3_confidence).drop(columns=["epitope"], errors="ignore")
    seq = pd.read_csv(a.seq_features).drop(columns=["epitope"], errors="ignore")
    df = rec[["record_id", "epitope", "pos", "neg", "ambiguous"]].merge(
        af3, on="record_id").merge(seq, on="record_id")
    A = [c for c in af3.columns if c != "record_id"]
    S = [c for c in seq.columns if c != "record_id"]
    if a.tcrdist_features:
        td = pd.read_csv(a.tcrdist_features).drop(
            columns=["epitope_aa", "epitope"], errors="ignore")
        df = df.merge(td, on="record_id")
        S += [c for c in td.columns if c != "record_id"]
    fam = {**{f: "AF3" for f in A}, **{f: "SEQ" for f in S}}

    lab = df[df.epitope.isin(KALIB)].reset_index(drop=True)
    lab["label"] = (lab.pos == 1).astype(float)
    ep = lab.epitope.to_numpy()
    epis = [e for e in KALIB if e in set(ep)]
    y = lab.label.to_numpy()
    hart = ((lab.pos == 1) | (lab.neg == 1)).to_numpy()
    amb_m = (lab.ambiguous == 1).to_numpy()
    print(f"{len(df)} Records; {int(hart.sum())} hart gelabelt, "
          f"{int(amb_m.sum())} ambiguous, {len(A)} AF3- / {len(S)} Sequenzfeatures")

    # ---------- 1. Transferstabilitaet ----------
    rows = []
    for f in A + S:
        v = []
        for e in epis:
            g = lab[(lab.epitope == e) & hart]
            x = pd.to_numeric(g[f], errors="coerce")
            if x.notna().sum() > 20 and x.nunique() > 2:
                vz = -1.0 if ps.DIRECTION.get(f) == "lower_better" else 1.0
                v.append(roc_auc_score(g.label, vz * x.fillna(x.median())))
        if len(v) == len(epis):
            rows.append({"feature": f, "familie": fam[f], "mittel": np.mean(v),
                         "spanne": max(v) - min(v), "min": min(v)})
    stab = pd.DataFrame(rows)
    print("\n--- 1. Stabilitaet der Einzelfeature-AUROC ueber die 5 Epitope ---")
    for k in ("AF3", "SEQ"):
        s = stab[stab.familie == k]
        print(f"  {k}: n={len(s):2d}  mittlere AUROC {s.mittel.mean():.3f}  "
              f"Median-Spanne {s.spanne.median():.3f}  "
              f"Features mit min < 0.5: {int((s['min'] < 0.5).sum())}")
    print("\n  Instabilste fuenf:")
    print(stab.sort_values("spanne", ascending=False).head(5).to_string(
        index=False, float_format=lambda v: f"{v: .3f}"))

    # ---------- 2. Verschiebung ----------
    rows = []
    for f in A + S:
        p = pd.to_numeric(df.loc[df.epitope.isin(KALIB), f], errors="coerce").dropna()
        q = pd.to_numeric(df.loc[df.epitope.isin(ZIEL), f], errors="coerce").dropna()
        if len(p) > 50 and len(q) > 50:
            d, pv = ks_2samp(p, q)
            rows.append({"feature": f, "familie": fam[f], "ks": d, "p": pv})
    ks = pd.DataFrame(rows)
    print("\n--- 2. Verschiebung Kalibrierung -> Zielepitope (KS, Rohwerte) ---")
    for k in ("AF3", "SEQ"):
        print(f"  {k}: Median KS {ks[ks.familie == k].ks.median():.3f}  "
              f"Max {ks[ks.familie == k].ks.max():.3f}")

    # ---------- 3./4. Modelle ----------
    Xa = np.column_stack([ps.rang_im_epitop(lab, f) for f in A])
    Xs = np.column_stack([ps.rang_im_epitop(lab, f) for f in S])

    def stack(maske, gew=None):
        pa = teil(Xa, y, ep, epis, maske, a.l2, gew)
        pb = teil(Xs, y, ep, epis, maske, a.l2, gew)
        return rang(pa, ep), rang(pb, ep)

    ra, rb = stack(hart)
    s0 = (ra + rb) / 2
    m0, b0, w0 = macro(s0, y, ep, epis, hart)

    print("\n--- 3. `ambiguous`: verwerfen, oder doch nutzen? ---")
    varianten = [("verwerfen (heute, E9)", hart, None),
                 ("als negativ", hart | amb_m, None),
                 ("negativ, Gewicht 0.5", hart | amb_m,
                  np.where(amb_m, 0.5, 1.0)),
                 ("negativ, Gewicht 0.25", hart | amb_m,
                  np.where(amb_m, 0.25, 1.0))]
    azeilen = []
    print(f"{'Variante':<28}{'Macro':>8}{'Boden':>8}")
    for name, mk, gw in varianten:
        xa, xb = stack(mk, gw)
        m, b, w = macro((xa + xb) / 2, y, ep, epis, hart)
        d = np.array([w[e] - w0[e] for e in epis])
        azeilen.append({"variante": name, "macro": m, "boden": b,
                        "delta": m - m0, "besser": int((d > 0).sum())})
        print(f"{name:<28}{m:>8.4f}{b:>8.3f}"
              + ("" if name.startswith("verwerfen")
                 else f"   Delta {d.mean():+.4f}  besser in {(d > 0).sum()}/{len(d)}"))
    amb_tab = pd.DataFrame(azeilen)

    print("\n--- 4a. Uneinigkeit der Teilmodelle als Fehleranzeiger ---")
    dis = np.abs(ra - rb)
    fehler = np.abs(s0 - y)
    r_, p_ = spearmanr(dis[hart], fehler[hart])
    print(f"Spearman(Uneinigkeit, Fehler) = {r_:+.3f}, p = {p_:.1e}")
    dtab = {}
    for e in epis:
        g = hart & (ep == e)
        med = np.median(dis[g])
        lo, hi = g & (dis < med), g & (dis >= med)
        dtab[e] = (float(roc_auc_score(y[lo], s0[lo])),
                   float(roc_auc_score(y[hi], s0[hi])))
        print(f"  {e:<11} einig {dtab[e][0]:.3f}   uneinig {dtab[e][1]:.3f}   "
              f"Differenz {dtab[e][0]-dtab[e][1]:+.3f}")

    print("\n--- 4b. Andere Kombinationsregel? ---")
    R = regeln(ra, rb)
    W, rzeilen = {}, []
    print(f"{'Regel':<26}{'Macro':>8}{'Boden':>8}")
    for n, s in R.items():
        m, b, w = macro(s, y, ep, epis, hart)
        W[n] = w
        rzeilen.append({"regel": n, "macro": m, "boden": b})
        print(f"{n:<26}{m:>8.4f}{b:>8.3f}"
              + ("" if n.startswith("Rangmittel") else
                 f"   Delta {np.mean([w[e]-w0[e] for e in epis]):+.4f}  "
                 f"besser in {sum(w[e] > w0[e] for e in epis)}/{len(epis)}"))
    reg = pd.DataFrame(rzeilen)
    sel = {}
    for e in epis:
        innen = [x for x in epis if x != e]
        best = max(R, key=lambda n: np.mean([W[n][i] for i in innen]))
        sel[e] = (best, W[best][e])
    print(f"\ngeschachtelte Regelwahl: Macro "
          f"{np.mean([v for _, v in sel.values()]):.4f}  "
          f"Boden {min(v for _, v in sel.values()):.3f}  "
          f"(heute {m0:.4f} / {b0:.3f})")

    if a.out_prefix:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".",
                    exist_ok=True)
        stab.to_csv(f"{a.out_prefix}_stabilitaet.csv", index=False)
        ks.to_csv(f"{a.out_prefix}_verschiebung.csv", index=False)
        amb_tab.to_csv(f"{a.out_prefix}_ambiguous.csv", index=False)
        reg.to_csv(f"{a.out_prefix}_regeln.csv", index=False)
        print(f"\nTabellen -> {a.out_prefix}_*.csv")
    if a.figure:
        figur(a.figure, stab, ks, amb_tab, reg, dtab, epis)
    return 0


if __name__ == "__main__":
    sys.exit(main())
