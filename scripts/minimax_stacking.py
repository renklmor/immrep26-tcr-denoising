#!/usr/bin/env python3
"""Minimax statt mittlerer Log-Loss — hebt epitopweises Gewichten den Boden?

Beide Teilmodelle werden bisher auf **mittlere** Log-Loss ueber alle
gelabelten Records gefittet. Ein Epitop, auf dem das Modell schlecht ist,
geht darin unter — es stellt nur ein Fuenftel der Records und wird nicht
anders behandelt als die anderen vier.

Hier stattdessen: die Trainingsepitope werden **iterativ invers zu ihrer
aktuellen LOEO-AUROC gewichtet**, sodass das jeweils schwaechste das
Fitting dominiert. Multiplikatives Gewichtsupdate (Hedge):

    w_j  <-  w_j * exp(eta * (mittel(auc) - auc_j))

ein paar Runden, dann mit diesen Gewichten endgueltig fitten.

Ein Einwand, der in die Arbeit gehoert
---------------------------------------
**Die Wettbewerbsmetrik ist der Mittelwert ueber die drei privaten Epitope,
nicht das Minimum.** Ein hoeherer Boden wird deshalb nicht direkt belohnt.
Das Argument fuer den Boden ist ein **Varianzargument** (E17): welches der
drei privaten Epitope schwach ausfaellt, wissen wir nicht, und ein Modell,
das auf einem Epitop einbricht, verliert ein Drittel der Wertung. Das ist
stichhaltig — aber es ist eine Absicherung gegen den ungluecklichen Fall,
keine Optimierung der Zielgroesse. Beides wird unten berichtet, und der
Mittelwert entscheidet nicht allein.

Geschachtelt heisst hier zweierlei
-----------------------------------
1. Die **Gewichte** werden ausschliesslich auf den vier Trainingsepitopen
   bestimmt, ueber eine innere LOEO. Das gewertete Epitop sieht sie nie.
2. Auch **eta** wird innen gewaehlt, und zwar nach dem inneren **Boden** —
   sonst waere die Hyperparameterwahl genau der Auswahl-Optimismus, den
   FEATUREWAHL Abschnitt 9 mit +0.029 beziffert hat.

Zum Vergleich laeuft die unkorrigierte Variante (festes eta) mit. Die
Differenz zwischen beiden **ist** der Auswahl-Optimismus und gehoert so
berichtet.

Aufruf:

    python3 scripts/minimax_stacking.py \\
        --records        <clusterdata>/immrep26_nettcrfold.csv \\
        --af3-confidence <data_derived>/af3_confidence.csv \\
        --seq-features   <data_derived>/seq_features.csv \\
        --tcrdist-features <data_derived>/tcrdist_features.csv \\
        --out-prefix docs/ergebnisse_minimax \\
        --figure     docs/figures/abb10_minimax.png
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import predict_stacking as ps  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")
ETA_GITTER = (0.0, 2.0, 4.0, 8.0, 16.0)


def fit_predict(X, y, tr, te, gew, C):
    """Logistische Regression mit Stichprobengewichten."""
    if len(set(y[tr])) < 2:
        return None
    m = LogisticRegression(C=C, max_iter=5000).fit(
        X[tr], y[tr], sample_weight=gew[tr])
    return m.predict_proba(X[te])[:, 1]


def gewichte(X, y, ep, train_eps, eta, runden, C):
    """Epitopgewichte, invers zur aktuellen inneren LOEO-AUROC.

    Nur auf `train_eps` — das aeussere Testepitop kommt hier nie vor.
    Rueckgabe (dict epitop -> gewicht, Verlauf der AUROC je Runde).
    """
    w = {e: 1.0 for e in train_eps}
    verlauf = []
    if eta <= 0 or len(train_eps) < 3:
        return w, verlauf
    for _ in range(runden):
        auc = {}
        for e in train_eps:
            tr = np.isin(ep, [x for x in train_eps if x != e])
            te = ep == e
            gew = np.array([w.get(x, 0.0) for x in ep], dtype=float)
            p = fit_predict(X, y, tr, te, gew, C)
            if p is None or len(set(y[te])) < 2:
                continue
            auc[e] = float(roc_auc_score(y[te], p))
        if len(auc) < 2:
            break
        verlauf.append(dict(auc))
        m = float(np.mean(list(auc.values())))
        for e in auc:
            w[e] = w[e] * float(np.exp(eta * (m - auc[e])))
        # Normieren, damit die Gesamtstaerke der Regularisierung (C) nicht
        # mitwandert — sonst vermischt sich Gewichtung mit Regularisierung.
        s = float(np.mean([w[e] for e in train_eps]))
        if s > 0:
            for e in train_eps:
                w[e] /= s
    return w, verlauf


def eine_runde(Xa, Xs, y, ep, epis, eta, runden, Ca, Cs):
    """Aeussere LOEO mit festem eta. Rueckgabe AUROC je Epitop + Gewichte."""
    werte, gew_log = {}, {}
    for e in epis:
        train_eps = [x for x in epis if x != e]
        tr = np.isin(ep, train_eps)
        te = ep == e
        if len(set(y[te])) < 2:
            continue
        wa, _ = gewichte(Xa, y, ep, train_eps, eta, runden, Ca)
        ws, _ = gewichte(Xs, y, ep, train_eps, eta, runden, Cs)
        ga = np.array([wa.get(x, 0.0) for x in ep], dtype=float)
        gs = np.array([ws.get(x, 0.0) for x in ep], dtype=float)
        pa = fit_predict(Xa, y, tr, te, ga, Ca)
        pbs = fit_predict(Xs, y, tr, te, gs, Cs)
        if pa is None or pbs is None:
            continue
        # Kombination wie im Einreichungsmodell: Raenge mitteln, nichts
        # Gelerntes muss uebertragen werden.
        r = (pd.Series(pa).rank(pct=True) + pd.Series(pbs).rank(pct=True)) / 2.0
        werte[e] = float(roc_auc_score(y[te], r.to_numpy()))
        gew_log[e] = {"af3": wa, "seq": ws}
    return werte, gew_log


def innerer_boden(Xa, Xs, y, ep, train_eps, eta, runden, Ca, Cs):
    """Boden einer inneren LOEO ueber die vier Trainingsepitope."""
    w, _ = eine_runde(Xa, Xs, y, ep, train_eps, eta, runden, Ca, Cs)
    if len(w) < 2:
        return -np.inf, np.nan
    return min(w.values()), float(np.mean(list(w.values())))


def geschachtelt(Xa, Xs, y, ep, epis, gitter, runden, Ca, Cs):
    """eta wird je Fold **innen** gewaehlt, nach dem inneren Boden."""
    werte, gewaehlt = {}, {}
    for e in epis:
        train_eps = [x for x in epis if x != e]
        bestes, bestwert = gitter[0], -np.inf
        for eta in gitter:
            b, _ = innerer_boden(Xa, Xs, y, ep, train_eps, eta, runden, Ca, Cs)
            if b > bestwert:
                bestwert, bestes = b, eta
        w, _ = eine_runde(Xa, Xs, y, ep, [e] + train_eps, bestes, runden, Ca, Cs)
        if e in w:
            werte[e] = w[e]
            gewaehlt[e] = bestes
    return werte, gewaehlt


def bericht(name, werte, epis):
    if not werte:
        print(f"{name:<44} —")
        return np.nan, np.nan
    macro = float(np.mean(list(werte.values())))
    boden = min(werte.values())
    je = "  ".join(f"{werte[e]:.3f}" if e in werte else "  -  " for e in epis)
    print(f"{name:<44} {macro:.4f}  {boden:.3f}   {je}")
    return macro, boden


def figur(pfad, tab, verlauf, gew, epis):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))

    # (a) Macro und Boden je eta
    t = tab[tab["variante"] == "festes eta"].sort_values("eta")
    ax[0, 0].plot(t["eta"], t["macro"], "o-", label="Macro (Wettbewerbsmetrik)")
    ax[0, 0].plot(t["eta"], t["boden"], "s-", label="Boden (schwaechstes Epitop)")
    g = tab[tab["variante"] == "geschachtelt"]
    if len(g):
        ax[0, 0].axhline(g["macro"].iloc[0], ls="--", color="C0", lw=1,
                         label=f"geschachtelt Macro {g['macro'].iloc[0]:.3f}")
        ax[0, 0].axhline(g["boden"].iloc[0], ls="--", color="C1", lw=1,
                         label=f"geschachtelt Boden {g['boden'].iloc[0]:.3f}")
    ax[0, 0].set_xlabel(r"$\eta$  (0 = heutiges Stacking)")
    ax[0, 0].set_ylabel("AUROC")
    ax[0, 0].set_title("(a) Hebt Minimax den Boden — und was kostet es?")
    ax[0, 0].legend(fontsize=8)
    ax[0, 0].grid(alpha=0.3)

    # (b) AUROC je Epitop, eta=0 gegen bestes eta
    je = verlauf
    b = je.pivot_table(index="epitope", columns="eta", values="auroc")
    sp = [c for c in b.columns]
    x = np.arange(len(b))
    h = 0.8 / max(1, len(sp))
    for k, c in enumerate(sp):
        ax[0, 1].bar(x + k * h, b[c], width=h, label=rf"$\eta$={c:g}")
    ax[0, 1].set_xticks(x + 0.4 - h / 2)
    ax[0, 1].set_xticklabels([e[:3] for e in b.index])
    ax[0, 1].set_ylim(0.6, 0.95)
    ax[0, 1].set_ylabel("AUROC")
    ax[0, 1].set_title("(b) Wo der Boden steigt, und auf wessen Kosten")
    ax[0, 1].legend(fontsize=7, ncol=2)

    # (c) Gewichtsverlauf: welches Epitop zieht das Fitting an sich
    if len(gew):
        p = gew.pivot_table(index="train_epitop", columns="teilmodell",
                            values="gewicht", aggfunc="mean")
        p.plot.barh(ax=ax[1, 0])
        ax[1, 0].axvline(1.0, color="black", lw=1.0)
        ax[1, 0].set_xlabel("mittleres Gewicht (1.0 = gleichbehandelt)")
        ax[1, 0].set_title("(c) Welches Epitop dominiert das Fitting")
        ax[1, 0].set_ylabel("")

    # (d) Macro gegen Boden — der Tausch, um den es geht
    for v, mark in (("festes eta", "o"), ("geschachtelt", "*")):
        s = tab[tab["variante"] == v]
        ax[1, 1].scatter(s["macro"], s["boden"], marker=mark,
                         s=140 if v == "geschachtelt" else 60, label=v)
        for _, r in s.iterrows():
            ax[1, 1].annotate(f"{r['eta']:g}" if r["variante"] == "festes eta"
                              else "nested",
                              (r["macro"], r["boden"]), fontsize=7,
                              xytext=(4, 4), textcoords="offset points")
    ax[1, 1].set_xlabel("Macro-AUROC (das, was gewertet wird)")
    ax[1, 1].set_ylabel("Boden")
    ax[1, 1].set_title("(d) Der Tausch: Mittelwert gegen Boden")
    ax[1, 1].legend(fontsize=8)
    ax[1, 1].grid(alpha=0.3)

    fig.suptitle("Minimax ueber Epitope statt mittlerer Log-Loss", fontsize=12)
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
    ap.add_argument("--l2-af3", type=float, default=0.1)
    ap.add_argument("--l2-seq", type=float, default=0.1)
    ap.add_argument("--runden", type=int, default=3,
                    help="Gewichtsupdates je Fold (Default: %(default)s)")
    a = ap.parse_args(argv)

    rec = pd.read_csv(a.records).rename(columns={"name": "record_id",
                                                 "epitope_aa": "epitope"})
    af3 = pd.read_csv(a.af3_confidence).drop(columns=["epitope"], errors="ignore")
    seq = pd.read_csv(a.seq_features).drop(columns=["epitope"], errors="ignore")
    df = rec[["record_id", "epitope", "pos", "neg"]].merge(
        af3, on="record_id").merge(seq, on="record_id")
    af3_feats = [c for c in af3.columns if c != "record_id"]
    seq_feats = [c for c in seq.columns if c != "record_id"]
    if a.tcrdist_features:
        td = pd.read_csv(a.tcrdist_features).drop(columns=["epitope_aa", "epitope"],
                                                  errors="ignore")
        df = df.merge(td, on="record_id")
        seq_feats += [c for c in td.columns if c != "record_id"]
    df = df[df.epitope.isin(KALIB)].reset_index(drop=True)
    df = df[(df.pos == 1) | (df.neg == 1)].reset_index(drop=True)

    fehlend = [f for f in af3_feats + seq_feats if f not in ps.DIRECTION]
    if fehlend:
        sys.exit(f"Ohne bekannte Richtung, Abbruch: {fehlend}")

    y = (df.pos == 1).to_numpy(dtype=float)
    ep = df.epitope.to_numpy()
    epis = [e for e in KALIB if e in set(ep)]
    Xa = np.column_stack([ps.rang_im_epitop(df, f) for f in af3_feats])
    Xs = np.column_stack([ps.rang_im_epitop(df, f) for f in seq_feats])
    print(f"{len(df)} gelabelte Records, {len(epis)} Epitope, "
          f"{len(af3_feats)} AF3- und {len(seq_feats)} Sequenzfeatures")
    print(f"Gewichtsrunden je Fold: {a.runden}\n")
    print(f"{'Variante':<44} {'Macro':>6}  {'Boden':>5}   "
          f"{'  '.join(e[:3] for e in epis)}")

    zeilen, je_eta, gewzeilen = [], [], []
    for eta in ETA_GITTER:
        w, gl = eine_runde(Xa, Xs, y, ep, epis, eta, a.runden, a.l2_af3, a.l2_seq)
        name = ("Stacking, mittlere Log-Loss (heute)" if eta == 0
                else f"Minimax, eta = {eta:g}")
        m, b = bericht(name, w, epis)
        zeilen.append({"variante": "festes eta", "eta": eta,
                       "macro": m, "boden": b, **{f"auroc_{e}": w.get(e, np.nan)
                                                  for e in epis}})
        for e in epis:
            if e in w:
                je_eta.append({"epitope": e, "eta": eta, "auroc": w[e]})
        if eta in (4.0, 8.0):
            for e_out, d in gl.items():
                for tm, ws in d.items():
                    for e_tr, v in ws.items():
                        gewzeilen.append({"eta": eta, "ausgelassen": e_out,
                                          "teilmodell": tm,
                                          "train_epitop": e_tr, "gewicht": v})

    print()
    w, gewaehlt = geschachtelt(Xa, Xs, y, ep, epis, ETA_GITTER, a.runden,
                               a.l2_af3, a.l2_seq)
    m_n, b_n = bericht("Minimax, eta geschachtelt gewaehlt", w, epis)
    zeilen.append({"variante": "geschachtelt", "eta": np.nan,
                   "macro": m_n, "boden": b_n,
                   **{f"auroc_{e}": w.get(e, np.nan) for e in epis}})
    teile = [f"{e[:3]}={gewaehlt[e]:g}" if e in gewaehlt else f"{e[:3]}=-"
             for e in epis]
    print(f"   gewaehltes eta je Fold: {', '.join(teile)}")

    tab = pd.DataFrame(zeilen)
    basis = tab[(tab.variante == "festes eta") & (tab.eta == 0.0)].iloc[0]
    bestes = tab[tab.variante == "festes eta"].sort_values("boden").iloc[-1]

    print("\n" + "=" * 78)
    print(f"{'':<34}{'Macro':>8}{'Boden':>8}")
    print(f"{'heutiges Stacking (eta = 0)':<34}"
          f"{basis['macro']:>8.4f}{basis['boden']:>8.3f}")
    print(f"{'bestes festes eta (optimistisch)':<34}"
          f"{bestes['macro']:>8.4f}{bestes['boden']:>8.3f}   "
          f"eta = {bestes['eta']:g}")
    print(f"{'geschachtelt (ehrlich)':<34}{m_n:>8.4f}{b_n:>8.3f}")
    print(f"\nAuswahl-Optimismus im Boden: "
          f"{bestes['boden'] - b_n:+.4f}  (Differenz der beiden Zeilen darueber)")

    # Gepaarte Differenzen auf Epitopebene — n = 5, die richtige Einheit
    # (K12, zurueckgenommener Befund 2).
    w0 = {e: basis[f"auroc_{e}"] for e in epis if basis[f"auroc_{e}"] == basis[f"auroc_{e}"]}
    gem = sorted(set(w0) & set(w))
    if len(gem) >= 3:
        d = np.array([w[e] - w0[e] for e in gem])
        print(f"\ngeschachtelt minus heute, je Epitop: "
              f"Delta {d.mean():+.4f}  SE {d.std(ddof=1)/np.sqrt(len(d)):.4f}  "
              f"besser in {(d > 0).sum()}/{len(d)}")
        for e in gem:
            print(f"   {e:<11} {w0[e]:.3f} -> {w[e]:.3f}  ({w[e]-w0[e]:+.3f})")
    print("\nZur Lesart: die Wettbewerbsmetrik ist das **Macro** ueber drei\n"
          "private Epitope. Ein hoeherer Boden ist eine Absicherung gegen den\n"
          "Fall, dass eines davon schwach ausfaellt — kein direkter Gewinn.")
    print("=" * 78)

    if a.out_prefix:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".",
                    exist_ok=True)
        tab.to_csv(f"{a.out_prefix}.csv", index=False)
        pd.DataFrame(gewzeilen).to_csv(f"{a.out_prefix}_gewichte.csv", index=False)
        print(f"\nTabellen -> {a.out_prefix}{{,_gewichte}}.csv")
    if a.figure:
        figur(a.figure, tab, pd.DataFrame(je_eta), pd.DataFrame(gewzeilen), epis)
    return 0


if __name__ == "__main__":
    sys.exit(main())
