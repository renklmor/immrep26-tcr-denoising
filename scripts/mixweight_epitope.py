#!/usr/bin/env python3
"""Ist das Mischungsverhaeltnis AF3 : Sequenz aus Epitop-Eigenschaften vorhersagbar?

Das Einreichungsmodell mittelt die Raenge der beiden Teilmodelle **fest zur
Haelfte**. Die Frage hier: gaebe es pro Epitop ein besseres Gewicht, und
laesst es sich aus labelfreien Eigenschaften des Epitops vorhersagen?

Dass es *ein* besseres Gewicht gibt, ist sicher — im Rueckblick laesst sich
immer eines finden. Die Frage ist allein, ob es **uebertraegt**.

Die harte Regel dieses Experiments
-----------------------------------
**Maximal EIN Praediktor und eine monotone Ein-Parameter-Form.** Bei fuenf
Epitopen ist alles darueber Kurvenanpassung. Gewaehlt ist

    w(z) = sigmoid(a * z),   z = standardisierter Praediktor

Genau ein Parameter `a`, und die Form **enthaelt das feste Mittel als
Spezialfall** (a = 0 ergibt w = 0.5 fuer jedes Epitop). Das ist die
sauberste Konstruktion, die es hier gibt: das Nullmodell ist nicht ein
anderes Modell, sondern ein Punkt im selben Parameterraum.

**Gewertet wird geschachtelt ueber die ganze Kette** — auch die **Wahl des
Praediktors** faellt nur auf den vier Trainingsepitopen. Sonst misst man
den Auswahl-Optimismus mit, der in dieser Arbeit zweimal beziffert ist:
+0.029 bei der Vorwaertsauswahl (FEATUREWAHL 9), +0.014 beim Minimax
(Abschnitt 19).

**Vorab festgelegte Huerde: der geschachtelte Macro-AUROC muss mindestens
0.02 ueber dem festen Mittel liegen.** Darunter wird verworfen und das
feste Mittel behalten.

Praediktoren, alle labelfrei
-----------------------------
    shannon_vpair    Shannon-Diversitaet der TRAV|TRBV-Paare
    n_records        Recordzahl des Epitops
    pep_len          Peptidlaenge
    hla_a0201        HLA-Allel als Indikator (A*02:01 ja/nein)
    dist_mean/median unsere eigene Sequenzdistanz zum naechsten Nachbarn
    minpae_mean      mittlere min-PAE
    minpae_sd        Streuung der min-PAE
    minpae_iqr       robuste Streuung derselben

`nndist` der Organisatoren laeuft als **Vergleich** mit, nicht als
Kandidat: seine Referenzmenge ist unbekannt (ENTSCHEIDUNGEN.md, offene Frage 2),
und als Groesse, die das Mischungsverhaeltnis steuert, koennte sie
Labelinformation einschleusen. Unsere eigene Distanz ist labelfrei und
damit der zulaessige Weg.

Aufruf:

    python3 scripts/mixweight_epitope.py \\
        --records        <clusterdata>/immrep26_nettcrfold.csv \\
        --af3-confidence <data_derived>/af3_confidence.csv \\
        --seq-features   <data_derived>/seq_features.csv \\
        --tcrdist-features <data_derived>/tcrdist_features.csv \\
        --testset        <.../test.csv> \\
        --out-prefix docs/ergebnisse_mixweight \\
        --figure     docs/figures/abb11_mixweight.png
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import predict_stacking as ps  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")
W_GITTER = np.linspace(0.0, 1.0, 101)
HUERDE = 0.02          # vorab festgelegt
KANDIDATEN = ("shannon_vpair", "n_records", "pep_len", "hla_a0201",
              "dist_mean", "dist_median", "minpae_mean", "minpae_sd",
              "minpae_iqr")


def teilvorhersagen(Xa, Xs, y, ep, epis, Ca, Cs):
    """LOEO-Vorhersagen beider Teilmodelle. Kein Epitop sieht sich selbst."""
    pa = np.full(len(y), np.nan)
    pb = np.full(len(y), np.nan)
    for e in epis:
        tr, te = ep != e, ep == e
        if len(set(y[tr])) < 2:
            continue
        pa[te] = LogisticRegression(C=Ca, max_iter=5000).fit(
            Xa[tr], y[tr]).predict_proba(Xa[te])[:, 1]
        pb[te] = LogisticRegression(C=Cs, max_iter=5000).fit(
            Xs[tr], y[tr]).predict_proba(Xs[te])[:, 1]
    return pa, pb


def auroc_bei_w(df, e, w):
    g = df[df.epitope == e]
    s = w * g.r_af3 + (1.0 - w) * g.r_seq
    return float(roc_auc_score(g.label, s))


def bestes_w(df, e):
    """Im Rueckblick optimales Gewicht. Mitte des Plateaus, nicht sein Rand.

    Der AUROC ist stueckweise konstant in w; `argmax` greift sonst den
    ersten Gitterpunkt des Plateaus und erzeugt eine Scheinstruktur allein
    aus der Gitterrichtung.
    """
    v = np.array([auroc_bei_w(df, e, w) for w in W_GITTER])
    beste = np.flatnonzero(v >= v.max() - 1e-12)
    return float(np.median(W_GITTER[beste])), float(v.max())


def fit_a(z, w, gitter=np.linspace(-6.0, 6.0, 601)):
    """Ein Parameter, kleinste Quadrate auf dem Gitter. a = 0 ist das Mittel.

    Gittersuche statt Optimierer: ein Parameter, 601 Auswertungen, und das
    Ergebnis haengt nicht an einem Startwert.
    """
    z = np.atleast_1d(np.asarray(z, dtype=float))
    w = np.atleast_1d(np.asarray(w, dtype=float))
    rest = (1.0 / (1.0 + np.exp(-np.outer(gitter, z))) - w) ** 2
    return float(gitter[int(rest.sum(axis=1).argmin())])


def epitop_merkmale(df, ids, testset, dist_spalte, minpae_spalte):
    """Labelfreie Beschreibung je Epitop. Nutzt **alle** Records, auch
    ungelabelte — zur Testzeit liegen die Testsequenzen vor."""
    t = pd.read_csv(testset).rename(columns={"tcr_id": "record_id",
                                             "TRAV_IMGT": "TRAV",
                                             "TRBV_IMGT": "TRBV"})
    t = t[["record_id", "TRAV", "TRBV", "epitope_aa", "hla_long"]].rename(
        columns={"epitope_aa": "epitope"})
    m = []
    for e, g in t.groupby("epitope"):
        paare = (g.TRAV.fillna("?").astype(str) + "|"
                 + g.TRBV.fillna("?").astype(str))
        p = paare.value_counts(normalize=True).to_numpy()
        shannon = float(-(p * np.log(p)).sum())
        sub = df[df.epitope == e]
        d = pd.to_numeric(sub.get(dist_spalte), errors="coerce").dropna() \
            if dist_spalte in sub else pd.Series(dtype=float)
        mp = pd.to_numeric(sub.get(minpae_spalte), errors="coerce").dropna() \
            if minpae_spalte in sub else pd.Series(dtype=float)
        hla = str(g.hla_long.mode().iloc[0]) if len(g.hla_long.dropna()) else "?"
        m.append({"epitope": e, "shannon_vpair": shannon,
                  "n_records": float(len(g)), "pep_len": float(len(e)),
                  "hla": hla, "hla_a0201": 1.0 if "02:01" in hla else 0.0,
                  "dist_mean": float(d.mean()) if len(d) else np.nan,
                  "dist_median": float(d.median()) if len(d) else np.nan,
                  "minpae_mean": float(mp.mean()) if len(mp) else np.nan,
                  "minpae_sd": float(mp.std(ddof=1)) if len(mp) > 1 else np.nan,
                  "minpae_iqr": float(mp.quantile(.75) - mp.quantile(.25))
                  if len(mp) else np.nan})
    return pd.DataFrame(m).set_index("epitope")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True)
    ap.add_argument("--af3-confidence", required=True)
    ap.add_argument("--seq-features", required=True)
    ap.add_argument("--tcrdist-features", default=None)
    ap.add_argument("--testset", required=True)
    ap.add_argument("--tcrdist-predictions", default=None,
                    help="tcrdist_predictions.csv — nur als Vergleich, nicht "
                         "als Kandidat (siehe Modulkopf)")
    ap.add_argument("--out-prefix", default=None)
    ap.add_argument("--figure", default=None)
    ap.add_argument("--l2-af3", type=float, default=0.1)
    ap.add_argument("--l2-seq", type=float, default=0.1)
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
        td = pd.read_csv(a.tcrdist_features).drop(
            columns=["epitope_aa", "epitope"], errors="ignore")
        df = df.merge(td, on="record_id")
        seq_feats += [c for c in td.columns if c != "record_id"]
    fehlend = [f for f in af3_feats + seq_feats if f not in ps.DIRECTION]
    if fehlend:
        sys.exit(f"Ohne bekannte Richtung, Abbruch: {fehlend}")

    alle = df[df.epitope.isin(KALIB)].reset_index(drop=True)
    lab = alle[(alle.pos == 1) | (alle.neg == 1)].reset_index(drop=True)
    y = (lab.pos == 1).to_numpy(dtype=float)
    ep = lab.epitope.to_numpy()
    epis = [e for e in KALIB if e in set(ep)]
    Xa = np.column_stack([ps.rang_im_epitop(lab, f) for f in af3_feats])
    Xs = np.column_stack([ps.rang_im_epitop(lab, f) for f in seq_feats])
    print(f"{len(lab)} gelabelte Records, {len(epis)} Epitope")

    pa, pb = teilvorhersagen(Xa, Xs, y, ep, epis, a.l2_af3, a.l2_seq)
    lab = lab.assign(label=y, p_af3=pa, p_seq=pb)
    lab["r_af3"] = lab.groupby("epitope")["p_af3"].rank(pct=True)
    lab["r_seq"] = lab.groupby("epitope")["p_seq"].rank(pct=True)

    # ---------- 1. Rueckblickend optimale Gewichte ----------
    w_opt, auc_opt, auc_fest = {}, {}, {}
    for e in epis:
        w_opt[e], auc_opt[e] = bestes_w(lab, e)
        auc_fest[e] = auroc_bei_w(lab, e, 0.5)
    fest = float(np.mean(list(auc_fest.values())))
    orakel = float(np.mean(list(auc_opt.values())))
    print(f"\n--- 1. Rueckblickend optimales Gewicht je Epitop ---")
    print(f"{'Epitop':<12}{'w*':>6}{'AUROC bei w*':>14}{'bei w=0.5':>12}{'Gewinn':>9}")
    for e in epis:
        print(f"{e:<12}{w_opt[e]:>6.2f}{auc_opt[e]:>14.4f}"
              f"{auc_fest[e]:>12.4f}{auc_opt[e]-auc_fest[e]:>+9.4f}")
    print(f"{'Macro':<12}{'':>6}{orakel:>14.4f}{fest:>12.4f}{orakel-fest:>+9.4f}")
    print(f"\nDas Orakel ist die **Obergrenze**: mehr als {orakel-fest:+.4f} ist\n"
          f"mit epitopweisem Gewichten ueberhaupt nicht zu holen, selbst mit\n"
          f"perfekter Vorhersage von w.")
    if orakel - fest < HUERDE:
        print(f"\nSchon die Obergrenze liegt unter der Huerde {HUERDE}. "
              f"Alles Weitere\nist damit entschieden — es wird trotzdem "
              f"gerechnet, fuer die Arbeit.")

    # ---------- 2. Merkmale und Monotonie ----------
    dist_sp = next((c for c in ("td_nearest_distance", "nn1_tcr", "knn10_tcr")
                    if c in alle.columns), "td_nearest_distance")
    minpae_sp = next((c for c in ("minpae_x", "minpae_paper", "cppae_beta")
                      if c in alle.columns), "minpae_x")
    print(f"\nDistanzspalte: {dist_sp}   min-PAE-Spalte: {minpae_sp}")
    mk = epitop_merkmale(alle, None, a.testset, dist_sp, minpae_sp)
    mk = mk.loc[[e for e in epis if e in mk.index]]
    mk["w_opt"] = [w_opt[e] for e in mk.index]

    if a.tcrdist_predictions:
        tp = pd.read_csv(a.tcrdist_predictions)
        idc = next((c for c in ("tcr_id", "record_id") if c in tp.columns), None)
        if idc and "nndist" in tp.columns:
            j = alle[["record_id", "epitope"]].merge(
                tp.rename(columns={idc: "record_id"})[["record_id", "nndist"]],
                on="record_id", how="left")
            g = j.groupby("epitope")["nndist"]
            mk["nndist_mean"] = g.mean().reindex(mk.index)
            mk["nndist_median"] = g.median().reindex(mk.index)

    print("\n--- 2. Epitop-Eigenschaften, alle labelfrei ---")
    zeig = ["w_opt", "shannon_vpair", "n_records", "pep_len", "hla_a0201",
            "dist_mean", "dist_median", "minpae_mean", "minpae_sd", "minpae_iqr"]
    zeig += [c for c in mk.columns if c.startswith("nndist_")]
    print(mk[zeig].to_string(float_format=lambda v: f"{v: .3f}"))

    print("\n--- Monotonie gegen w* (Spearman, n = 5) ---")
    mono = []
    for c in [x for x in zeig if x != "w_opt"]:
        v = mk[c].to_numpy(dtype=float)
        if np.all(np.isnan(v)) or len(set(v[~np.isnan(v)])) < 2:
            continue
        r, p = spearmanr(v, mk["w_opt"].to_numpy(dtype=float))
        mono.append({"merkmal": c, "rho": r, "p": p,
                     "kandidat": c in KANDIDATEN})
    mono = pd.DataFrame(mono).sort_values("rho", key=np.abs, ascending=False)
    print(mono.to_string(index=False, float_format=lambda v: f"{v: .3f}"))
    print("\nBei n = 5 ist |rho| = 0.9 noch p = 0.037 und |rho| = 1.0 "
          "p = 0.017.\nEin hoher Wert hier ist also kein Beleg, sondern der "
          "Anlass fuer Punkt 3.")

    # ---------- 3. Geschachtelt: Praediktorwahl UND a nur innen ----------
    print("\n--- 3. Geschachtelt, Praediktorwahl eingeschlossen ---")
    kand = [c for c in KANDIDATEN if c in mk.columns
            and mk[c].notna().all() and mk[c].nunique() > 1]
    werte, gewaehlt = {}, {}
    for e in epis:
        innen = [x for x in epis if x != e]
        bestes, bestwert = None, -np.inf
        for c in kand:
            z_in = mk.loc[innen, c].to_numpy(dtype=float)
            mu, sd = z_in.mean(), z_in.std(ddof=0)
            if sd < 1e-12:
                continue
            zs = (z_in - mu) / sd
            w_in = mk.loc[innen, "w_opt"].to_numpy(dtype=float)
            aa = fit_a(zs, w_in)
            # Innere Guete: LOEO **innerhalb** der vier, damit die
            # Praediktorwahl nicht am eigenen Fit gemessen wird.
            gut = []
            for f in innen:
                rest = [x for x in innen if x != f]
                zr = (mk.loc[rest, c].to_numpy(dtype=float) - mu) / sd
                a_r = fit_a(zr, mk.loc[rest, "w_opt"].to_numpy(dtype=float))
                zf = (float(mk.loc[f, c]) - mu) / sd
                gut.append(auroc_bei_w(lab, f, 1.0 / (1.0 + math.exp(-a_r * zf))))
            s = float(np.mean(gut))
            if s > bestwert:
                bestwert, bestes = s, (c, mu, sd, aa)
        if bestes is None:
            continue
        c, mu, sd, aa = bestes
        zf = (float(mk.loc[e, c]) - mu) / sd
        w_e = 1.0 / (1.0 + math.exp(-aa * zf))
        werte[e] = auroc_bei_w(lab, e, w_e)
        gewaehlt[e] = (c, aa, w_e)

    nested = float(np.mean(list(werte.values()))) if werte else np.nan
    print(f"{'Epitop':<12}{'Praediktor':<16}{'a':>7}{'w vorhergesagt':>16}"
          f"{'w*':>7}{'AUROC':>9}{'bei 0.5':>9}")
    for e in epis:
        if e not in gewaehlt:
            continue
        c, aa, w_e = gewaehlt[e]
        print(f"{e:<12}{c:<16}{aa:>7.2f}{w_e:>16.2f}{w_opt[e]:>7.2f}"
              f"{werte[e]:>9.4f}{auc_fest[e]:>9.4f}")

    d = np.array([werte[e] - auc_fest[e] for e in werte])
    print(f"\n{'festes Mittel w = 0.5':<34}{fest:>8.4f}")
    print(f"{'geschachtelt vorhergesagt':<34}{nested:>8.4f}")
    print(f"{'Orakel (Obergrenze)':<34}{orakel:>8.4f}")
    print(f"\nDelta geschachtelt - fest: {nested - fest:+.4f}  "
          f"SE {d.std(ddof=1)/np.sqrt(len(d)):.4f}  "
          f"besser in {(d > 0).sum()}/{len(d)}")

    print("\n" + "=" * 74)
    if nested - fest >= HUERDE:
        print(f"VERDIKT: Huerde {HUERDE} genommen ({nested - fest:+.4f}). "
              "Vorhergesagtes Gewicht\nuebernehmen.")
    else:
        print(f"VERDIKT: Huerde {HUERDE} NICHT genommen ({nested - fest:+.4f}).\n"
              "**Verworfen, das feste Mittel w = 0.5 bleibt.**")
    print("=" * 74)

    if a.out_prefix:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".",
                    exist_ok=True)
        mk.to_csv(f"{a.out_prefix}_merkmale.csv")
        mono.to_csv(f"{a.out_prefix}_monotonie.csv", index=False)
        pd.DataFrame([{"modell": "festes Mittel 0.5", "macro": fest},
                      {"modell": "geschachtelt", "macro": nested},
                      {"modell": "Orakel", "macro": orakel}]).to_csv(
            f"{a.out_prefix}.csv", index=False)
        print(f"\nTabellen -> {a.out_prefix}{{,_merkmale,_monotonie}}.csv")

    if a.figure:
        figur(a.figure, lab, mk, mono, epis, w_opt, auc_fest, auc_opt,
              werte, fest, nested, orakel)
    return 0


def figur(pfad, lab, mk, mono, epis, w_opt, auc_fest, auc_opt, werte,
          fest, nested, orakel):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))

    # (a) AUROC gegen w, je Epitop — wie flach ist das Optimum?
    for e in epis:
        v = [auroc_bei_w(lab, e, w) for w in W_GITTER]
        ax[0, 0].plot(W_GITTER, v, label=f"{e[:3]}  w*={w_opt[e]:.2f}")
    ax[0, 0].axvline(0.5, color="black", ls="--", lw=1.2)
    ax[0, 0].set_xlabel("w  (1 = nur AF3, 0 = nur Sequenz)")
    ax[0, 0].set_ylabel("AUROC")
    ax[0, 0].set_title("(a) Wie viel haengt ueberhaupt am Gewicht?")
    ax[0, 0].legend(fontsize=8)
    ax[0, 0].grid(alpha=0.3)

    # (b) Monotonie der Kandidaten
    m = mono.sort_values("rho")
    farben = ["#1565c0" if k else "#9e9e9e" for k in m["kandidat"]]
    ax[0, 1].barh(m["merkmal"], m["rho"], color=farben)
    ax[0, 1].axvline(0.0, color="black", lw=1.0)
    ax[0, 1].set_xlim(-1.05, 1.05)
    ax[0, 1].set_xlabel(r"Spearman $\rho$ gegen $w^*$   (n = 5)")
    ax[0, 1].set_title("(b) Laeuft w* monoton gegen eine Groesse?\n"
                       "grau = kein Kandidat (nndist)")
    ax[0, 1].tick_params(labelsize=8)

    # (c) bester Kandidat gegen w*
    best = mono[mono["kandidat"]].iloc[0]["merkmal"] if (mono["kandidat"]).any() \
        else mono.iloc[0]["merkmal"]
    ax[1, 0].scatter(mk[best], mk["w_opt"], s=70)
    for e in mk.index:
        ax[1, 0].annotate(e[:3], (mk.loc[e, best], mk.loc[e, "w_opt"]),
                          xytext=(5, 4), textcoords="offset points", fontsize=9)
    ax[1, 0].axhline(0.5, color="black", ls="--", lw=1.0)
    ax[1, 0].set_xlabel(best)
    ax[1, 0].set_ylabel(r"$w^*$ (rueckblickend optimal)")
    ax[1, 0].set_title(f"(c) Der staerkste Kandidat — fuenf Punkte")
    ax[1, 0].grid(alpha=0.3)

    # (d) die drei Niveaus
    namen = ["festes Mittel\nw = 0.5", "geschachtelt\nvorhergesagt",
             "Orakel\n(Obergrenze)"]
    vals = [fest, nested, orakel]
    b = ax[1, 1].bar(namen, vals, color=["#1565c0", "#ef6c00", "#9e9e9e"])
    ax[1, 1].bar_label(b, fmt="%.4f")
    ax[1, 1].axhline(fest + HUERDE, color="red", ls="--", lw=1.2,
                     label=f"Huerde  fest + {HUERDE}")
    ax[1, 1].set_ylim(min(vals) - 0.01, max(vals + [fest + HUERDE]) + 0.008)
    ax[1, 1].set_ylabel("Macro-AUROC")
    ax[1, 1].set_title("(d) Vorab gesetzte Huerde genommen?")
    ax[1, 1].legend(fontsize=8)

    fig.suptitle("Mischungsverhaeltnis AF3 : Sequenz aus Epitop-Eigenschaften?",
                 fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(pfad)) or ".", exist_ok=True)
    fig.savefig(pfad, dpi=150)
    print(f"\nFigur -> {pfad}")


if __name__ == "__main__":
    sys.exit(main())
