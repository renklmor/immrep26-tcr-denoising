#!/usr/bin/env python3
"""Lohnt das Geometrie-Teilmodell? — die Entscheidung steht vorab fest.

Laeuft **lokal** auf der CSV, die `af3_geometry.py` auf dem Cluster
geschrieben hat (ein paar hundert KB). Kein Clusterjob, keine Koordinaten.

Das Kriterium, vor Sichtung der Zahlen festgelegt
-------------------------------------------------
Geometrie und Konfidenz stammen aus demselben Netz und derselben Pose. Die
Frage ist deshalb nicht „rankt Geometrie gut?", sondern **„sagt sie etwas
anderes?"**. AF3-Konfidenzen sind als Familie ausgereizt: 19 Features so gut
wie das beste einzelne (FEATUREWAHL 9), und die Publikation findet dasselbe
(*„other AlphaFold3 confidence scores show approximately equal
performance"*, Figure S4B). Ein weiteres Mass im selben Band bringt nichts.

    |Spearman| zu `minpae_paper` **unter 0.3**  -> neue Information, das
        Teilmodell lohnt, auch wenn das Feature allein schwach rankt
    darueber -> Umschreibung der Konfidenz, verworfen

Dazu, weil Korrelation im Rumpf der Verteilung die falsche Linse ist: der
**Jaccard im obersten Zehntel**. Das ist dieselbe Auswertung wie in K8 und
`komplementaritaet.py` — dort lag der Spearman bei +0.47 bis +0.60, der
Jaccard im Top-Dezil aber bei 0.00 bis 0.38. Global korreliert, am
bewertungsrelevanten Ende disjunkt. Ein Feature mit |rho| = 0.4 und
Jaccard 0.05 ist deshalb **nicht** verworfen, sondern ein Fall fuer die
Diskussion; das Urteil steht dann hier und wird begruendet.

Was berichtet wird
------------------
  1. |Spearman| je Geometriefeature gegen `minpae_paper`, mit dem 0.3-Strich
  2. Jaccard im obersten Zehntel, je Epitop und gemittelt
  3. jedes Feature einzeln als Ranker, LOEO, Macro-AUROC und Boden
  4. Geometrie allein als Teilmodell, und als Ergaenzung des AF3-Teilmodells
  5. Figuren nach docs/figures/

Aufruf:

    python3 scripts/geometry_report.py \\
        --geometry <clusterdata>/geometry.csv \\
        --records  <clusterdata>/immrep26_nettcrfold.csv \\
        --out-prefix docs/ergebnisse_geometrie \\
        --figure docs/figures/abb9_geometrie.png
"""
from __future__ import annotations

import argparse
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import af3_geometry as ag  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")

# Schwelle fuer „neue Information". Vorab festgelegt, siehe Modulkopf.
RHO_SCHWELLE = 0.30


def rangnorm(df, spalten, richtung):
    """Prozentrang im Epitop; Richtung dreht, grosser Rang = eher validierend."""
    X = pd.DataFrame(index=df.index)
    for c in spalten:
        r = df.groupby("epitope")[c].rank(pct=True)
        if richtung.get(c) == "lower_better":
            r = 1.0 - r
        X[c] = r.fillna(0.5)
    return X


def loeo(df, spalten, richtung, epitope, C=0.1):
    """Macro-AUROC und Wert je Epitop. Trainiert nie auf dem Zielepitop."""
    X = rangnorm(df, spalten, richtung).to_numpy()
    y = df["label"].to_numpy()
    ep = df["epitope"].to_numpy()
    werte = {}
    for e in epitope:
        tr, te = ep != e, ep == e
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            continue
        m = LogisticRegression(C=C, max_iter=5000).fit(X[tr], y[tr])
        werte[e] = float(roc_auc_score(y[te], m.predict_proba(X[te])[:, 1]))
    macro = float(np.mean(list(werte.values()))) if werte else float("nan")
    return macro, werte


def einzelranker(df, spalte, richtung, epitope):
    """Das Feature allein als Rangliste — ohne Modell, ohne Training."""
    werte = {}
    for e in epitope:
        g = df[df["epitope"] == e]
        v = g[spalte].to_numpy(dtype=float)
        y = g["label"].to_numpy()
        ok = ~np.isnan(v)
        if ok.sum() < 20 or len(set(y[ok])) < 2 or len(set(v[ok])) < 2:
            continue
        s = -v[ok] if richtung.get(spalte) == "lower_better" else v[ok]
        werte[e] = float(roc_auc_score(y[ok], s))
    macro = float(np.mean(list(werte.values()))) if werte else float("nan")
    return macro, werte


def jaccard_top(df, a, b, richtung, anteil=0.1):
    """Ueberlappung der obersten `anteil` beider Ranglisten, je Epitop."""
    out = {}
    for e, g in df.groupby("epitope"):
        sub = g[[a, b]].dropna()
        k = int(round(len(sub) * anteil))
        if k < 3:
            continue
        mengen = []
        for c in (a, b):
            s = sub[c] * (-1.0 if richtung.get(c) == "lower_better" else 1.0)
            mengen.append(set(s.nlargest(k).index))
        ver = mengen[0] | mengen[1]
        out[e] = len(mengen[0] & mengen[1]) / len(ver) if ver else float("nan")
    return out


def bericht(name, macro, werte):
    boden = min(werte.values()) if werte else float("nan")
    je = "  ".join(f"{e[:3]} {werte[e]:.3f}" for e in sorted(werte))
    print(f"{name:<44} Macro {macro:.4f}  Boden {boden:.3f}   {je}")
    return boden


def figur(pfad, korr, einzeln, df, best, richtung):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))

    # (a) |rho| gegen minpae_paper, mit der vorab gesetzten Schwelle
    k = korr.sort_values("rho_abs")
    farben = ["#2e7d32" if v < RHO_SCHWELLE else "#c62828" for v in k["rho_abs"]]
    ax[0, 0].barh(k["feature"], k["rho_abs"], color=farben)
    ax[0, 0].axvline(RHO_SCHWELLE, color="black", ls="--", lw=1.2)
    ax[0, 0].set_xlabel(r"$|\rho_{Spearman}|$ gegen minpae_paper")
    ax[0, 0].set_title("(a) Neue Information?  gruen = unter 0.3 (vorab gesetzt)")
    ax[0, 0].tick_params(labelsize=7)

    # (b) Einzelranker
    e = einzeln.sort_values("macro_auroc")
    ax[0, 1].barh(e["feature"], e["macro_auroc"], color="#1565c0")
    ax[0, 1].axvline(0.5, color="black", lw=1.0)
    ax[0, 1].set_xlim(0.4, max(0.72, e["macro_auroc"].max() + 0.02))
    ax[0, 1].set_xlabel("Macro-AUROC allein (LOEO)")
    ax[0, 1].set_title("(b) Jedes Feature einzeln als Ranker")
    ax[0, 1].tick_params(labelsize=7)

    # (c) Streudiagramm des unabhaengigsten Features gegen minpae
    sub = df[[best, "minpae_paper", "label"]].dropna()
    for lab, farbe, name in ((0, "#c62828", "nicht validierend"),
                             (1, "#2e7d32", "validierend")):
        s = sub[sub["label"] == lab]
        ax[1, 0].scatter(s["minpae_paper"], s[best], s=6, alpha=0.35,
                         c=farbe, label=name)
    rho = korr.set_index("feature").loc[best, "rho"]
    ax[1, 0].set_xlabel("minpae_paper (klein = gut)")
    ax[1, 0].set_ylabel(best)
    ax[1, 0].set_title(f"(c) {best} gegen die Konfidenz, "
                       rf"$\rho$ = {rho:+.2f}")
    ax[1, 0].legend(fontsize=8, markerscale=2)

    # (d) Jaccard im obersten Zehntel je Epitop
    jc = korr.set_index("feature")[[c for c in korr.columns
                                    if c.startswith("jacc_")]]
    jc = jc.loc[k["feature"]]
    im = ax[1, 1].imshow(jc.to_numpy(dtype=float), aspect="auto",
                         cmap="viridis", vmin=0.0, vmax=0.5)
    ax[1, 1].set_xticks(range(jc.shape[1]))
    ax[1, 1].set_xticklabels(["Mittel" if c == "jacc_mittel"
                              else c.replace("jacc_", "")[:3] for c in jc.columns])
    ax[1, 1].set_yticks(range(jc.shape[0]))
    ax[1, 1].set_yticklabels(jc.index, fontsize=7)
    ax[1, 1].set_title("(d) Jaccard im obersten Zehntel gegen minpae_paper\n"
                       "dunkel = disjunkt = komplementaer")
    fig.colorbar(im, ax=ax[1, 1])

    fig.suptitle("Geometrie aus den model.cif — Information oder Umschreibung "
                 "der Konfidenz?", fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(pfad)) or ".", exist_ok=True)
    fig.savefig(pfad, dpi=150)
    print(f"\nFigur -> {pfad}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geometry", required=True, help="CSV aus af3_geometry.py")
    ap.add_argument("--records", required=True, help="immrep26_nettcrfold.csv")
    ap.add_argument("--af3-confidence", default=None,
                    help="CSV aus af3_confidence.py — fuer die Ergaenzungsprobe")
    ap.add_argument("--out-prefix", default=None)
    ap.add_argument("--figure", default=None)
    ap.add_argument("--l2", type=float, default=0.1,
                    help="C der Regression; 0.1 wie das AF3-Teilmodell in "
                         "predict_stacking.py (Default: %(default)s)")
    a = ap.parse_args(argv)

    richtung = dict(ag.DIRECTION)
    richtung["minpae_paper"] = "lower_better"

    geo = pd.read_csv(a.geometry)
    recs = pd.read_csv(a.records).rename(columns={"name": "record_id",
                                                  "epitope_aa": "epitope"})
    spalten = ["record_id", "pos", "neg", "ambiguous"]
    df = geo.drop(columns=["epitope"], errors="ignore").merge(
        recs[spalten + ["epitope"]], on="record_id", how="left")

    feats = [f for f in richtung if f in df.columns and f != "minpae_paper"]
    fehlt = [f for f in ag.DIRECTION if f not in df.columns]
    print(f"{len(df)} Records, {len(feats)} Geometriefeatures")
    if fehlt:
        print(f"HINWEIS: nicht in der CSV: {fehlt}")
    # Records, deren Seed NICHT nach minpae_paper gewaehlt wurde, weil sie in
    # `collected_af3metrics.csv` fehlen. Sie stehen damit auf einer anderen
    # Pose-Auswahlregel als alle uebrigen — Homogenitaetsregel. Ausweisen,
    # nicht stillschweigend mitranken.
    if "seed_fallback" in df.columns:
        nfb = int(df["seed_fallback"].fillna(0).sum())
        if nfb:
            print(f"ACHTUNG: {nfb} Record(s) mit seed_fallback=1 — Seed ist "
                  f"der erste, nicht der nach minpae_paper beste.")
            print("         Abweichung von der Homogenitaetsregel, in der "
                  "Arbeit zu nennen. Namentlich:")
            for r in df.loc[df["seed_fallback"] == 1, "record_id"][:25]:
                print(f"           {r}")
    else:
        print("HINWEIS: Spalte seed_fallback fehlt — CSV stammt aus einem "
              "Lauf vor dem 30.10.2026 und kann stille Seed-Rueckfaelle "
              "enthalten. Neu rechnen.")

    # Gelabelt und `ambiguous` verworfen (E9/K6: aus der Bewertung ignoriert).
    lab = df[(df["epitope"].isin(KALIB)) & (df["ambiguous"] != 1)].copy()
    lab["label"] = lab["pos"].astype(int)
    lab = lab[lab["pos"].notna()]
    print(f"gelabelt, ambiguous verworfen: {len(lab)} Records, "
          f"{lab['epitope'].nunique()} Epitope")
    if "minpae_paper" not in lab or lab["minpae_paper"].isna().all():
        sys.exit("ABBRUCH: minpae_paper fehlt in der Geometrie-CSV — ohne die "
                 "Konfidenzgroesse ist das Kriterium nicht pruefbar.")

    # ---------- 1./2. Korrelation und Top-Dezil-Ueberlappung ----------
    zeilen = []
    for f in feats:
        rho_ep = []
        for e, g in lab.groupby("epitope"):
            s = g[[f, "minpae_paper"]].dropna()
            if len(s) > 20 and s[f].nunique() > 2:
                r, _ = spearmanr(s[f], s["minpae_paper"])
                if r == r:
                    rho_ep.append(r)
        rho, p = spearmanr(lab[f], lab["minpae_paper"], nan_policy="omit")
        jc = jaccard_top(lab, f, "minpae_paper", richtung)
        row = {"feature": f, "rho": rho, "p": p,
               "rho_abs": abs(rho) if rho == rho else np.nan,
               "rho_median_im_epitop": float(np.median(rho_ep)) if rho_ep else np.nan,
               "jacc_mittel": float(np.mean(list(jc.values()))) if jc else np.nan}
        row.update({f"jacc_{e}": v for e, v in jc.items()})
        zeilen.append(row)
    korr = pd.DataFrame(zeilen).sort_values("rho_abs")

    print("\n--- 1. Korrelation zur Konfidenz (Entscheidungskriterium) ---")
    zeig = ["feature", "rho", "rho_median_im_epitop", "jacc_mittel"]
    print(korr[zeig].to_string(index=False,
                               float_format=lambda v: f"{v: .3f}"))
    unabh = korr[korr["rho_abs"] < RHO_SCHWELLE]["feature"].tolist()
    print(f"\n|rho| < {RHO_SCHWELLE}: {len(unabh)} von {len(feats)} Features")
    print(f"   {', '.join(unabh) if unabh else '(keines)'}")
    print(f"Median |rho| = {korr['rho_abs'].median():.3f}, "
          f"Max = {korr['rho_abs'].max():.3f} "
          f"({korr.iloc[-1]['feature']})")
    print(f"Jaccard im obersten Zehntel: Median {korr['jacc_mittel'].median():.3f} "
          f"(zufaellig erwartet ~0.05)")

    # ---------- 3. Einzelranker ----------
    print("\n--- 3. Jedes Feature einzeln als Ranker (LOEO) ---")
    ez = []
    for f in feats:
        m, w = einzelranker(lab, f, richtung, KALIB)
        ez.append({"feature": f, "richtung": richtung[f], "macro_auroc": m,
                   "boden": min(w.values()) if w else np.nan})
    einzeln = pd.DataFrame(ez).sort_values("macro_auroc", ascending=False)
    print(einzeln.to_string(index=False, float_format=lambda v: f"{v: .4f}"))
    m_ref, w_ref = einzelranker(lab, "minpae_paper", richtung, KALIB)
    bericht("minpae_paper (Referenz, Konfidenz)", m_ref, w_ref)

    # ---------- 4. Teilmodell und Ergaenzung ----------
    print("\n--- 4. Geometrie als Teilmodell ---")
    ergebnis = []
    m, w = loeo(lab, feats, richtung, KALIB, a.l2)
    ergebnis.append(("Geometrie allein (alle)", m, bericht(
        "Geometrie allein (alle Features)", m, w)))

    # Nur die unabhaengigen — das ist die Variante, die das Kriterium meint.
    if unabh:
        m, w = loeo(lab, unabh, richtung, KALIB, a.l2)
        ergebnis.append((f"Geometrie, nur |rho|<{RHO_SCHWELLE}", m, bericht(
            f"Geometrie, nur |rho| < {RHO_SCHWELLE}", m, w)))

    basis = ["minpae_paper"]
    m0, w0 = loeo(lab, basis, richtung, KALIB, a.l2)
    ergebnis.append(("minpae_paper allein", m0, bericht(
        "minpae_paper allein", m0, w0)))
    m1, w1 = loeo(lab, basis + feats, richtung, KALIB, a.l2)
    ergebnis.append(("minpae_paper + Geometrie", m1, bericht(
        "minpae_paper + Geometrie (alle)", m1, w1)))

    # Gepaarter Test auf Epitopebene. n = 5 — das ist die richtige Einheit
    # (K12, zurueckgenommener Befund 2: Record-Bootstrap nicht verwenden).
    gem = sorted(set(w0) & set(w1))
    if len(gem) >= 3:
        d = np.array([w1[e] - w0[e] for e in gem])
        print(f"\nDelta Geometrie oben auf die Konfidenz: {d.mean():+.4f}  "
              f"SE {d.std(ddof=1) / np.sqrt(len(d)):.4f}  "
              f"besser in {(d > 0).sum()}/{len(d)} Epitopen")
        if len(d) >= 5:
            try:
                print(f"Wilcoxon (n = {len(d)} Epitope): "
                      f"p = {wilcoxon(d).pvalue:.3f}")
            except ValueError:
                pass

    # Volles AF3-Teilmodell, wenn vorhanden.
    if a.af3_confidence:
        import af3_confidence as ac
        conf = pd.read_csv(a.af3_confidence)
        idc = next(c for c in ("record_id", "name", "tcr_id") if c in conf.columns)
        conf = conf.rename(columns={idc: "record_id"})
        cf = [f for f in ac.DIRECTION if f in conf.columns]
        richtung.update({f: ac.DIRECTION[f] for f in cf})
        lab2 = lab.merge(conf[["record_id"] + cf], on="record_id", how="left")
        print(f"\n--- 4b. gegen das volle AF3-Teilmodell ({len(cf)} Features) ---")
        mA, wA = loeo(lab2, cf, richtung, KALIB, a.l2)
        ergebnis.append(("AF3-Teilmodell", mA, bericht("AF3-Teilmodell", mA, wA)))
        mB, wB = loeo(lab2, cf + feats, richtung, KALIB, a.l2)
        ergebnis.append(("AF3-Teilmodell + Geometrie", mB,
                         bericht("AF3-Teilmodell + Geometrie", mB, wB)))
        gem = sorted(set(wA) & set(wB))
        if gem:
            d = np.array([wB[e] - wA[e] for e in gem])
            print(f"\nDelta: {d.mean():+.4f}  "
                  f"SE {d.std(ddof=1) / np.sqrt(len(d)):.4f}  "
                  f"besser in {(d > 0).sum()}/{len(d)}")

    # ---------- Ausgabe ----------
    if a.out_prefix:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".",
                    exist_ok=True)
        korr.to_csv(f"{a.out_prefix}_korrelation.csv", index=False)
        einzeln.to_csv(f"{a.out_prefix}_einzeln.csv", index=False)
        pd.DataFrame(ergebnis, columns=["modell", "macro_auroc", "boden"]).to_csv(
            f"{a.out_prefix}.csv", index=False)
        print(f"\nTabellen -> {a.out_prefix}{{,_korrelation,_einzeln}}.csv")

    if a.figure:
        best = korr.iloc[0]["feature"]
        figur(a.figure, korr, einzeln, lab, best, richtung)

    # ---------- Verdikt ----------
    print("\n" + "=" * 70)
    if not unabh:
        print(f"VERDIKT: kein Feature unter |rho| = {RHO_SCHWELLE}. Die Geometrie "
              "ist eine\nUmschreibung der Konfidenz — verworfen, wie vorab "
              "festgelegt.")
    else:
        print(f"VERDIKT: {len(unabh)} Feature(s) unter |rho| = {RHO_SCHWELLE}, "
              "also neue Information.\nDas Teilmodell lohnt die Pruefung — "
              "entscheidend ist jetzt Punkt 4,\nnicht der Einzelranker aus "
              "Punkt 3.")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    sys.exit(main())
