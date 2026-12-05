#!/usr/bin/env python3
"""RTR ohne Kontrollepitop-Lauf — gibt es einen TCR-spezifischen Offset?

Die Idee hinter C2/E13: manche TCRs modellieren generell besser als andere.
Dann misst eine AF3-Konfidenz zum Teil „wie gut laesst sich dieser Rezeptor
falten" statt „passt er zu diesem Peptid". Die Publikation entfernt diesen
Offset als *relative TCR reactivity* (RTR), indem sie denselben TCR gegen
Kontrollepitope rechnet — das kostet GPU und haengt bei der Betreuung fest
(ENTSCHEIDUNGEN.md, offene Frage 1).

**Hier wird derselbe Offset ohne jede GPU geschaetzt.** Statt gegen
Kontrollepitope wird innerhalb eines Epitops auf TCR-Eigenschaften
regressiert, die nichts mit Reaktivitaet zu tun haben, und das **Residuum**
als Feature genommen:

    metrik ~ CDR3a-Laenge + CDR3b-Laenge + total_len + TRAV + TRBV
    residuum = metrik - Vorhersage

Ist das Residuum besser als die Rohmetrik, ist der Offset real und
messbar — und C2 braucht keinen GPU-Lauf mehr.

Die Gegenprobe, ohne die das Ergebnis nicht lesbar ist
-------------------------------------------------------
**V-Gen-Information ist selbst praediktiv.** K12 [gemessen]: `freq_vpair`
allein erreicht Macro 0.805, Boden 0.724 — das beste labelfreie
Einzelfeature neben der Distanz. Auf TRAV/TRBV zu residualisieren entfernt
also moeglicherweise **echtes Signal** statt eines Artefakts.

Deshalb laufen drei Kovariatensaetze getrennt:

    laenge   CDR3a-Laenge, CDR3b-Laenge, total_len   — unverdaechtig
    vgene    TRAV, TRBV als One-Hot                  — praediktiv (K12)
    beide    alles zusammen

und zusaetzlich die Kovariaten **allein als Ranker**. Rankt `vgene` allein
gut und das Residuum schlechter als die Rohmetrik, dann ist nicht „kein
Offset da", sondern „wir haben Signal weggerechnet". Diese beiden Faelle
sind ohne die Kontrolle nicht unterscheidbar, und das ist genau der
Fehlermodus aus K8 (`TRAJ58` mit leerer Keimbahn) in neuer Gestalt.

Ein zweiter Vorbehalt, der in die Arbeit gehoert
-------------------------------------------------
Die Residualisierung laeuft **innerhalb des Epitops ueber alle Records**,
auch die des gehaltenen Epitops. Sie nutzt dabei **keine Labels**, nur
Sequenzeigenschaften — dieselbe transduktive Lage wie die
Rangnormalisierung je Epitop, die wir ohnehin fahren (M3). Zur Testzeit ist
das zulaessig, weil die Testsequenzen vorliegen. Es ist aber kein
induktives Verfahren, und so ist es zu beschreiben.

Aufruf:

    python3 scripts/rtr_residual.py \\
        --af3-confidence <data_derived>/af3_confidence.csv \\
        --records        <clusterdata>/immrep26_nettcrfold.csv \\
        --testset        <.../test.csv> \\
        --out-prefix docs/ergebnisse_rtr \\
        --figure     docs/figures/abb9_rtr.png
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import af3_confidence as ac  # noqa: E402

KALIB = ("GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML")

# Kovariatensaetze. Reihenfolge ist Absicht: der unverdaechtige zuerst.
SAETZE = {
    "laenge": ("len_a", "len_b", "total_len"),
    "vgene": ("TRAV", "TRBV"),
    "beide": ("len_a", "len_b", "total_len", "TRAV", "TRBV"),
}


def entwurfsmatrix(g, spalten, min_count):
    """Kovariaten eines Epitops als Matrix. V-Gene one-hot, seltene gebuendelt.

    Seltene Auspraegungen werden zu `__selten__` zusammengefasst: ein V-Gen,
    das im Epitop dreimal vorkommt, bekaeme sonst eine eigene Spalte und
    damit ein eigenes Mittel — das Residuum waere dort konstruktionsbedingt
    null, und das Feature haette fuer diese Records keine Information mehr.
    Genau so entsteht eine stille Nullspalte.
    """
    teile, namen = [], []
    for c in spalten:
        if c in ("TRAV", "TRBV"):
            v = g[c].fillna("?").astype(str)
            haeufig = v.value_counts()
            v = v.where(v.isin(haeufig[haeufig >= min_count].index), "__selten__")
            d = pd.get_dummies(v, prefix=c, drop_first=True, dtype=float)
            if d.shape[1]:
                teile.append(d.to_numpy())
                namen += list(d.columns)
        else:
            x = pd.to_numeric(g[c], errors="coerce")
            x = x.fillna(x.median())
            if x.nunique() > 1:
                teile.append(x.to_numpy(dtype=float)[:, None])
                namen.append(c)
    if not teile:
        return np.zeros((len(g), 0)), []
    return np.hstack(teile), namen


def residualisieren(df, metriken, spalten, alpha, min_count):
    """Residuum je Metrik, innerhalb jedes Epitops. Ohne Labels.

    Rueckgabe (Residuen-DataFrame, R^2 je Epitop und Metrik).
    """
    res = pd.DataFrame(index=df.index, columns=list(metriken), dtype=float)
    r2 = []
    for e, g in df.groupby("epitope"):
        X, namen = entwurfsmatrix(g, spalten, min_count)
        if X.shape[1] == 0:
            res.loc[g.index, metriken] = g[list(metriken)].to_numpy(dtype=float)
            continue
        # Standardisieren, damit alpha fuer Laengen und One-Hots dasselbe
        # bedeutet.
        mu, sd = X.mean(0), X.std(0)
        sd[sd < 1e-9] = 1.0
        Xs = (X - mu) / sd
        for m in metriken:
            y = pd.to_numeric(g[m], errors="coerce").to_numpy(dtype=float)
            ok = ~np.isnan(y)
            if ok.sum() < 20 or np.nanstd(y[ok]) < 1e-12:
                res.loc[g.index, m] = y
                r2.append({"epitope": e, "metrik": m, "r2": np.nan,
                           "n_kovariaten": X.shape[1]})
                continue
            mdl = Ridge(alpha=alpha).fit(Xs[ok], y[ok])
            r = np.full(len(y), np.nan)
            r[ok] = y[ok] - mdl.predict(Xs[ok])
            res.loc[g.index, m] = r
            ss = float(((y[ok] - y[ok].mean()) ** 2).sum())
            r2.append({"epitope": e, "metrik": m,
                       "r2": 1.0 - float((r[ok] ** 2).sum()) / ss if ss > 0 else np.nan,
                       "n_kovariaten": X.shape[1]})
    return res, pd.DataFrame(r2)


def einzelranker(df, spalte, richtung, epitope):
    """Das Feature allein als Rangliste, je Epitop. Kein Training."""
    werte = {}
    for e in epitope:
        g = df[df["epitope"] == e]
        v = pd.to_numeric(g[spalte], errors="coerce").to_numpy(dtype=float)
        y = g["label"].to_numpy()
        ok = ~np.isnan(v)
        if ok.sum() < 20 or len(set(y[ok])) < 2 or len(set(v[ok])) < 2:
            continue
        s = -v[ok] if richtung == "lower_better" else v[ok]
        werte[e] = float(roc_auc_score(y[ok], s))
    return (float(np.mean(list(werte.values()))) if werte else np.nan), werte


def rangnorm(df, spalten, richtung):
    teile = {}
    for c in spalten:
        r = df.groupby("epitope")[c].rank(pct=True)
        if richtung.get(c) == "lower_better":
            r = 1.0 - r
        teile[c] = r.fillna(0.5)
    return pd.DataFrame(teile, index=df.index)


def loeo(df, spalten, richtung, epitope, C=0.1):
    X = rangnorm(df, spalten, richtung).to_numpy(dtype=float)
    y = df["label"].to_numpy()
    ep = df["epitope"].to_numpy()
    werte = {}
    for e in epitope:
        tr, te = ep != e, ep == e
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            continue
        m = LogisticRegression(C=C, max_iter=5000).fit(X[tr], y[tr])
        werte[e] = float(roc_auc_score(y[te], m.predict_proba(X[te])[:, 1]))
    return (float(np.mean(list(werte.values()))) if werte else np.nan), werte


def kovariaten_ranker(df, spalten, epitope, min_count, C=0.1):
    """Die Kovariaten **allein** als Modell — die entscheidende Gegenprobe.

    Rankt das gut, entfernt die Residualisierung Signal und nicht Artefakt.
    """
    teile, idx = [], []
    for e, g in df.groupby("epitope"):
        X, namen = entwurfsmatrix(g, spalten, min_count)
        d = pd.DataFrame(X, index=g.index,
                         columns=[f"{e[:3]}__{n}" for n in namen])
        teile.append(d)
        idx.append(g.index)
    # Je Epitop eigene Spalten waeren im LOEO nutzlos (das Zielepitop haette
    # lauter Nullspalten). Stattdessen epitopuebergreifend kodieren.
    X, namen = entwurfsmatrix(df, spalten, min_count)
    if X.shape[1] == 0:
        return np.nan, {}
    d = pd.DataFrame(X, index=df.index, columns=namen)
    d["epitope"] = df["epitope"].to_numpy()
    d["label"] = df["label"].to_numpy()
    return loeo(d, namen, {}, epitope, C)


def bericht(name, macro, werte, epis):
    boden = min(werte.values()) if werte else np.nan
    je = "  ".join(f"{werte[e]:.3f}" if e in werte else "  -  " for e in epis)
    print(f"{name:<40} {macro:.4f}  {boden:.3f}   {je}")
    return boden


def figur(pfad, dlt, r2, einzeln, epis):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))

    # (a) Delta je Metrik und Kovariatensatz
    piv = dlt.pivot_table(index="metrik", columns="satz", values="delta_macro")
    piv = piv.reindex(columns=[s for s in SAETZE if s in piv.columns])
    piv = piv.loc[piv.mean(axis=1).sort_values().index]
    y = np.arange(len(piv))
    h = 0.8 / max(1, piv.shape[1])
    for k, s in enumerate(piv.columns):
        ax[0, 0].barh(y + k * h, piv[s], height=h, label=s)
    ax[0, 0].axvline(0.0, color="black", lw=1.0)
    ax[0, 0].set_yticks(y + 0.4 - h / 2)
    ax[0, 0].set_yticklabels(piv.index, fontsize=6)
    ax[0, 0].set_xlabel("Macro-AUROC Residuum minus Rohmetrik")
    ax[0, 0].set_title("(a) Hilft das Residuum?  rechts = ja")
    ax[0, 0].legend(fontsize=8)

    # (b) Delta je Epitop
    pe = dlt.pivot_table(index="satz", columns="epitope", values="delta_je_epitop")
    pe = pe.reindex(index=[s for s in SAETZE if s in pe.index])
    # Skala aus den Daten, symmetrisch um 0 — eine feste Spanne hatte die
    # Karte uebersteuert und damit genau die Unterschiede verdeckt, die sie
    # zeigen soll.
    v = np.nanmax(np.abs(pe.to_numpy(dtype=float))) or 0.01
    im = ax[0, 1].imshow(pe.to_numpy(dtype=float), aspect="auto", cmap="RdBu_r",
                         vmin=-v, vmax=v)
    for i in range(pe.shape[0]):
        for j in range(pe.shape[1]):
            val = pe.to_numpy(dtype=float)[i, j]
            if val == val:
                ax[0, 1].text(j, i, f"{val:+.3f}", ha="center", va="center",
                              fontsize=7)
    ax[0, 1].set_xticks(range(pe.shape[1]))
    ax[0, 1].set_xticklabels([c[:3] for c in pe.columns])
    ax[0, 1].set_yticks(range(pe.shape[0]))
    ax[0, 1].set_yticklabels(pe.index)
    ax[0, 1].set_title("(b) Delta je Epitop, Residuum statt roh\nblau = Residuum hilft")
    fig.colorbar(im, ax=ax[0, 1])

    # (c) Wie viel der Konfidenz erklaeren die Kovariaten ueberhaupt?
    for s in [x for x in SAETZE if x in r2["satz"].unique()]:
        v = r2[r2["satz"] == s]["r2"].dropna()
        ax[1, 0].hist(v, bins=25, alpha=0.55, label=f"{s}  Median {v.median():.2f}")
    ax[1, 0].set_xlabel(r"$R^2$ der Kovariaten auf die Konfidenzmetrik")
    ax[1, 0].set_ylabel("Metrik x Epitop")
    ax[1, 0].set_title("(c) Gibt es ueberhaupt einen Offset zum Entfernen?")
    ax[1, 0].legend(fontsize=8)

    # (d) roh gegen Residuum, bestes Einzelfeature
    e2 = einzeln.sort_values("macro_roh", ascending=False).head(14)
    y = np.arange(len(e2))
    ax[1, 1].barh(y - 0.2, e2["macro_roh"], height=0.4, label="roh", color="#1565c0")
    ax[1, 1].barh(y + 0.2, e2["macro_res"], height=0.4, label="Residuum",
                  color="#ef6c00")
    ax[1, 1].axvline(0.5, color="black", lw=1.0)
    ax[1, 1].set_yticks(y)
    ax[1, 1].set_yticklabels(e2["metrik"], fontsize=7)
    ax[1, 1].set_xlim(0.45, max(0.9, e2[["macro_roh", "macro_res"]].max().max() + 0.02))
    ax[1, 1].set_xlabel("Macro-AUROC allein")
    ax[1, 1].set_title(f"(d) Einzelranker, Kovariaten `{e2.attrs.get('satz', '?')}`")
    ax[1, 1].legend(fontsize=8)

    fig.suptitle("RTR ohne GPU — laesst sich der TCR-spezifische Offset "
                 "herausrechnen?", fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(pfad)) or ".", exist_ok=True)
    fig.savefig(pfad, dpi=150)
    print(f"\nFigur -> {pfad}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--af3-confidence", required=True)
    ap.add_argument("--records", required=True)
    ap.add_argument("--testset", required=True, help="test.csv, liefert TRAV/TRBV")
    ap.add_argument("--out-prefix", default=None)
    ap.add_argument("--figure", default=None)
    ap.add_argument("--alpha", type=float, default=10.0,
                    help="Ridge-Staerke der Residualisierung (Default: %(default)s)")
    ap.add_argument("--min-count", type=int, default=5,
                    help="seltener als das -> V-Gen wird gebuendelt "
                         "(Default: %(default)s)")
    ap.add_argument("--l2", type=float, default=0.1,
                    help="C der LOEO-Regression, wie das AF3-Teilmodell")
    a = ap.parse_args(argv)

    conf = pd.read_csv(a.af3_confidence)
    idc = next(c for c in ("record_id", "name", "tcr_id") if c in conf.columns)
    conf = conf.rename(columns={idc: "record_id"})
    metriken = [m for m in ac.DIRECTION if m in conf.columns]
    richtung = {m: ac.DIRECTION[m] for m in metriken}

    recs = pd.read_csv(a.records).rename(columns={"name": "record_id",
                                                  "epitope_aa": "epitope"})
    test = pd.read_csv(a.testset).rename(columns={"tcr_id": "record_id",
                                                  "TRAV_IMGT": "TRAV",
                                                  "TRBV_IMGT": "TRBV"})
    df = conf.merge(
        recs[["record_id", "epitope", "A3", "B3", "total_len",
              "pos", "neg", "ambiguous"]], on="record_id", how="inner")
    df = df.merge(test[["record_id", "TRAV", "TRBV"]], on="record_id", how="left")
    df["len_a"] = df["A3"].astype(str).str.len()
    df["len_b"] = df["B3"].astype(str).str.len()

    lab = df[(df["epitope"].isin(KALIB)) & (df["ambiguous"] != 1)
             & df["pos"].notna()].copy()
    lab["label"] = lab["pos"].astype(int)
    epis = [e for e in KALIB if e in set(lab["epitope"])]
    fehlt_v = int(lab["TRAV"].isna().sum() + lab["TRBV"].isna().sum())
    print(f"{len(lab)} gelabelte Records, {len(epis)} Epitope, "
          f"{len(metriken)} AF3-Metriken")
    print(f"V-Gen-Zuordnung fehlt bei {fehlt_v} Eintraegen "
          f"(von {2 * len(lab)}), diese laufen als `?` mit")
    print(f"Ridge alpha = {a.alpha}, V-Gene unter {a.min_count} gebuendelt\n")

    # ---------- 0. Gegenprobe: Kovariaten allein ----------
    print("--- 0. Gegenprobe: ranken die Kovariaten selbst? ---")
    print(f"{'Modell':<40} {'Macro':>6}  {'Boden':>5}   "
          f"{'  '.join(e[:3] for e in epis)}")
    kov = {}
    for s, sp in SAETZE.items():
        m, w = kovariaten_ranker(lab, sp, epis, a.min_count, a.l2)
        kov[s] = (m, w)
        bericht(f"nur Kovariaten `{s}`", m, w, epis)
    print("\nLiegt das deutlich ueber 0.5, entfernt die Residualisierung\n"
          "echtes Signal und nicht nur einen Faltungs-Offset.")

    # ---------- 0b. Die zwei Kontrollen fuer „beides zusammen" ----------
    # Ein Gewinn von roh+Residuen kann drei Ursachen haben: echte
    # Zusatzinformation, blosse Modellkapazitaet (doppelt so viele Spalten),
    # oder den bekannten V-Gen-Effekt aus K12. Nur wenn beide Kontrollen
    # nichts bringen, bleibt die erste Lesart uebrig.
    print("\n--- 0b. Kontrollen fuer `beides zusammen` ---")
    print(f"{'Modell':<40} {'Macro':>6}  {'Boden':>5}   "
          f"{'  '.join(e[:3] for e in epis)}")
    m_roh, w_roh = loeo(lab, metriken, richtung, epis, a.l2)
    bericht("AF3-Teilmodell, roh", m_roh, w_roh, epis)

    rng = np.random.default_rng(0)
    rausch = {m + "__rausch": rng.normal(size=len(lab)) for m in metriken}
    lab_r = pd.concat([lab, pd.DataFrame(rausch, index=lab.index)], axis=1)
    rr_ = {c: "higher_better" for c in rausch}
    m_k, w_k = loeo(lab_r, metriken + list(rausch), {**richtung, **rr_},
                    epis, a.l2)
    bericht("+ ebenso viele Rauschspalten (Kapazitaet)", m_k, w_k, epis)

    Xv, nv = entwurfsmatrix(lab, ("TRAV", "TRBV"), a.min_count)
    lab_v = pd.concat([lab, pd.DataFrame(Xv, index=lab.index, columns=nv)], axis=1)
    rv_ = {c: "higher_better" for c in nv}
    m_v, w_v = loeo(lab_v, metriken + nv, {**richtung, **rv_}, epis, a.l2)
    bericht(f"+ V-Gene direkt ({len(nv)} One-Hots)", m_v, w_v, epis)

    for nm, w in (("Kapazitaet", w_k), ("V-Gene direkt", w_v)):
        d_ = np.array([w[e] - w_roh[e] for e in epis if e in w and e in w_roh])
        print(f"   {nm:<16} Delta {d_.mean():+.4f}  "
              f"besser in {(d_ > 0).sum()}/{len(d_)}")
    kontrollen = {"roh": (m_roh, w_roh), "kapazitaet": (m_k, w_k),
                  "vgene_direkt": (m_v, w_v)}

    # ---------- 1./2. Residualisieren und vergleichen ----------
    zeilen, r2all, ez = [], [], []
    roh = {m: einzelranker(lab, m, richtung[m], epis) for m in metriken}

    for s, sp in SAETZE.items():
        res, r2 = residualisieren(lab, metriken, sp, a.alpha, a.min_count)
        r2["satz"] = s
        r2all.append(r2)
        sub = lab.copy()
        for m in metriken:
            sub[m + "__res"] = res[m]

        print(f"\n--- Kovariaten `{s}` ---")
        print(f"R^2 der Kovariaten auf die Metrik: Median "
              f"{r2['r2'].median():.3f}, Max {r2['r2'].max():.3f}")
        print(f"{'Modell':<40} {'Macro':>6}  {'Boden':>5}   "
              f"{'  '.join(e[:3] for e in epis)}")

        # Einzelranker, Metrik fuer Metrik
        deltas, je_epitop = [], {e: [] for e in epis}
        for m in metriken:
            m_r, w_r = roh[m]
            m_s, w_s = einzelranker(sub, m + "__res", richtung[m], epis)
            deltas.append(m_s - m_r)
            for e in epis:
                if e in w_r and e in w_s:
                    je_epitop[e].append(w_s[e] - w_r[e])
            zeilen.append({"satz": s, "metrik": m, "macro_roh": m_r,
                           "macro_res": m_s, "delta_macro": m_s - m_r,
                           "boden_roh": min(w_r.values()) if w_r else np.nan,
                           "boden_res": min(w_s.values()) if w_s else np.nan})
            if s == "laenge":
                ez.append({"metrik": m, "macro_roh": m_r, "macro_res": m_s})
        d = np.array(deltas)
        print(f"Einzelranker ueber {len(d)} Metriken: Delta Mittel "
              f"{d.mean():+.4f}, besser in {(d > 0).sum()}/{len(d)}")

        for e in epis:
            v = np.array(je_epitop[e])
            if len(v):
                zeilen[-1].setdefault("_", None)
        # Teilmodelle
        m0, w0 = loeo(lab, metriken, richtung, epis, a.l2)
        bericht("AF3-Teilmodell, roh", m0, w0, epis)
        rr = {m + "__res": richtung[m] for m in metriken}
        m1, w1 = loeo(sub, list(rr), rr, epis, a.l2)
        bericht("AF3-Teilmodell, Residuen", m1, w1, epis)
        m2, w2 = loeo(sub, metriken + list(rr), {**richtung, **rr}, epis, a.l2)
        bericht("beides zusammen", m2, w2, epis)

        gem = sorted(set(w0) & set(w1))
        dd = np.array([w1[e] - w0[e] for e in gem])
        print(f"Residuum statt roh: Delta {dd.mean():+.4f}  "
              f"SE {dd.std(ddof=1) / np.sqrt(len(dd)):.4f}  "
              f"besser in {(dd > 0).sum()}/{len(dd)} Epitopen")
        d2 = np.array([w2[e] - w0[e] for e in gem if e in w2])
        print(f"Residuum ZUSAETZLICH: Delta {d2.mean():+.4f}  "
              f"SE {d2.std(ddof=1) / np.sqrt(len(d2)):.4f}  "
              f"besser in {(d2 > 0).sum()}/{len(d2)} Epitopen"
              f"   (Kontrollen oben: Kapazitaet, V-Gene direkt)")
        zeilen.append({"satz": s, "metrik": "__zusaetzlich__",
                       "delta_macro": m2 - m0, "macro_roh": m0,
                       "macro_res": m2})
        for e in gem:
            zeilen.append({"satz": s, "metrik": "__teilmodell__",
                           "epitope": e, "macro_roh": w0[e], "macro_res": w1[e],
                           "delta_je_epitop": w1[e] - w0[e],
                           "delta_macro": m1 - m0})

    dlt = pd.DataFrame(zeilen)
    r2all = pd.concat(r2all, ignore_index=True)
    einzeln = pd.DataFrame(ez)
    einzeln.attrs["satz"] = "laenge"

    # ---------- Verdikt ----------
    print("\n" + "=" * 78)
    tm = dlt[dlt["metrik"] == "__teilmodell__"]
    for s in SAETZE:
        v = tm[tm["satz"] == s]["delta_je_epitop"].dropna().to_numpy()
        if not len(v):
            continue
        se = v.std(ddof=1) / np.sqrt(len(v))
        urteil = ("Offset real" if v.mean() > 0.03 else
                  "unter der Nachweisgrenze (0.03)" if v.mean() > -0.03 else
                  "Residuum SCHADET")
        print(f"`{s:<7}`  Delta {v.mean():+.4f} +- {se:.4f}  "
              f"besser in {(v > 0).sum()}/{len(v)}  -> {urteil}")
    print("\nZur Lesart: ein positives Delta bei `laenge` ist der saubere "
          "Befund.\nEin positives nur bei `vgene` ist mit der Gegenprobe aus "
          "Punkt 0 zu\nlesen — dort steckt laut K12 echtes Signal "
          "(`freq_vpair` 0.805).")
    print("=" * 78)

    if a.out_prefix:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".",
                    exist_ok=True)
        dlt.to_csv(f"{a.out_prefix}.csv", index=False)
        r2all.to_csv(f"{a.out_prefix}_r2.csv", index=False)
        pd.DataFrame([{"satz": s, "macro": kov[s][0],
                       "boden": min(kov[s][1].values()) if kov[s][1] else np.nan}
                      for s in kov]).to_csv(f"{a.out_prefix}_kovariaten.csv",
                                            index=False)
        print(f"\nTabellen -> {a.out_prefix}{{,_r2,_kovariaten}}.csv")

    if a.figure:
        figur(a.figure, dlt[dlt["metrik"] != "__teilmodell__"].assign(
            delta_je_epitop=np.nan).combine_first(dlt), r2all, einzeln, epis)
    return 0


if __name__ == "__main__":
    sys.exit(main())
