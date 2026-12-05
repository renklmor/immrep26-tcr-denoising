#!/usr/bin/env python3
"""Stacking-Vorhersage fuer alle Testrecords — das Einreichungsmodell.

Zwei Teilmodelle, getrennt nach Informationsquelle, am Ende als Raenge
gemittelt:

  AF3-Teilmodell       logistische Regression auf allen AF3-Konfidenzen
  Sequenz-Teilmodell   dieselbe auf Sequenz-, Repertoire- und
                       tcrdist3-Features
  Kombination          Mittel der beiden Rangreihen, **ohne gelernte
                       Gewichte**

Warum so (docs/FEATUREWAHL.md, Abschnitt 13): geschachtelt gewertet erreicht
das Stacking Macro-AUROC **0.864** bei einem Boden von **0.787** und verliert
gegenueber der unkorrigierten Wertung **nichts**, weil es keine Features
auswaehlt. Jede Variante mit Featureauswahl faellt geschachtelt um bis zu
0.024 ab.

Jedes Feature wird **innerhalb seines Epitops** in Prozentraenge umgerechnet,
Richtung aus den DIRECTION-Tabellen der erzeugenden Skripte. Trainiert wird
auf allen gelabelten Records der fuenf Kalibrierungsepitope; vorhergesagt
wird fuer alle Records der Eingabe, auch die drei zurueckgehaltenen Epitope.

Ausgabe: CSV mit `record_id, epitope, stacking, p_af3, p_seq`. Die beiden
Teilwerte stehen mit drin, damit in der Arbeit nachvollziehbar ist, welche
Spur einen Record nach oben bringt.

Beispiel:
    python3 scripts/predict_stacking.py \\
        --records   <clusterdata>/immrep26_nettcrfold.csv \\
        --af3-confidence <data>/af3_confidence.csv \\
        --seq-features   <data>/seq_features.csv \\
        --tcrdist-features <data>/tcrdist_features.csv \\
        --out <data>/stacking_scores.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import af3_confidence as ac  # noqa: E402
import seq_features as sf  # noqa: E402

# Richtung der tcrdist3-Features. **Korrigiert 30.10.2026:** hier stand eine
# handgepflegte Tabelle mit nur den drei Altnamen, waehrend
# `tcrdist_features.py` seit dem 29.10. ein ganzes Radienraster schreibt
# (`td_neighbors_r40` … `_r240`) und eine eigene DIRECTION fuehrt.
# `loeo_model.py` zog schon aus dem Skript, dieses hier nicht — mit der
# Folge, dass eine aktuelle Feature-CSV das **Einreichungsskript** mit
# „Ohne bekannte Richtung, Abbruch" stoppte. Zwei Tabellen fuer dieselbe
# Sache sind genau der Fehler, den tests/test_feature_direction.py
# verhindern soll.
#
# Jetzt aus dem erzeugenden Skript, mit Fallback **und Warnung** statt einer
# lautlos leeren Registry (K8) — dieselbe Loesung wie in loeo_model.py.
try:
    import tcrdist_features as td  # noqa: E402
    TD_DIRECTION = dict(getattr(td, "DIRECTION", {}))
except Exception:                                   # pragma: no cover
    TD_DIRECTION = {}
if not TD_DIRECTION:
    print("WARNUNG: tcrdist_features.py nicht importierbar — tcrdist-"
          "Richtungen aus dem lokalen Fallback. Pruefen, ob das Skript "
          "laeuft.", file=sys.stderr)
    TD_DIRECTION = {"td_nearest_distance": "lower_better"}
    for _r in (40, 60, 80, 90, 100, 120, 150, 180, 200, 240):
        TD_DIRECTION[f"td_neighbors_r{_r}"] = "higher_better"
        TD_DIRECTION[f"td_component_size_r{_r}"] = "higher_better"
# Die Altnamen ohne `r` bleiben wertgleich erreichbar, damit bestehende
# Befehle und results/*.json weiter aufgehen.
TD_DIRECTION.setdefault("td_neighbors_120", "higher_better")
TD_DIRECTION.setdefault("td_component_size_120", "higher_better")

# Repertoire-Dichte (Debrief-Nachbau 26.11.2026). Dieselbe Loesung wie oben:
# Richtungen aus dem erzeugenden Skript, mit Warnung statt lautloser Leere.
try:
    import repertoire_dichte as rd  # noqa: E402
    RD_DIRECTION = dict(getattr(rd, "DIRECTION", {}))
except Exception:                                   # pragma: no cover
    RD_DIRECTION = {}
if not RD_DIRECTION:
    print("WARNUNG: repertoire_dichte.py nicht importierbar — Richtungen aus "
          "dem lokalen Fallback.", file=sys.stderr)
    RD_DIRECTION = {"lso_rest": "higher_better"}
    for _k in (1, 5, 7, 20):
        RD_DIRECTION[f"lso_dens{_k}"] = "lower_better"
        RD_DIRECTION[f"lso_contrast{_k}"] = "higher_better"

DIRECTION = {**ac.DIRECTION, **sf.DIRECTION, **TD_DIRECTION, **RD_DIRECTION}
ZIEL_EPITOPE = ("CINGVCWTV", "LLWNGPMAV", "LTDEMIAQY")


def rang_im_epitop(df, spalte):
    """Prozentrang innerhalb des Epitops, Richtung auf 'gross = gut' gedreht."""
    r = df.groupby("epitope")[spalte].rank(pct=True)
    if DIRECTION.get(spalte) == "lower_better":
        r = 1.0 - r
    return r.fillna(0.5)


def teilmodell(X, y, trainmaske, name, C):
    """Logistische Regression, auf den gelabelten Records trainiert."""
    if trainmaske.sum() < 20:
        sys.exit(f"{name}: zu wenige gelabelte Records ({int(trainmaske.sum())})")
    m = LogisticRegression(C=C, max_iter=5000).fit(X[trainmaske], y[trainmaske])
    return m.predict_proba(X)[:, 1]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True,
                    help="Recordtabelle mit epitope_aa und pos/neg/ambiguous")
    ap.add_argument("--af3-confidence", required=True)
    ap.add_argument("--seq-features", required=True)
    ap.add_argument("--tcrdist-features", default=None)
    ap.add_argument("--repertoire-features", default=None,
                    help="Ausgabe von scripts/repertoire_dichte.py. Geht in "
                         "den Sequenzblock, nicht als eigene Spur — die "
                         "Architektur bleibt unveraendert, nur der Block "
                         "waechst. [gemessen] 0.864/0.789 -> 0.879/0.811, "
                         "5 von 5 Epitopen besser")
    ap.add_argument("--out", required=True)
    ap.add_argument("--l2-af3", type=float, default=0.1)
    ap.add_argument("--l2-seq", type=float, default=0.1)
    ap.add_argument("--ambiguous", choices=("drop", "negativ"), default="drop",
                    help="`ambiguous` wird aus der Wertung ignoriert (belegt), "
                         "deshalb auch aus dem Training (Default: drop)")
    a = ap.parse_args(argv)

    rec = pd.read_csv(a.records)
    id_col = next((c for c in ("name", "record_id", "tcr_id") if c in rec.columns), None)
    if id_col is None:
        sys.exit("Recordtabelle braucht name, record_id oder tcr_id")
    rec = rec.rename(columns={id_col: "record_id", "epitope_aa": "epitope"})
    for spalte in ("pos", "neg"):
        if spalte not in rec.columns:
            sys.exit(f"Recordtabelle ohne Spalte '{spalte}' — Labels fehlen")
    df = rec[["record_id", "epitope", "pos", "neg"]].copy()

    af3 = pd.read_csv(a.af3_confidence)
    seq = pd.read_csv(a.seq_features).drop(columns=["epitope"], errors="ignore")
    df = df.merge(af3.drop(columns=["epitope"], errors="ignore"), on="record_id", how="inner")
    df = df.merge(seq, on="record_id", how="inner")
    af3_feats = [c for c in af3.columns if c not in ("record_id", "epitope")]
    seq_feats = [c for c in seq.columns if c != "record_id"]
    if a.tcrdist_features:
        td = pd.read_csv(a.tcrdist_features).drop(columns=["epitope_aa"], errors="ignore")
        df = df.merge(td, on="record_id", how="inner")
        seq_feats += [c for c in td.columns if c != "record_id"]
    if a.repertoire_features:
        rp = pd.read_csv(a.repertoire_features).drop(columns=["epitope"],
                                                     errors="ignore")
        df = df.merge(rp, on="record_id", how="inner")
        seq_feats += [c for c in rp.columns if c != "record_id"]
    df = df.reset_index(drop=True)

    fehlend = [f for f in af3_feats + seq_feats if f not in DIRECTION]
    if fehlend:
        sys.exit(f"Ohne bekannte Richtung, Abbruch: {fehlend}")

    print(f"{len(df)} Records, {len(af3_feats)} AF3- und {len(seq_feats)} "
          f"Sequenzfeatures, {df.epitope.nunique()} Epitope")

    y = np.where(df.pos == 1, 1.0, np.where(df.neg == 1, 0.0, np.nan))
    train = ~np.isnan(y)
    if a.ambiguous == "negativ":
        y = np.nan_to_num(y, nan=0.0)
        train = np.ones(len(df), dtype=bool)
    # Harte Trennung: aus den Zielepitopen wird nie trainiert — sie haben
    # ohnehin keine Labels, aber ein stiller Fehler darf hier nicht moeglich sein.
    train &= ~df.epitope.isin(ZIEL_EPITOPE).values
    print(f"Training auf {int(train.sum())} gelabelten Records "
          f"({sorted(df.epitope[train].unique())})")

    Xa = np.column_stack([rang_im_epitop(df, f) for f in af3_feats])
    Xs = np.column_stack([rang_im_epitop(df, f) for f in seq_feats])
    yy = np.nan_to_num(y, nan=0.0)
    p_af3 = teilmodell(Xa, yy, train, "AF3-Teilmodell", a.l2_af3)
    p_seq = teilmodell(Xs, yy, train, "Sequenz-Teilmodell", a.l2_seq)

    df["p_af3"], df["p_seq"] = p_af3, p_seq
    # Kombination: Raenge je Epitop mitteln. Parameterfrei — nichts Gelerntes
    # muss auf die zurueckgehaltenen Epitope uebertragen.
    ra = df.groupby("epitope")["p_af3"].rank(pct=True)
    rs = df.groupby("epitope")["p_seq"].rank(pct=True)
    df["stacking"] = (ra + rs) / 2.0

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["record_id", "epitope", "stacking", "p_af3", "p_seq"])
        for _, r in df.iterrows():
            w.writerow([r.record_id, r.epitope, f"{r.stacking:.6f}",
                        f"{r.p_af3:.6f}", f"{r.p_seq:.6f}"])
    print(f"{len(df)} Scores geschrieben nach {a.out}")

    for ep, g in df.groupby("epitope"):
        marke = " (zurueckgehalten)" if ep in ZIEL_EPITOPE else ""
        print(f"  {ep:11s} n={len(g):4d}  stacking {g.stacking.min():.3f}"
              f"–{g.stacking.max():.3f}{marke}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
