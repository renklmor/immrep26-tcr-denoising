#!/usr/bin/env python3
"""Nachbarschaftsdichte gegen das volle VDJdb-Repertoire eines Epitops.

Hintergrund: Debrief-Meeting vom 23.11.2026, Pfad B (Embeddings) in
Verbindung mit dem dort genannten Befund, dass die **Groesse der
Referenzmenge** je Epitop das Ergebnis traegt (TCR Motif Atlas:
GIL 8 440 ... LTD 265 TCRs). Unser Testset enthaelt pro Epitop nur
130-670 Records, der VDJdb-Dump aber bis zu 23 829 gepaarte Klone
desselben Epitops. Die Nachbarschaft wird damit um ein bis zwei
Groessenordnungen dichter.

**[gemessen] 26.11.2026:** ein einzelnes Feature daraus (`lso_dens5`)
erreicht in der LOEO Macro-AUROC 0.861 bei einem Boden von 0.793 — so viel
wie das gesamte 55-Feature-Einreichungsmodell, labelfrei und ohne
Strukturvorhersage. In der Fusion mit dem AF3-Teilmodell hebt es das Modell
von 0.864/0.789 auf 0.879/0.811, und zwar in **allen fuenf** Epitopen.
Begruendung und Gegenproben: `docs/VERSUCHSHISTORIE.md`, Abschnitt 13.

Zwei Dinge, die zur Grosse der Referenzmenge gehoeren:

1. **Ein grosser Teil des Zusatzmaterials stammt aus derselben Quellklasse,
   deren Annotationsqualitaet dieser Wettbewerb in Frage stellt** (10X,
   Grossstudien). Eine dichte Nachbarschaft darin belegt keine Gueltigkeit.
   Dass sie trotzdem traegt, ist gemessen, nicht angenommen.
2. **Leave-one-reference-out ist Default** (`--leave-one-reference-out`,
   Debrief Leakage-Kontrolle 2): Nachbarn aus einer Publikation, die den
   Kandidaten selbst enthaelt, fliegen aus der Referenzmenge. Ohne diese
   Kontrolle koennte die Dichte ein Studienartefakt sein. **[gemessen]** Sie
   ist keines — mit Kontrolle steigt der Boden sogar von 0.762 auf 0.793.

Distanzmass ist SCEPTR (gepaarte Ketten, Cosinusdistanz). Kein J-Gen: der
Debrief haelt uebereinstimmend fest, dass es nichts beitraegt.

Beispiel:
    python3 scripts/repertoire_dichte.py \\
        --test       <data>/test.csv \\
        --vdjdb      <dump>/vdjdb.parquet \\
        --background <data>/olga_background.csv \\
        --out        <data>/repertoire_features.csv
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

KS = (1, 5, 7, 20)
AA = "ACDEFGHIKLMNPQRSTVWY"

# Richtung je Feature, aus dem erzeugenden Skript gelesen — nie in einer
# zweiten Tabelle gepflegt. Ein falsches Vorzeichen kostet lautlos 0.11
# AUROC (K12), deshalb haengt daran ein Unit-Test.
DIRECTION: dict[str, str] = {}
for _k in KS:
    DIRECTION[f"lso_dens{_k}"] = "lower_better"      # kleine Distanz = dicht
    DIRECTION[f"lso_contrast{_k}"] = "higher_better"  # Hintergrund minus eigen
DIRECTION["lso_rest"] = "higher_better"


def feature_names() -> list[str]:
    return list(DIRECTION)


def _normalisiere_gene(werte, tt):
    """IMGT-Namen auf die tidytcells-Form ziehen, Allel weg.

    Nicht funktionale Gene (Pseudogene wie TRBV23-1, ORF wie TRAJ58) werden
    zu None. SCEPTR akzeptiert ein fehlendes V-Gen; ein nicht funktionales
    lehnt es ab.
    """
    roh = [str(w).strip().split("*")[0].replace("_DV", "/DV") for w in werte]
    return [tt.tr.standardize(g, species="homosapiens", enforce_functional=True,
                              suppress_warnings=True) for g in roh]


def einbetten(cdr3a, va, cdr3b, vb):
    """SCEPTR-Vektoren. Gibt (Matrix, Maske der verwendbaren Zeilen) zurueck."""
    import pandas as pd
    import sceptr
    import tidytcells as tt

    d = pd.DataFrame({
        "TRAV": _normalisiere_gene(va, tt),
        "CDR3A": [str(x).strip() for x in cdr3a],
        "TRBV": _normalisiere_gene(vb, tt),
        "CDR3B": [str(x).strip() for x in cdr3b],
    })
    ok = (d.CDR3A.str.fullmatch(f"[{AA}]{{5,30}}")
          & d.CDR3B.str.fullmatch(f"[{AA}]{{5,30}}")
          # VDJdb fuehrt im Alpha-Slot auch TRDV-Gene (gamma/delta-Rezeptoren).
          & d.TRAV.fillna("TRAV1-1").str.startswith("TRAV")
          & d.TRBV.fillna("TRBV2").str.startswith("TRBV")).values
    if not ok.any():
        raise SystemExit("Keine Zeile einbettbar — Spaltenzuordnung pruefen, "
                         "nicht als Befund lesen")
    return sceptr.calc_vector_representations(d[ok]), ok


def vdjdb_paare(pfad, epitope):
    """Gepaarte Klone des Dumps: ein Eintrag je clone_id.

    Die gepaarte Einheit ist `clone_id` (CX...), **nicht** `clonotype_id`
    (CT...) — letztere ist pro Kette eindeutig und paart nichts. Ein Join
    darauf ergibt lautlos null Treffer.
    """
    import pandas as pd

    spalten = ["gene", "clone_id", "cdr3", "v_segm", "antigen_epitope",
               "species", "reference_id"]
    v = pd.read_parquet(pfad, columns=spalten)
    v = v[(v.species == "HomoSapiens") & v.antigen_epitope.isin(epitope)]
    if v.empty:
        raise SystemExit(f"Dump enthaelt keine Eintraege fuer {sorted(epitope)}")
    a = v[v.gene == "TRA"].drop_duplicates("clone_id")[
        ["clone_id", "cdr3", "v_segm"]].rename(columns={"cdr3": "ca", "v_segm": "va"})
    b = v[v.gene == "TRB"].drop_duplicates("clone_id")[
        ["clone_id", "cdr3", "v_segm"]].rename(columns={"cdr3": "cb", "v_segm": "vb"})
    refs = (v.groupby("clone_id").reference_id
            .apply(lambda s: "|".join(sorted(set(s.astype(str))))).reset_index()
            .rename(columns={"reference_id": "refs"}))
    p = (v[["clone_id", "antigen_epitope"]].drop_duplicates()
         .merge(a, on="clone_id").merge(b, on="clone_id").merge(refs, on="clone_id"))
    p["k"] = p.antigen_epitope + "|" + p.ca + "|" + p.cb
    return p.reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--test", required=True, help="Kaggle test.csv")
    ap.add_argument("--vdjdb", required=True, help="vdjdb.parquet eines Releases")
    ap.add_argument("--background", default=None,
                    help="OLGA-Hintergrund (scripts/olga_hintergrund.py); "
                         "ohne ihn entfallen die contrast-Spalten")
    ap.add_argument("--out", required=True)
    ap.add_argument("--leave-one-reference-out", dest="lro",
                    action=argparse.BooleanOptionalAction, default=True,
                    help="Nachbarn aus der eigenen Publikation ausschliessen "
                         "(Default: an, Debrief Leakage-Kontrolle 2)")
    ap.add_argument("--hintergrund-stichprobe", type=int, default=8000)
    ap.add_argument("--seed", type=int, default=20261126)
    a = ap.parse_args(argv)

    import pandas as pd
    from scipy.spatial.distance import cdist

    rng = np.random.default_rng(a.seed)
    t = pd.read_csv(a.test)
    for sp in ("tcr_id", "epitope_aa", "cdr3_alpha_aa", "cdr3_beta_aa",
               "TRAV_IMGT", "TRBV_IMGT"):
        if sp not in t.columns:
            sys.exit(f"{a.test} ohne Spalte '{sp}'")
    t["k"] = (t.epitope_aa + "|" + t.cdr3_alpha_aa.str.strip() + "|"
              + t.cdr3_beta_aa.str.strip())

    Xt, ok_t = einbetten(t.cdr3_alpha_aa, t.TRAV_IMGT, t.cdr3_beta_aa, t.TRBV_IMGT)
    if not ok_t.all():
        sys.exit(f"{int((~ok_t).sum())} Testrecords nicht einbettbar — "
                 "das waere eine Luecke in der Einreichung, Abbruch")

    p = vdjdb_paare(a.vdjdb, set(t.epitope_aa.unique()))
    Xp, ok_p = einbetten(p.ca, p.va, p.cb, p.vb)
    p = p[ok_p].reset_index(drop=True)
    print(f"{len(t)} Testrecords, {len(p)} gepaarte VDJdb-Klone einbettbar")

    Xb = None
    if a.background:
        bg = pd.read_csv(a.background)
        Xb, _ = einbetten(bg.cdr3_a_aa, bg.v_a_gene, bg.cdr3_b_aa, bg.v_b_gene)
        print(f"{len(Xb)} synthetische Hintergrundsequenzen")

    refs_je_k = p.groupby("k").refs.apply(
        lambda s: set("|".join(s).split("|"))).to_dict()
    p_refs = [set(r.split("|")) for r in p.refs.values]

    zeilen = []
    for ep, g in t.groupby("epitope_aa"):
        pos = t.index.get_indexer(g.index)
        A = Xt[pos]
        maske = (p.antigen_epitope == ep).values
        n_ref = int(maske.sum())
        if n_ref == 0:
            sys.exit(f"Epitop {ep} hat keine Referenzklone im Dump")
        R = Xp[maske]
        rk = p.k.values[maske]
        rrefs = [p_refs[i] for i in np.where(maske)[0]]
        D = cdist(A, R, metric="cosine")
        weg = np.zeros(len(g), dtype=int)
        for i, kk in enumerate(g.k.values):
            aus = (rk == kk)
            if a.lro:
                eigen = refs_je_k.get(kk, set())
                aus = aus | np.array([bool(eigen & rf) for rf in rrefs])
            D[i, aus] = np.inf
            weg[i] = int(aus.sum())
        S = np.sort(D, axis=1)

        out = pd.DataFrame({"record_id": g.tcr_id.values, "epitope": ep})
        Sb = None
        if Xb is not None:
            andere = np.where(~maske)[0]
            n = min(a.hintergrund_stichprobe, len(andere))
            teil = ([Xb] if n == 0 else
                    [Xb, Xp[rng.choice(andere, size=n, replace=False)]])
            Sb = np.sort(cdist(A, np.vstack(teil), metric="cosine"), axis=1)
        for k in KS:
            kk = min(k, S.shape[1])
            out[f"lso_dens{k}"] = S[:, :kk].mean(axis=1)
            if Sb is not None:
                out[f"lso_contrast{k}"] = Sb[:, :k].mean(axis=1) - S[:, :kk].mean(axis=1)
        out["lso_rest"] = float(n_ref) - weg
        zeilen.append(out)
        print(f"  {ep:11s} n={len(g):4d}  Referenz {n_ref:6d}  "
              f"ausgeschlossen im Median {int(np.median(weg)):6d}")

    res = pd.concat(zeilen, ignore_index=True).replace([np.inf, -np.inf], np.nan)
    fehl = int(res.isna().sum().sum())
    if fehl:
        print(f"WARNUNG: {fehl} Fehlwerte, mit dem Spaltenmedian gefuellt")
        res = res.fillna(res.median(numeric_only=True))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    res.to_csv(a.out, index=False, lineterminator="\n")
    print(f"{len(res)} Zeilen, {res.shape[1]-2} Features -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
