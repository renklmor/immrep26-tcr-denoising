#!/usr/bin/env python3
"""AF3-Konfidenzen pro Kette und pro Kettenpaar aus `collected_af3metrics.csv`.

Warum ein eigenes Skript und nicht `af3_score.py`: diese Metriken stehen
vollstaendig in der 14.7-MB-Metriktabelle. `af3_score.py` braucht dagegen
`confidences.json` **und** `model.cif` pro Record (12.7 GB, nur auf dem
Cluster). Alles hier laeuft lokal in Sekunden.

Erzeugt pro Record, beim **gewaehlten Seed** (Spalte `seed_selected` der
Score-Datei, damit es zur uebrigen Pipeline passt):

  cpiptm_alpha|beta|tcr    chain_pair_iptm Peptid<->TCRa / TCRb, hoch = gut
  cpiptm_pepmhc|tratrb     dieselben Paare fuer Peptid<->MHC und TCRa<->TCRb
  cppae_alpha|beta         chain_pair_pae_min derselben Paare, klein = gut
  cdrmet_alpha|beta        cdr_metric_mean_chain derselben Paare, klein = gut
  chain_iptm_pep|tra|trb   chain_iptm je Kette, hoch = gut
  chain_ptm_pep|tra|trb    chain_ptm je Kette, hoch = gut

Zwei Fallstricke, die hier beide behandelt sind — beide haben uns schon
stille `nan`-Spalten beschert:

1. **Zwei Formate.** `chain_pair_iptm` und `chain_pair_pae_min` sind
   **positionelle Matrizen**, alphabetisch nach Chain-ID indiziert;
   `cdr_metric_mean_chain` ist ein **Dict** mit Kettenbuchstaben.
2. **Bares `nan`.** Die Zellen enthalten `nan` als nackten Namen.
   `ast.literal_eval` lehnt das ab und liefert dann *gar nichts*. Hier wird
   es vor dem Parsen zu `None`.

Die Kettenreihenfolge kommt aus `chain_map`, wenn dort `order=` steht. Aeltere
Score-Dateien haben das nicht; dann wird `--mhc-chain` eingesetzt. Die
Zuordnung wird anschliessend **geprueft**, nicht geglaubt: das Peptid ist die
mit Abstand kuerzeste Kette und hat deshalb das kleinste `chain_ptm`
(verifiziert in ENTSCHEIDUNGEN.md, K3). Stimmt das fuer einen Record nicht, wird er
gezaehlt und gemeldet.

**Bevorzugt: `--expanded`.** Die `allresults_merged_expanded.csv` der Betreuung
(ab 20.10.2026) loest die Kettenpaare bereits **namentlich** auf
(`TRA_pep_ipsae_d0dom`, `TRB_pep_pae_min`, …). Damit entfaellt jedes
Positionsraten, die `chain_map`-Abhaengigkeit und die Annahme ueber die
MHC-Kette. Der Modus unten bleibt als Rueckfallweg fuer aeltere Archive.

Beispiel (bevorzugt):
    python3 scripts/af3_confidence.py \\
        --expanded <clusterdata>/allresults_merged_expanded.csv \\
        --seed-agg max --out <data>/af3_confidence.csv

Beispiel (Rueckfallweg):
    python3 scripts/af3_confidence.py \\
        --metrics  <clusterdata>/collected_af3metrics.csv \\
        --scores   <clusterdata>/scores_all_asym-min_seed-max.csv \\
        --out      <data>/af3_confidence.csv
"""
from __future__ import annotations

import argparse
import ast
import csv
import os
import re
import sys

PAIR_HIGH = ["cpiptm_alpha", "cpiptm_beta", "cpiptm_tcr", "cpiptm_pepmhc", "cpiptm_tratrb"]
PAIR_LOW = ["cppae_alpha", "cppae_beta", "cdrmet_alpha", "cdrmet_beta"]
PER_CHAIN = [f"chain_{m}_{c}" for m in ("iptm", "ptm") for c in ("pep", "tra", "trb")]
FEATURES = PAIR_HIGH + PAIR_LOW + PER_CHAIN

# Richtung je Feature — gross = eher validierend. Einziger Ort, an dem das
# steht; tests/test_feature_direction.py haelt es fest.
DIRECTION = {f: "higher_better" for f in PAIR_HIGH + PER_CHAIN}
DIRECTION.update({f: "lower_better" for f in PAIR_LOW})

NAN_RE = re.compile(r"\bnan\b")


def lit(cell):
    """Python-Literal aus einer Metrikzelle; bares `nan` wird zu None.

    Ohne die Ersetzung lehnt `literal_eval` die ganze Zelle ab und der
    Aufrufer bekommt stillschweigend nichts — genau der Fehler, der
    `cdr_metric_mean_chain` leer gelassen hat.
    """
    if cell is None or cell == "" or cell == "nan":
        return None
    try:
        return ast.literal_eval(NAN_RE.sub("None", cell) if isinstance(cell, str) else cell)
    except (ValueError, SyntaxError):
        return None


def num(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def chain_order(chain_map, n_chains, mhc_chain):
    """Alphabetische Chain-ID-Reihenfolge, wie die Matrizen sie indizieren."""
    cmap = dict(p.split("=", 1) for p in chain_map.split("|") if "=" in p)
    if cmap.get("order"):
        return [c for c in cmap["order"].split(",") if c], cmap
    known = {cmap["peptide"], cmap["tra"], cmap["trb"]}
    extra = [mhc_chain] if n_chains > len(known) and mhc_chain not in known else []
    return sorted(known | set(extra)), cmap


def pair_value(matrix, i, j, how):
    """Beide Richtungen zusammenfassen: `max` wo hoch gut ist, sonst `min`."""
    if matrix is None or i is None or j is None:
        return None
    try:
        a, b = num(matrix[i][j]), num(matrix[j][i])
    except (IndexError, TypeError):
        return None
    vals = [v for v in (a, b) if v is not None]
    if not vals:
        return None
    return max(vals) if how == "max" else min(vals)


def dict_value(obj, a, b, how):
    """Dasselbe fuer die Dict-Form (Kettenbuchstaben als Schluessel)."""
    if not isinstance(obj, dict):
        return None
    vals = []
    for x, y in ((a, b), (b, a)):
        v = obj.get(x)
        if isinstance(v, dict):
            v = num(v.get(y))
            if v is not None:
                vals.append(v)
    if not vals:
        return None
    return max(vals) if how == "max" else min(vals)


def score_row(row, chain_map, mhc_chain):
    """Alle Konfidenzen eines Records. Gibt (werte, warnung) zurueck."""
    cpi = lit(row.get("chain_pair_iptm"))
    cpp = lit(row.get("chain_pair_pae_min"))
    cdr = lit(row.get("cdr_metric_mean_chain"))
    cit = lit(row.get("chain_iptm"))
    cpt = lit(row.get("chain_ptm"))

    n = len(cpi) if isinstance(cpi, list) else (len(cit) if isinstance(cit, list) else 0)
    order, cmap = chain_order(chain_map, n, mhc_chain)
    idx = {c: i for i, c in enumerate(order)}
    pe, ta, tb = (idx.get(cmap[k]) for k in ("peptide", "tra", "trb"))
    mh = next((i for c, i in idx.items()
               if c not in (cmap["peptide"], cmap["tra"], cmap["trb"])), None)

    out = {
        "cpiptm_alpha": pair_value(cpi, pe, ta, "max"),
        "cpiptm_beta": pair_value(cpi, pe, tb, "max"),
        "cpiptm_pepmhc": pair_value(cpi, pe, mh, "max"),
        "cpiptm_tratrb": pair_value(cpi, ta, tb, "max"),
        "cppae_alpha": pair_value(cpp, pe, ta, "min"),
        "cppae_beta": pair_value(cpp, pe, tb, "min"),
        "cdrmet_alpha": dict_value(cdr, cmap["peptide"], cmap["tra"], "min"),
        "cdrmet_beta": dict_value(cdr, cmap["peptide"], cmap["trb"], "min"),
    }
    tcr = [v for v in (out["cpiptm_alpha"], out["cpiptm_beta"]) if v is not None]
    out["cpiptm_tcr"] = max(tcr) if tcr else None

    for metric, values in (("iptm", cit), ("ptm", cpt)):
        for name, i in (("pep", pe), ("tra", ta), ("trb", tb)):
            v = None
            if isinstance(values, list) and i is not None and i < len(values):
                v = num(values[i])
            out[f"chain_{metric}_{name}"] = v

    # Kettenzuordnung pruefen statt glauben: das 9-mer-Peptid hat das
    # kleinste chain_ptm aller Ketten (K3). Stimmt das nicht, ist die
    # Reihenfolge falsch und die Werte waeren stillschweigend vertauscht.
    warn = None
    if isinstance(cpt, list) and pe is not None and len(cpt) > pe:
        finite = [v for v in (num(x) for x in cpt) if v is not None]
        pep = num(cpt[pe])
        if pep is not None and finite and pep > min(finite) + 1e-9:
            warn = "peptide_chain_not_lowest_ptm"
    return out, warn


EXPANDED_MAP = {
    # Zielname            -> Spalten (beide Richtungen) und Zusammenfassung
    "cpiptm_alpha":   (("TRA_pep_iptm", "pep_TRA_iptm"), max),
    "cpiptm_beta":    (("TRB_pep_iptm", "pep_TRB_iptm"), max),
    "cpiptm_pepmhc":  (("pep_MHCA_iptm", "MHCA_pep_iptm"), max),
    "cpiptm_tratrb":  (("TRA_TRB_iptm", "TRB_TRA_iptm"), max),
    "cppae_alpha":    (("TRA_pep_pae_min", "pep_TRA_pae_min"), min),
    "cppae_beta":     (("TRB_pep_pae_min", "pep_TRB_pae_min"), min),
    "cdrmet_alpha":   (("TRA_pep_cdr_metric_mean_chain",
                        "pep_TRA_cdr_metric_mean_chain"), min),
    "cdrmet_beta":    (("TRB_pep_cdr_metric_mean_chain",
                        "pep_TRB_cdr_metric_mean_chain"), min),
    "chain_iptm_pep": (("pep_iptm",), max),
    "chain_iptm_tra": (("TRA_iptm",), max),
    "chain_iptm_trb": (("TRB_iptm",), max),
    "chain_ptm_pep":  (("pep_ptm",), max),
    "chain_ptm_tra":  (("TRA_ptm",), max),
    "chain_ptm_trb":  (("TRB_ptm",), max),
    # Zusaetzlich, weil hier ohne Koordinaten verfuegbar: ipSAE und min-PAE
    # der Publikation je Interface.
    "ipsae_d0dom_alpha": (("TRA_pep_ipsae_d0dom", "pep_TRA_ipsae_d0dom"), max),
    "ipsae_d0dom_beta":  (("TRB_pep_ipsae_d0dom", "pep_TRB_ipsae_d0dom"), max),
    "ipsae_d0chn_alpha": (("TRA_pep_ipsae_d0chn", "pep_TRA_ipsae_d0chn"), max),
    "ipsae_d0chn_beta":  (("TRB_pep_ipsae_d0chn", "pep_TRB_ipsae_d0chn"), max),
    "ipsae_x_alpha":     (("TRA_pep_ipsae", "pep_TRA_ipsae"), max),
    "ipsae_x_beta":      (("TRB_pep_ipsae", "pep_TRB_ipsae"), max),
    "iptm_global":       (("iptm",), max),
    "ptm_global":        (("ptm",), max),
    "af_conf":           (("af_confidence",), max),
    "mean_plddt_x":      (("mean_plddt",), max),
    "plddt_cdrpep_x":    (("plddt_cdrpep",), max),
}
EXPANDED_FEATURES = list(EXPANDED_MAP) + ["cpiptm_tcr", "minpae_x"]
for _f in EXPANDED_FEATURES:
    DIRECTION.setdefault(_f, "lower_better" if _f.startswith(("cppae", "cdrmet", "minpae"))
                         else "higher_better")


def from_expanded(path, seed_agg="max"):
    """Konfidenzen aus `allresults_merged_expanded.csv` — Ketten namentlich.

    Je Record ueber die Seeds zusammengefasst: `max` nimmt den besten Seed
    pro Feature (Richtung beachtet), `mean` mittelt. Das entspricht E8.
    """
    per_record = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            rec = row.get("pdb_id", "").strip()
            if not rec:
                continue
            werte = per_record.setdefault(rec, {})
            for name, (cols, wie) in EXPANDED_MAP.items():
                vals = [v for v in (num(row.get(c)) for c in cols) if v is not None]
                if vals:
                    werte.setdefault(name, []).append(wie(vals))

    out = {}
    for rec, werte in per_record.items():
        zeile = {}
        for name in EXPANDED_MAP:
            vals = werte.get(name) or []
            if not vals:
                zeile[name] = None
                continue
            if seed_agg == "mean":
                zeile[name] = sum(vals) / len(vals)
            else:
                zeile[name] = (min(vals) if DIRECTION[name] == "lower_better"
                               else max(vals))
        tcr = [v for v in (zeile.get("cpiptm_alpha"), zeile.get("cpiptm_beta"))
               if v is not None]
        zeile["cpiptm_tcr"] = max(tcr) if tcr else None
        # min-PAE nach Messemaker et al.: Minimum ueber beide TCR-Interfaces.
        pae = [v for v in (zeile.get("cppae_alpha"), zeile.get("cppae_beta"))
               if v is not None]
        zeile["minpae_x"] = min(pae) if pae else None
        out[rec] = zeile
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expanded", default=None,
                    help="allresults_merged_expanded.csv (bevorzugt; Ketten "
                         "sind dort namentlich aufgeloest)")
    ap.add_argument("--seed-agg", choices=("max", "mean"), default="max",
                    help="Zusammenfassung ueber die Seeds (Default: %(default)s)")
    ap.add_argument("--metrics", default=None, help="collected_af3metrics.csv "
                    "(Rueckfallweg, nur ohne --expanded)")
    ap.add_argument("--scores", default=None,
                    help="Ausgabe von af3_score.py (Rueckfallweg: chain_map, seed_selected)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--mhc-chain", default="A",
                    help="Chain-ID der MHC-Kette, falls chain_map kein order= hat "
                         "(Default: %(default)s)")
    a = ap.parse_args(argv)

    if a.expanded:
        werte = from_expanded(a.expanded, a.seed_agg)
        os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
        spalten = ["record_id", *EXPANDED_FEATURES]
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=spalten)
            w.writeheader()
            for rec, zeile in sorted(werte.items()):
                w.writerow({"record_id": rec,
                            **{k: ("" if zeile.get(k) is None else zeile.get(k))
                               for k in EXPANDED_FEATURES}})
        print(f"{len(werte)} Records geschrieben nach {a.out} (aus --expanded)")
        leer = [f for f in EXPANDED_FEATURES
                if all(z.get(f) is None for z in werte.values())]
        if leer:
            print(f"FEHLER: vollstaendig leere Spalten: {leer}", file=sys.stderr)
            return 1
        return 0

    if not (a.metrics and a.scores):
        sys.exit("Ohne --expanded werden --metrics und --scores gebraucht.")

    with open(a.scores, newline="") as fh:
        meta = {r["record_id"]: r for r in csv.DictReader(fh)}
    if not meta:
        sys.exit(f"Score-Datei ist leer: {a.scores}")

    rows, warned, missing_seed = [], 0, 0
    seen = set()
    with open(a.metrics, newline="") as fh:
        for row in csv.DictReader(fh):
            rec = row.get("pdb_id", "")
            m = meta.get(rec)
            if m is None:
                continue
            want = str(m.get("seed_selected", "")).strip()
            if want and want not in ("mean", "") and str(row.get("seed", "")).strip() != want:
                continue
            if rec in seen:
                continue
            seen.add(rec)
            values, warn = score_row(row, m.get("chain_map", ""), a.mhc_chain)
            warned += warn is not None
            rows.append({"record_id": rec, "epitope": m.get("epitope", ""), **values})

    missing_seed = len(meta) - len(rows)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["record_id", "epitope", *FEATURES])
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k))
                        for k in w.fieldnames})

    print(f"{len(rows)} Records geschrieben nach {a.out}")
    if missing_seed:
        print(f"WARNUNG: {missing_seed} Records der Score-Datei ohne passende "
              f"Metrikzeile", file=sys.stderr)
    if warned:
        print(f"WARNUNG: {warned} Records mit fragwuerdiger Kettenzuordnung "
              f"(Peptid hat nicht das kleinste chain_ptm)", file=sys.stderr)

    # Leere Spalten laut melden statt sie durchzulassen — genau dieser stille
    # Fehler hat chain_pair_pae_min und cdr_metric_mean_chain leer gelassen.
    empty = [f for f in FEATURES if all(r.get(f) is None for r in rows)]
    if empty:
        print(f"FEHLER: diese Spalten sind vollstaendig leer: {empty}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
