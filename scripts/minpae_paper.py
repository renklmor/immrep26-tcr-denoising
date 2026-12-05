"""min-PAE der TCRvdb-Publikation — aus der Metriktabelle allein, 0 GPU.

Quelle der Definition, woertlich (Messemaker et al., *Immunity*
59:2775-2788, Figure-4-Legende und Figure-5A-Legende):

    "We used AlphaFold3's minimum `chain_pair_pae_min` score across the
     TCRalpha-pMHC and TCRbeta-pMHC interfaces (min-PAE)"

Das ist eine **dritte** Groesse, weder unser 8-A-Interface-PAE noch ipSAE.
Sie steckt vollstaendig in `collected_af3metrics.csv` — **keine Koordinaten,
keine confidences.json, keine Neuberechnung, kein Cluster.** Genau darum
gibt es dieses Skript getrennt von `af3_score.py`: es braucht 15 MB statt
12.7 GB.

Vier Dinge, die beim Vergleich mit der Publikation dazugehoeren
----------------------------------------------------------------
1. **"pMHC" ist im Text nicht eindeutig.** Dieselbe Figure-4-Legende
   schreibt einmal "TCRalpha-peptide and TCRbeta-peptide interfaces" und im
   naechsten Satz "across the TCRalpha-pMHC and TCRbeta-pMHC interfaces".
   Deshalb werden **beide** Lesarten gerechnet:
   `minpae_paper`       = min ueber die Peptid-Kette allein
   `minpae_paper_pmhc`  = min ueber Peptid- **und** MHC-Kette
   Die Wahl ist vor der Auswertung zu treffen und zu dokumentieren.
2. **Die Publikation modelliert fuenf Ketten inklusive B2M**, wir vier (E2).
   PAE ist ueber den gesamten Tokensatz normalisiert, unsere Zahl ist also
   eine **Annaeherung**, keine Replikation.
3. **Andere MSA-Strategie**: die Publikation nutzt AF3 3.0.0 mit
   BLAST-basiertem MSA-Retrieval gegen UniProtKB, unsere Strukturen
   NetTCRfold mit `unpaired_onquery` gegen TCR/pMHC-vorgefilterte DBs.
4. **Andere Metrik**: die Publikation berichtet **volle AUROC**, wir
   **partielle AUC bis FPR 0.1, McClish-normiert**. Niveaus sind *nicht*
   vergleichbar, nur die **Reihenfolge der Epitope innerhalb einer Methode**.

Die Publikation invertiert ("inverse min-PAE"). Das ist fuer eine
Rangmetrik ein No-op (siehe "Die Konstante 31" in ENTSCHEIDUNGEN.md), hier wird
deshalb **roh** gerechnet: klein = gut.

Aufruf:

    python3 scripts/minpae_paper.py <collected_af3metrics.csv> \\
        <immrep26_nettcrfold.csv> --out <ziel.csv> [--merge-into <scores.csv>]

`--merge-into` schreibt die Spalten zusaetzlich in eine vorhandene
Score-Datei von `af3_score.py`, damit `loeo_model.py` sie direkt sieht.
"""
from __future__ import annotations

import argparse
import ast
import csv
import math
import os
import re
import sys

# Kettenbelegung: [gemessen] 20.10.2026 ueber alle 2 641 gescorten Records
# identisch `peptide=C|tra=D|trb=E`, pro Record durch Sequenzgleichheit
# verifiziert (nicht aus der Konvention geraten). Die Matrizen in
# `chain_pair_pae_min` sind **positionell** in alphabetischer Reihenfolge
# der Chain-IDs indexiert, also [A, C, D, E].
CHAIN_ORDER = ("A", "C", "D", "E")
ROLE_INDEX = {"mhc": 0, "peptide": 1, "tra": 2, "trb": 3}

_NAN = re.compile(r"\b(nan|inf|-inf|NaN|Infinity)\b")


def lit(cell):
    """Dict-/Listenliterale aus der Metrik-CSV; bares `nan` wird None."""
    if not cell:
        return None
    try:
        return ast.literal_eval(_NAN.sub("None", cell))
    except (ValueError, SyntaxError):
        return None


def pair_value(matrix, i, j):
    """Beide Richtungen des Kettenpaars, kleinerer Wert — PAE ist
    richtungsabhaengig, und klein = gut (E16)."""
    vals = []
    for a, b in ((i, j), (j, i)):
        try:
            v = matrix[a][b]
        except (IndexError, TypeError):
            continue
        if v is None:
            continue
        try:
            f = float(v)
        except (TypeError, ValueError):
            continue
        if not math.isnan(f):
            vals.append(f)
    return min(vals) if vals else None


def min_pae(matrix, partners):
    """min ueber {TCRalpha, TCRbeta} x partners."""
    vals = []
    for tcr in ("tra", "trb"):
        for q in partners:
            v = pair_value(matrix, ROLE_INDEX[q], ROLE_INDEX[tcr])
            if v is not None:
                vals.append(v)
    return min(vals) if vals else float("nan")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("metrics", help="collected_af3metrics.csv")
    p.add_argument("records", help="immrep26_nettcrfold.csv")
    p.add_argument("--out", required=True)
    p.add_argument("--merge-into", default=None,
                   help="Score-Datei von af3_score.py, die ergaenzt wird")
    p.add_argument("--seed-agg", choices=("max", "mean"), default="max",
                   help="E8: `max` = beste Pose, bei PAE also der kleinste "
                        "Wert (Default: %(default)s)")
    args = p.parse_args(argv)

    with open(args.records, newline="") as fh:
        epitope = {r["name"]: r["epitope_aa"] for r in csv.DictReader(fh)}

    per_record = {}
    n_rows = 0
    with open(args.metrics, newline="") as fh:
        for row in csv.DictReader(fh):
            n_rows += 1
            m = lit(row.get("chain_pair_pae_min"))
            if not isinstance(m, (list, tuple)):
                continue
            d = per_record.setdefault(row["pdb_id"], {"pep": [], "pmhc": []})
            d["pep"].append(min_pae(m, ("peptide",)))
            d["pmhc"].append(min_pae(m, ("peptide", "mhc")))

    def agg(vals):
        vals = [v for v in vals if not math.isnan(v)]
        if not vals:
            return float("nan")
        return min(vals) if args.seed_agg == "max" else sum(vals) / len(vals)

    out_rows = []
    for name in sorted(per_record):
        d = per_record[name]
        out_rows.append({
            "record_id": name,
            "epitope": epitope.get(name, ""),
            "minpae_paper": agg(d["pep"]),
            "minpae_paper_pmhc": agg(d["pmhc"]),
            "n_seeds": len(d["pep"]),
        })

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    print(f"{n_rows} Metrikzeilen -> {len(out_rows)} Records -> {args.out}")

    missing = [n for n in epitope if n not in per_record]
    if missing:
        print(f"WARNUNG: {len(missing)} Records ohne chain_pair_pae_min, "
              f"z.B. {missing[:3]}")

    if args.merge_into:
        with open(args.merge_into, newline="") as fh:
            rd = csv.DictReader(fh)
            base = list(rd)
            fields = list(rd.fieldnames)
        by = {r["record_id"]: r for r in out_rows}
        for col in ("minpae_paper", "minpae_paper_pmhc"):
            if col not in fields:
                fields.append(col)
        hit = 0
        for r in base:
            src = by.get(r["record_id"])
            if src:
                hit += 1
            for col in ("minpae_paper", "minpae_paper_pmhc"):
                r[col] = src[col] if src else float("nan")
        with open(args.merge_into, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(base)
        print(f"ergaenzt: {hit}/{len(base)} Zeilen in {args.merge_into}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
