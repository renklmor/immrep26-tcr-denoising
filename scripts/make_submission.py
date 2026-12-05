#!/usr/bin/env python3
"""Kaggle-Einreichung aus Scores bauen — D4 (Formatverifikation) und F1.

Das Submission-Format ist am 18.10.2026 **unbekannt**: die Kaggle-Seite war
bis auf die Ankuendigung leer, und laut ENTSCHEIDUNGEN.md sind Metrik,
Submission-Format, Public/Private-Split und Testset-Umfang nicht publiziert.
Dieses Skript legt das Format daher nicht fest, sondern nimmt die Spalten als
Argumente (`--id-col`, `--score-col`) und uebernimmt die Zeilenreihenfolge
aus dem Samplesheet.

Rangbildung pro Epitop, nicht gepoolt (ENTSCHEIDUNGEN.md, "Pro Epitop ranken"). Fuer
AUC_0.1 ist nur die Rangfolge innerhalb eines Epitops relevant, deshalb ist
die epitop-interne Rangnormalisierung kostenlos und macht die drei Epitope
vergleichbar, falls der Veranstalter doch gepoolt auswertet.

Records ohne Score bekommen **nicht** stillschweigend eine 0. Wie mit ihnen
umgegangen wird, steuert `--missing`:

  worst     schlechtester Rang des Epitops (Default). Begruendung: fehlender
            Score heisst hier "keine Struktur" oder "Vorhersage
            fehlgeschlagen" — das ist eine Aussage, kein fehlender Messwert.
  fallback  Wert aus einer zweiten Score-Datei (E14-Sequenzpfad).
  median    mittlerer Rang, also bewusst keine Aussage.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loeo_model import BASELINE_FEATURES, STRUCTURE_FEATURES  # noqa: E402

# Richtungsregister: welche Spalte ist "klein = gut"? Wird aus
# loeo_model.py uebernommen, damit es genau **eine** Quelle dafuer gibt.
DIRECTIONS = dict(STRUCTURE_FEATURES)
DIRECTIONS.update(BASELINE_FEATURES)
DIRECTIONS["score"] = "higher_better"   # af3_score.py dreht dort schon (31 - PAE)


def rank_within(values, missing_policy="worst"):
    """Raenge in [0,1] pro Epitop. Hoeher = validiert wahrscheinlicher."""
    present = [(i, v) for i, v in enumerate(values) if v is not None]
    out = [None] * len(values)
    if not present:
        return [0.5] * len(values)
    present.sort(key=lambda t: t[1])
    denom = max(len(present) - 1, 1)
    # Mittlere Raenge bei Ties
    i = 0
    while i < len(present):
        j = i
        while j < len(present) and present[j][1] == present[i][1]:
            j += 1
        r = 0.5 * (i + j - 1) / denom
        for k in range(i, j):
            out[present[k][0]] = r
        i = j
    for i, v in enumerate(values):
        if v is None:
            out[i] = 0.0 if missing_policy == "worst" else 0.5
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--coverage", required=True,
                   help="Ausgabe von match_samplesheet.py (Zuordnung)")
    p.add_argument("--scores", required=True, help="Ausgabe von af3_score.py")
    p.add_argument("--out", required=True)
    p.add_argument("--score-column", default="score",
                   help="Spalte in --scores, die gerankt wird")
    p.add_argument("--id-col", default="id",
                   help="Spaltenname fuer die ID in der Einreichung")
    p.add_argument("--score-col", default="prediction",
                   help="Spaltenname fuer den Wert in der Einreichung")
    p.add_argument("--fallback-scores", default=None,
                   help="zweite Score-Datei (E14-Sequenzpfad)")
    p.add_argument("--missing", choices=("worst", "median", "fallback"),
                   default="worst")
    p.add_argument("--constant", type=float, default=None,
                   help="alle Werte konstant setzen — fuer D4, die reine "
                        "Formatverifikation ohne inhaltliche Aussage")
    p.add_argument("--direction", choices=("higher_better", "lower_better"),
                   default=None,
                   help="Richtung der Score-Spalte. Ohne Angabe aus dem "
                        "Register in loeo_model.py; ist die Spalte dort "
                        "unbekannt, bricht das Skript ab statt zu raten")
    args = p.parse_args(argv)

    # Vorzeichen, teuer gelernt am 20.10.2026: eine Einreichung mit
    # `--score-column minpae_paper` ohne Richtungsangabe lieferte
    # AUROC 0.12-0.30 auf den Public-Labels, also die **umgekehrte**
    # Rangfolge. ENTSCHEIDUNGEN.md sagt "Vorzeichen erst beim Einspeisen drehen" —
    # die Einreichung ist genau dieser Moment, und hier fehlte es.
    # Darum: Richtung wird nachgeschlagen, nicht angenommen.
    direction = args.direction or DIRECTIONS.get(args.score_column)
    if direction is None:
        sys.exit(f"ABBRUCH: Richtung von '{args.score_column}' ist unbekannt. "
                 f"Mit --direction higher_better|lower_better festlegen. "
                 f"Bekannt sind: {sorted(DIRECTIONS)}")
    print(f"Richtung von '{args.score_column}': {direction}"
          + ("  (Werte werden invertiert)" if direction == "lower_better" else ""))

    with open(args.coverage, newline="") as fh:
        cov = list(csv.DictReader(fh))
    with open(args.scores, newline="") as fh:
        sc = {r["record_id"]: r for r in csv.DictReader(fh)}
    fb = {}
    if args.fallback_scores:
        with open(args.fallback_scores, newline="") as fh:
            fb = {r["record_id"]: r for r in csv.DictReader(fh)}

    def value_for(row):
        rid = row.get("record_id", "")
        for src in (sc, fb) if args.missing == "fallback" else (sc,):
            if rid and rid in src:
                raw = src[rid].get(args.score_column, "")
                if raw not in ("", "nan"):
                    try:
                        v = float(raw)
                    except ValueError:
                        continue
                    return -v if direction == "lower_better" else v
        return None

    by_ep = defaultdict(list)
    for i, row in enumerate(cov):
        by_ep[row.get("epitope", "")].append(i)

    vals = [value_for(r) for r in cov]
    final = [None] * len(cov)
    print("Rangbildung pro Epitop:")
    for ep, idxs in sorted(by_ep.items()):
        sub = [vals[i] for i in idxs]
        have = sum(1 for v in sub if v is not None)
        ranks = rank_within(sub, "worst" if args.missing == "worst" else "median")
        for k, i in enumerate(idxs):
            final[i] = ranks[k]
        print(f"  {ep:14s} n = {len(idxs):4d}   mit Score: {have:4d}   "
              f"ohne: {len(idxs) - have:4d}")

    if args.constant is not None:
        final = [args.constant] * len(cov)
        print(f"\nD4-Modus: alle Werte konstant {args.constant}. "
              f"Das ist eine Formatverifikation, KEIN Ergebnis.")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    # Zeilenenden explizit auf LF: `csv.writer` schreibt sonst CRLF, und die
    # Beispiel-Einreichung der Organisatoren nutzt LF. Kaggle hat eine
    # CRLF-Datei am 23.10.2026 mit "ID column not found" abgelehnt.
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow([args.id_col, args.score_col])
        for row, v in zip(cov, final):
            w.writerow([row["samplesheet_id"], f"{v:.6f}"])

    n_missing = sum(1 for v in vals if v is None)
    print(f"\n{len(cov)} Zeilen -> {args.out}")
    print(f"Spalten: {args.id_col}, {args.score_col}")
    if n_missing:
        print(f"WARNUNG: {n_missing} Zeilen ohne Score, Politik "
              f"'{args.missing}'. Bei AUC_0.1 zaehlt nur das obere "
              f"Ranglistenende — pruefen, ob diese Records dort landen.")
    print("\nVor dem Upload von Hand pruefen:")
    print("  - Spaltennamen gegen die Kaggle-Vorgabe")
    print("  - Zeilenzahl gegen das Samplesheet")
    print("  - keine leeren Werte, kein nan")
    return 0


if __name__ == "__main__":
    sys.exit(main())
