#!/usr/bin/env python3
"""D1 — Kaggle-Samplesheet gegen unseren Recordpool abgleichen.

Laut ENTSCHEIDUNGEN.md der wichtigste Einzelvorgang des Wettbewerbs. Beantwortet in
dieser Reihenfolge:

  (a) Wie viele der ~330 Testrecords liegen in unseren 2 642?
  (b) Wie viele davon haben eine fertige Struktur?
  (c) Fuer die Differenz: greift E14 (Sequenzpfad), oder muss gerechnet werden?

Das Format des Samplesheets ist am 18.10.2026 **unbekannt** — die
Kaggle-Seite war bis auf die Ankuendigung leer. Dieses Skript raet die
Spalten daher nicht, sondern erkennt sie ueber Aliase und laesst sich mit
`--col` ueberschreiben. Es bricht ab, wenn es eine Pflichtspalte nicht
zweifelsfrei findet.

Gematcht wird in drei Stufen, von streng nach locker, und jede Zeile traegt
am Ende, ueber welche Stufe sie zugeordnet wurde:

  1  exact_seq   Epitop + TRA_aa + TRB_aa identisch
  2  exact_cdr3  Epitop + CDR3alpha + CDR3beta identisch
  3  cdr3_only   CDR3alpha + CDR3beta identisch, Epitop abweichend
                 (nur als Hinweis ausgegeben, NICHT als Treffer gezaehlt)

Stufe 3 zaehlt bewusst nicht als Treffer: ein Record mit anderem Epitop ist
ein anderer Komplex, und seine Struktur ist fuer das Ranking unbrauchbar.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

# Die echten Spaltennamen von Kaggles `test.csv` stehen jeweils **vorn**
# ([belegt] 20.10.2026, Dataset Description und eigene Pruefung). Vorher
# fehlten `cdr3_alpha_aa`/`cdr3_beta_aa` und `tcr_id` ganz — der Matcher lief
# durch, fand aber nichts und meldete "2636 Records ohne Struktur" sowie
# "leere CDR3alpha: 2636". Falsche Spalte, nicht falsche Daten.
ALIASES = {
    "epitope": ["epitope_aa", "epitope", "peptide", "antigen_epitope", "pep"],
    "cdr3a": ["cdr3_alpha_aa", "cdr3a", "cdr3_a", "cdr3_alpha", "a3",
              "cdr3a_aa", "alpha_cdr3", "cdr3.alpha", "tra_cdr3"],
    "cdr3b": ["cdr3_beta_aa", "cdr3b", "cdr3_b", "cdr3_beta", "b3",
              "cdr3b_aa", "beta_cdr3", "cdr3.beta", "trb_cdr3"],
    "tra": ["full_seq_alpha_aa", "tra_aa", "tra", "alpha_aa", "tcra"],
    "trb": ["full_seq_beta_aa", "trb_aa", "trb", "beta_aa", "tcrb"],
    "mhc": ["hla_long", "mhc", "allele", "hla", "mhc_a"],
    "id": ["tcr_id", "id", "record_id", "index", "row_id", "sample_id", "name"],
}


def norm(s):
    return (s or "").strip().upper().replace(" ", "")


def detect_columns(header, overrides):
    """Ordnet Rollen auf Spaltennamen. Bricht bei Mehrdeutigkeit ab."""
    low = {h.lower().strip(): h for h in header}
    found = {}
    for role, cands in ALIASES.items():
        if role in overrides:
            if overrides[role] not in header:
                sys.exit(f"--col {role}={overrides[role]!r} nicht im Header: {header}")
            found[role] = overrides[role]
            continue
        hits = [low[c] for c in cands if c in low]
        if len(hits) == 1:
            found[role] = hits[0]
        elif len(hits) > 1:
            sys.exit(f"Spalte fuer {role!r} mehrdeutig: {hits}. "
                     f"Mit --col {role}=<name> festlegen.")
    return found


def load_pool(path, struct_root):
    """Unsere Recordtabelle plus Strukturvorhandensein."""
    with open(path, newline="") as fh:
        recs = list(csv.DictReader(fh))
    have_struct = set()
    if struct_root and os.path.isdir(struct_root):
        for d in os.listdir(struct_root):
            p = os.path.join(struct_root, d)
            if os.path.isdir(p) and any(
                x.startswith("seed-") for x in os.listdir(p)
            ):
                have_struct.add(d)
    by_seq, by_cdr3, by_cdr3_only = {}, {}, defaultdict(list)
    for r in recs:
        ep = norm(r.get("epitope_aa"))
        k1 = (ep, norm(r.get("TRA_aa")), norm(r.get("TRB_aa")))
        k2 = (ep, norm(r.get("A3")), norm(r.get("B3")))
        k3 = (norm(r.get("A3")), norm(r.get("B3")))
        by_seq.setdefault(k1, r)
        by_cdr3.setdefault(k2, r)
        by_cdr3_only[k3].append(r)
    return recs, have_struct, by_seq, by_cdr3, by_cdr3_only


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("samplesheet", help="CSV vom Kaggle-Release")
    p.add_argument("--records", required=True, help="immrep26_nettcrfold.csv")
    p.add_argument("--struct-root", default=None,
                   help="Verzeichnis mit den fertigen Strukturen")
    p.add_argument("--out", required=True, help="Ziel-CSV mit der Zuordnung")
    p.add_argument("--col", action="append", default=[],
                   metavar="ROLLE=SPALTE",
                   help="Spaltenzuordnung erzwingen, z.B. --col epitope=Peptide")
    args = p.parse_args(argv)

    overrides = {}
    for spec in args.col:
        if "=" not in spec:
            sys.exit(f"--col erwartet ROLLE=SPALTE, bekam {spec!r}")
        k, v = spec.split("=", 1)
        if k not in ALIASES:
            sys.exit(f"unbekannte Rolle {k!r}. Erlaubt: {sorted(ALIASES)}")
        overrides[k] = v

    with open(args.samplesheet, newline="") as fh:
        sniff = fh.read(8192)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sniff, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        rows = list(csv.DictReader(fh, dialect=dialect))
    if not rows:
        sys.exit("Samplesheet ist leer")
    header = list(rows[0].keys())
    cols = detect_columns(header, overrides)

    print("=" * 70)
    print("D1 — Samplesheet-Abgleich")
    print("=" * 70)
    print(f"Samplesheet: {args.samplesheet}")
    print(f"Zeilen:      {len(rows)}")
    print(f"Header:      {header}")
    print("Spaltenzuordnung (erkannt, nicht geraten):")
    for role in ("id", "epitope", "cdr3a", "cdr3b", "tra", "trb", "mhc"):
        print(f"   {role:9s} -> {cols.get(role, '— nicht gefunden')}")

    missing = [r for r in ("epitope",) if r not in cols]
    if missing:
        sys.exit(f"\nABBRUCH: Pflichtspalte(n) {missing} nicht gefunden. "
                 f"Mit --col festlegen.")
    if "cdr3a" not in cols and "tra" not in cols:
        sys.exit("\nABBRUCH: weder CDR3alpha noch TRA-Sequenz vorhanden — "
                 "ohne eines von beiden ist kein Abgleich moeglich.")

    recs, have_struct, by_seq, by_cdr3, by_cdr3_only = load_pool(
        args.records, args.struct_root)
    print(f"\nPool:        {len(recs)} Records aus {args.records}")
    print(f"Strukturen:  {len(have_struct)} Verzeichnisse mit Seeds")

    out_rows = []
    stats = Counter()
    ep_stats = defaultdict(Counter)
    for i, row in enumerate(rows):
        ep = norm(row.get(cols["epitope"]))
        a3 = norm(row.get(cols["cdr3a"])) if "cdr3a" in cols else ""
        b3 = norm(row.get(cols["cdr3b"])) if "cdr3b" in cols else ""
        tra = norm(row.get(cols["tra"])) if "tra" in cols else ""
        trb = norm(row.get(cols["trb"])) if "trb" in cols else ""
        sid = row.get(cols["id"]) if "id" in cols else str(i)

        hit, how = None, "none"
        if tra and trb and (ep, tra, trb) in by_seq:
            hit, how = by_seq[(ep, tra, trb)], "exact_seq"
        elif a3 and b3 and (ep, a3, b3) in by_cdr3:
            hit, how = by_cdr3[(ep, a3, b3)], "exact_cdr3"
        elif a3 and b3 and (a3, b3) in by_cdr3_only:
            # anderes Epitop -> anderer Komplex, kein Treffer
            how = "cdr3_only_other_epitope"

        rid = hit["name"] if hit else ""
        has = rid in have_struct if rid else False
        stats[how] += 1
        if hit:
            stats["in_pool"] += 1
            stats["with_structure"] += int(has)
        else:
            stats["outside_pool"] += 1
        ep_stats[ep]["n"] += 1
        ep_stats[ep]["in_pool"] += int(bool(hit))
        ep_stats[ep]["with_structure"] += int(has)

        out_rows.append({
            "samplesheet_id": sid,
            "epitope": ep,
            "cdr3a": a3,
            "cdr3b": b3,
            "match_type": how,
            "record_id": rid,
            "has_structure": int(has),
        })

    print("\n--- (a) Abdeckung des Pools ---")
    n = len(rows)
    print(f"  im Pool:        {stats['in_pool']:5d} / {n}  "
          f"({100 * stats['in_pool'] / n:.1f} %)")
    print(f"     exact_seq:   {stats['exact_seq']:5d}")
    print(f"     exact_cdr3:  {stats['exact_cdr3']:5d}")
    print(f"  ausserhalb:     {stats['outside_pool']:5d} / {n}  "
          f"({100 * stats['outside_pool'] / n:.1f} %)")
    if stats["cdr3_only_other_epitope"]:
        print(f"     davon CDR3-Paar bekannt, aber anderes Epitop: "
              f"{stats['cdr3_only_other_epitope']} "
              f"(zaehlt NICHT als Treffer)")

    print("\n--- (b) Strukturabdeckung ---")
    print(f"  mit Struktur:   {stats['with_structure']:5d} / {n}  "
          f"({100 * stats['with_structure'] / n:.1f} %)")

    print("\n--- pro Epitop ---")
    print(f"  {'Epitop':14s} {'n':>5s} {'im Pool':>8s} {'Struktur':>9s}")
    for ep in sorted(ep_stats, key=lambda e: -ep_stats[e]["n"]):
        c = ep_stats[ep]
        print(f"  {ep:14s} {c['n']:5d} {c['in_pool']:8d} {c['with_structure']:9d}")

    print("\n--- (c) Konsequenz ---")
    gap = n - stats["with_structure"]
    if gap == 0:
        print("  Alle Testrecords haben eine Struktur. Keine GPU noetig,")
        print("  direkt zu Stufe E.")
    else:
        print(f"  {gap} Records ohne Struktur.")
        print(f"  Bei 3 Seeds waeren das {3 * gap} Inferenzen, also grob")
        print(f"  {3 * gap * 20 / 3600:.1f} GPU-h auf H100/H200 (20 s/Inferenz).")
        print("  ABER: die AF3-Gewichte sind fuer uns nicht lesbar")
        print("  (CLUSTER_STATUS.md, Abschnitt 3). Ohne die Betreuung ist Rechnen")
        print("  nicht moeglich -> E14 Sequenzpfad fuer diese Records.")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"\nZuordnung -> {args.out}")

    print("\n--- D2-Artefaktsonden (erste Hinweise) ---")
    dupe = Counter((r["epitope"], r["cdr3a"], r["cdr3b"]) for r in out_rows)
    ndupe = sum(1 for k, v in dupe.items() if v > 1)
    print(f"  doppelte (Epitop, CDR3a, CDR3b): {ndupe}")
    print(f"  leere CDR3alpha: {sum(1 for r in out_rows if not r['cdr3a'])}")
    print(f"  leere CDR3beta:  {sum(1 for r in out_rows if not r['cdr3b'])}")
    print("  Reihenfolge/ID-Verteilung bitte zusaetzlich von Hand ansehen (D2).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
