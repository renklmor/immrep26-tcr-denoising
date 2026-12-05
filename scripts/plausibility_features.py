#!/usr/bin/env python3
"""Eintragsplausibilitaet — Features ohne Laborergebnis und ohne Struktur.

Die Frage dieses Wettbewerbs ist „ist dieser Datenbankeintrag echt?". Ein
Teil der falschen Eintraege sollte sich deshalb schon an der Sequenz selbst
zeigen — als Rezeptor, den ein menschliches Repertoire so gar nicht oder nur
sehr unwahrscheinlich hervorbringt, oder als Annotationsfehler.

Alles hier kommt aus `test.csv` bzw. `TCRvdb_10_2026.csv` (gleiches Schema)
und einem **Generierungsmodell**, nie aus der Haeufigkeit im Datensatz
selbst — Datensatzhaeufigkeit waere zirkulaer, weil sie mitbestimmt wird von
genau den Studien, deren Eintraege wir pruefen sollen.

Modell: OLGA (Sethna et al. 2019), Default-Modelle `human_T_alpha` (VJ) und
`human_T_beta` (VDJ). `pip install olga`.

Features
--------
  pgen_a_log, pgen_b_log   log10 P_gen der CDR3-Aminosaeuresequenz unter dem
                           jeweils **passenden** Kettenmodell. Nullen (unter
                           dem Modell unmoeglich) werden auf PGEN_FLOOR
                           gesetzt, damit die Rangfolge erhalten bleibt
  pgen_min_log             das Minimum beider — die schwaechere Kette
  canon_a, canon_b         Kanonizitaet: beginnt mit C, endet auf F oder W,
                           Laenge im ueblichen Bereich (1 = kanonisch)
  lendev_a, lendev_b       Betrag der Abweichung von der kettentypischen
                           Medianlaenge, in Resten
  llr_a, llr_b             Kettenverwechslung: log10 P_gen unter dem
                           **falschen** Modell minus unter dem richtigen.
                           Gross heisst: die Sequenz sieht aus wie die
                           jeweils andere Kette
  llr_max                  das Maximum beider — Verwechslung in irgendeiner
                           Kette
  vj_plaus_a, vj_plaus_b   log10 der V-J-Kombinationswahrscheinlichkeit im
                           Generierungsmodell (alpha: P(V,J) gemeinsam;
                           beta: P(V) * P(J), D ausmarginalisiert)
  covered_a, covered_b     1, wenn das annotierte **J**-Gen im Modell eine
                           nichtleere Keimbahnsequenz hat

Die Modellabdeckung ist kein Nebenwert, sondern eine Notwendigkeit
-------------------------------------------------------------------
Die OLGA-Default-Modelle enthalten Gene mit **leerer Keimbahnsequenz**: im
Alpha-Modell 10 V- und 11 J-Gene, im Beta-Modell 14 V-Gene. Ueber ein
solches Gen kann das Modell **kein** CDR3 erzeugen — jede Sequenz, deren
echte Umlagerung es benutzt, bekommt P_gen = 0.

Gemessen an unseren Daten (2 636 Records): von den 56 Records mit
P_gen = 0 auf der Alpha-Kette haben **28 ein J-Gen mit leerer Keimbahn, und
zwar alle 28 von 28** — das ist deterministisch, nicht statistisch. Allein
TRAJ58 stellt 27 davon, bei einer Modellnutzung von P(J) = 0.019.

**Nur das J-Gen zaehlt, nicht das V-Gen.** Ein leeres V-Gen zwingt P_gen
nicht auf null (10 von 342 Records, also kaum ueber der Grundrate von 2.1 %),
weil die Aminosaeure-P_gen ueber alle V-Gene marginalisiert und der
N-Terminus `CAV`/`CAS` von vielen V-Genen erzeugt werden kann. Das J-Gen
bestimmt dagegen das C-terminale Motiv und ist oft der einzige Weg dorthin.
Deshalb steht `covered_*` auf dem J-Gen.

**Konsequenz:** `pgen_*_log` am Boden ist nur dann als „unter dem Modell
unmoeglich" zu lesen, wenn `covered_*` gleich 1 ist. Bei `covered_* == 0`
ist der Wert **unbestimmt**, nicht extrem. Die Auswertung muss das trennen.

Richtung
--------
**Vorab festgelegt, nicht nach Sichtung der Zahlen** — Anlass ist der Fehler
aus K12, wo ein falsches Vorzeichen 0.11 AUROC kostete, ohne dass etwas
aufgefallen waere. Die Annahme lautet durchgehend: **plausibler Eintrag =
eher validierend.** Trifft sie nicht zu, ist das ein Befund und keine
Einladung, das Vorzeichen nachtraeglich zu drehen.

Beispiel:
    python3 scripts/plausibility_features.py \\
        --records <kaggle>/test.csv --out <data>/plausibility_features.csv
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys

PGEN_FLOOR = -30.0   # log10; unter dem Modell unmoegliche Sequenzen
LEN_RANGE = (6, 25)  # uebliche CDR3-Laenge in Resten, beide Ketten

FEATURES = ["pgen_a_log", "pgen_b_log", "pgen_min_log",
            "canon_a", "canon_b", "lendev_a", "lendev_b",
            "llr_a", "llr_b", "llr_max",
            "vj_plaus_a", "vj_plaus_b", "covered_a", "covered_b"]

# Vorab festgelegt. Einziger Ort, an dem die Richtung steht.
DIRECTION = {
    "pgen_a_log": "higher_better", "pgen_b_log": "higher_better",
    "pgen_min_log": "higher_better",
    "canon_a": "higher_better", "canon_b": "higher_better",
    "lendev_a": "lower_better", "lendev_b": "lower_better",
    "llr_a": "lower_better", "llr_b": "lower_better", "llr_max": "lower_better",
    "vj_plaus_a": "higher_better", "vj_plaus_b": "higher_better",
    # Abdeckung ist eine Gueltigkeitsmarke, kein Praediktor. Sie steht hier,
    # damit die Auswertung sie findet, und gehoert in kein Modell.
    "covered_a": "higher_better", "covered_b": "higher_better",
}
NICHT_PRAEDIKTOR = ("covered_a", "covered_b")


def lade_modelle():
    """Beide OLGA-Default-Modelle, je als (Pgen-Rechner, Marginalien)."""
    try:
        import olga.load_model as lm
        import olga.generation_probability as gp
    except ImportError:
        sys.exit("olga fehlt:  pip install olga")

    basis = os.path.join(os.path.dirname(lm.__file__), "default_models")

    def bauen(unterordner, vj):
        p = os.path.join(basis, unterordner)
        gen = lm.GenomicDataVJ() if vj else lm.GenomicDataVDJ()
        gen.load_igor_genomic_data(os.path.join(p, "model_params.txt"),
                                   os.path.join(p, "V_gene_CDR3_anchors.csv"),
                                   os.path.join(p, "J_gene_CDR3_anchors.csv"))
        mod = lm.GenerativeModelVJ() if vj else lm.GenerativeModelVDJ()
        mod.load_and_process_igor_model(os.path.join(p, "model_marginals.txt"))
        rechner = (gp.GenerationProbabilityVJ if vj
                   else gp.GenerationProbabilityVDJ)(mod, gen)
        return rechner, mod, gen

    return bauen("human_T_alpha", True), bauen("human_T_beta", False)


def leere_keimbahn(gen):
    """J-Gene, ueber die das Modell kein CDR3 erzeugen kann (Keimbahn leer).

    Nur die J-Gene: ein leeres V-Gen zwingt P_gen nicht auf null, weil die
    Aminosaeure-P_gen ueber alle V-Gene marginalisiert. [gemessen], siehe
    Docstring oben.
    """
    return {e[0].split("*")[0] for e in gen.genJ if not e[1]}


def genindex(gen):
    """Genname ohne Allel -> Position in der Modellmatrix.

    Die Dateien schreiben `TRAV14_DV4`, OLGA `TRAV14/DV4*01`. Der Unterstrich
    wird ersetzt, das Allelsuffix faellt weg; der erste Treffer gewinnt.
    """
    out = {}
    for liste, schluessel in ((gen.genV, "V"), (gen.genJ, "J")):
        for i, eintrag in enumerate(liste):
            name = eintrag[0].split("*")[0]
            out.setdefault((schluessel, name), i)
    return out


def norm_gen(name):
    return (name or "").strip().replace("_", "/").split("*")[0]


def log10_pgen(rechner, seq):
    """log10 P_gen einer Aminosaeure-CDR3; unmoegliche Sequenzen auf den Boden."""
    try:
        p = rechner.compute_aa_CDR3_pgen(seq)
    except Exception:
        return None
    if not p or p <= 0:
        return PGEN_FLOOR
    return max(PGEN_FLOOR, math.log10(p))


def kanonisch(seq):
    """1, wenn die Sequenz die uebliche Form hat, sonst 0."""
    if not seq:
        return None
    ok = (seq[0] == "C" and seq[-1] in "FW"
          and LEN_RANGE[0] <= len(seq) <= LEN_RANGE[1])
    return 1 if ok else 0


def vj_wahrscheinlichkeit(mod, idx, vname, jname, vj):
    """log10 P(V, J) im Generierungsmodell, nicht im Datensatz."""
    v, j = idx.get(("V", norm_gen(vname))), idx.get(("J", norm_gen(jname)))
    if v is None or j is None:
        return None
    if vj:
        p = float(mod.PVJ[v, j])
    else:
        # VDJ: V und J sind im Modell unabhaengig, D wird ausmarginalisiert.
        p = float(mod.PV[v]) * float(mod.PDJ[:, j].sum())
    return PGEN_FLOOR if p <= 0 else max(PGEN_FLOOR, math.log10(p))


def zeile(row, alpha, beta, idxA, idxB, medlen, leerA, leerB):
    (pgA, modA, _), (pgB, modB, _) = alpha, beta
    a = (row.get("cdr3_alpha_aa") or "").strip().upper()
    b = (row.get("cdr3_beta_aa") or "").strip().upper()

    # Jede Kette unter beiden Modellen — das ist die Grundlage fuer llr.
    aa, ab = log10_pgen(pgA, a), log10_pgen(pgB, a)
    bb, ba = log10_pgen(pgB, b), log10_pgen(pgA, b)

    out = {
        "pgen_a_log": aa, "pgen_b_log": bb,
        "canon_a": kanonisch(a), "canon_b": kanonisch(b),
        "lendev_a": abs(len(a) - medlen["a"]) if a else None,
        "lendev_b": abs(len(b) - medlen["b"]) if b else None,
        "llr_a": None if (aa is None or ab is None) else ab - aa,
        "llr_b": None if (bb is None or ba is None) else ba - bb,
        "vj_plaus_a": vj_wahrscheinlichkeit(modA, idxA, row.get("TRAV_IMGT"),
                                            row.get("TRAJ_IMGT"), True),
        "vj_plaus_b": vj_wahrscheinlichkeit(modB, idxB, row.get("TRBV_IMGT"),
                                            row.get("TRBJ_IMGT"), False),
        "covered_a": 0 if norm_gen(row.get("TRAJ_IMGT")) in leerA else 1,
        "covered_b": 0 if norm_gen(row.get("TRBJ_IMGT")) in leerB else 1,
    }
    paar = [v for v in (out["pgen_a_log"], out["pgen_b_log"]) if v is not None]
    out["pgen_min_log"] = min(paar) if paar else None
    llr = [v for v in (out["llr_a"], out["llr_b"]) if v is not None]
    out["llr_max"] = max(llr) if llr else None
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True,
                    help="test.csv oder TCRvdb_10_2026.csv (gleiches Schema)")
    ap.add_argument("--id-col", default="tcr_id")
    ap.add_argument("--out", required=True)
    ap.add_argument("--pruefe", default=None,
                    help="Record-ID, die nach dem Lauf einzeln berichtet wird")
    a = ap.parse_args(argv)

    with open(a.records, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f"keine Zeilen in {a.records}")

    alpha, beta = lade_modelle()
    idxA, idxB = genindex(alpha[2]), genindex(beta[2])
    leerA, leerB = leere_keimbahn(alpha[2]), leere_keimbahn(beta[2])
    print(f"Gene mit leerer Keimbahn im Modell: alpha {len(leerA)}, beta {len(leerB)}",
          file=sys.stderr)
    medlen = {}
    for schluessel, spalte in (("a", "cdr3_alpha_aa"), ("b", "cdr3_beta_aa")):
        laengen = sorted(len(r[spalte]) for r in rows if r.get(spalte))
        medlen[schluessel] = laengen[len(laengen) // 2] if laengen else 0

    ergebnis = {}
    for i, r in enumerate(rows, 1):
        ergebnis[r[a.id_col]] = zeile(r, alpha, beta, idxA, idxB, medlen,
                                      leerA, leerB)
        if i % 500 == 0:
            print(f"  {i}/{len(rows)}", file=sys.stderr)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["record_id", *FEATURES])
        w.writeheader()
        for rec, werte in ergebnis.items():
            w.writerow({"record_id": rec,
                        **{k: ("" if werte.get(k) is None else werte[k])
                           for k in FEATURES}})
    print(f"{len(ergebnis)} Records geschrieben nach {a.out} "
          f"(Medianlaenge CDR3a {medlen['a']}, CDR3b {medlen['b']})")

    # Leere und konstante Spalten laut melden statt sie durchzulassen.
    for f in FEATURES:
        vals = [w[f] for w in ergebnis.values() if w.get(f) is not None]
        if not vals:
            print(f"FEHLER: {f} ist vollstaendig leer", file=sys.stderr)
        elif len(set(vals)) == 1:
            print(f"WARNUNG: {f} ist konstant ({vals[0]})", file=sys.stderr)
        elif len(vals) < len(ergebnis):
            print(f"HINWEIS: {f} fehlt bei {len(ergebnis) - len(vals)} Records",
                  file=sys.stderr)

    if a.pruefe:
        w = ergebnis.get(a.pruefe)
        print(f"\n--- {a.pruefe} ---")
        if w is None:
            print("nicht in der Eingabe")
        else:
            for f in FEATURES:
                print(f"  {f:<14} {w[f]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
