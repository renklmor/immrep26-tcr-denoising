#!/usr/bin/env python3
"""Synthetische Hintergrund-TCRs mit OLGA (Debrief, Pfad A).

Die Hintergrundmenge ist der eigentliche Punkt des Verfahrens: nackte
Nachbarschaftsdichte belohnt generisch haeufige TCRs, weil die automatisch
viele Nachbarn haben. Der synthetische Anteil trennt „naeher als der
Zufall" von „gehoert zu einem haeufigen Keimbahn-Motiv".

Alpha und Beta werden **unabhaengig** gezogen und dann zufaellig gepaart.
Das ist kein Mangel, sondern genau die Nullhypothese, gegen die wir messen:
falsch gepaarte Annotationen sind der gesuchte Fehler.

Beispiel:
    python3 scripts/olga_hintergrund.py --n 4000 --out <data>/olga_background.csv
"""
from __future__ import annotations

import argparse
import csv
import os

import numpy as np


def _kette(verzeichnis, art, n, rng_seed):
    import olga.load_model as load_model
    import olga.sequence_generation as seq_gen

    pm = os.path.join(verzeichnis, "model_params.txt")
    mm = os.path.join(verzeichnis, "model_marginals.txt")
    va = os.path.join(verzeichnis, "V_gene_CDR3_anchors.csv")
    ja = os.path.join(verzeichnis, "J_gene_CDR3_anchors.csv")
    for p in (pm, mm, va, ja):
        if not os.path.exists(p):
            raise SystemExit(f"OLGA-Modelldatei fehlt: {p}")
    gm = load_model.GenomicDataVJ() if art == "VJ" else load_model.GenomicDataVDJ()
    gm.load_igor_genomic_data(pm, va, ja)
    gen = (load_model.GenerativeModelVJ() if art == "VJ"
           else load_model.GenerativeModelVDJ())
    gen.load_and_process_igor_model(mm)
    sg = (seq_gen.SequenceGenerationVJ(gen, gm) if art == "VJ"
          else seq_gen.SequenceGenerationVDJ(gen, gm))
    vn = [g[0] for g in gm.genV]
    jn = [g[0] for g in gm.genJ]
    np.random.seed(rng_seed)
    aus = []
    while len(aus) < n:
        _nt, aa, vi, ji = sg.gen_rnd_prod_CDR3()
        if not aa or "*" in aa or len(aa) < 6:
            continue
        aus.append((aa, vn[vi], jn[ji]))
    return aus


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=4000,
                    help="Sequenzen je Kette (Debrief nennt 4 000)")
    ap.add_argument("--models", default=None,
                    help="Verzeichnis mit human_T_alpha/ und human_T_beta/; "
                         "Default: die mit OLGA mitgelieferten")
    ap.add_argument("--seed", type=int, default=20261125)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    if a.models is None:
        import olga.load_model as load_model
        a.models = os.path.join(os.path.dirname(load_model.__file__),
                                "default_models")
    alpha = _kette(os.path.join(a.models, "human_T_alpha"), "VJ", a.n, a.seed)
    beta = _kette(os.path.join(a.models, "human_T_beta"), "VDJ", a.n, a.seed)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["cdr3_a_aa", "v_a_gene", "j_a_gene",
                    "cdr3_b_aa", "v_b_gene", "j_b_gene"])
        for (aa, va, ja), (ba, vb, jb) in zip(alpha, beta):
            w.writerow([aa, va, ja, ba, vb, jb])
    print(f"{a.n} gepaarte synthetische TCRs -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
