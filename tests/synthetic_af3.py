#!/usr/bin/env python3
"""Fabrizierte AF3-Outputs fuer die Unit-Tests des Scorers.

WARNUNG — FABRIZIERTE DATEN. Diese Dateien enthalten keine echten
Strukturvorhersagen. Sie existieren ausschliesslich, damit die Erwartungswerte
der Tests von Hand nachrechenbar sind. Nichts, was hier erzeugt wird, darf in
eine Auswertung, eine Einreichung oder die Arbeit gelangen. Jeder erzeugte
Record traegt deshalb das Praefix `SYNTH_`.

Aufbau des Minimalkomplexes
---------------------------
Ein Atom pro Residuum (CA), damit Abstaende exakt ablesbar sind.

Ketten (4-Ketten-Fall, E2):
    A  MHCalpha   6 Residuen  "GGGGGG"      weit weg
    C  Peptid     3 Residuen  "GIL"         Referenzkette
    D  TCRalpha   4 Residuen  "CAAW"        CDR3alpha = "AAW" (Res 2-4)
    E  TCRbeta    4 Residuen  "CSSF"        CDR3beta  = "SSF" (Res 2-4)

Koordinaten:
    Peptid   p1=(0,0,0)   p2=(0,0,10)   p3=(0,0,20)
    TCRalpha a1=(5,0,0)   a2=(5,0,10)   a3=(20,0,0)   a4=(20,0,10)
    TCRbeta  b1=(0,7,0)   b2=(0,20,0)   b3=(0,20,10)  b4=(0,20,20)
    MHC      x=100, also nie im Interface

Daraus folgt bei 8-A-Cutoff, nachrechenbar:
    d(p1,a1) = 5      -> Interface
    d(p2,a2) = 5      -> Interface
    d(p1,a3) = 20     -> nein
    d(p3,a1) = sqrt(25+400) = 20.6 -> nein
    d(p1,b1) = 7      -> Interface
    d(p1,b2) = 20     -> nein
  => TCRalpha-Interfaceresiduen {1,2}, Peptid dazu {1,2}
  => TCRbeta-Interfaceresiduen  {1},   Peptid dazu {1}

pLDDT (B-Faktoren):
    TCRalpha Res 1..4 = 50, 80, 90, 100  -> CDR3alpha (Res 2-4) = 90.0
    TCRbeta  Res 1..4 = 10, 60, 70,  80  -> CDR3beta  (Res 2-4) = 70.0
"""

from __future__ import annotations

import json
import os

AA1TO3 = {
    "A": "ALA", "C": "CYS", "F": "PHE", "G": "GLY", "I": "ILE",
    "L": "LEU", "S": "SER", "W": "TRP",
}

EPITOPE = "GIL"
CDR3A = "AAW"
CDR3B = "SSF"

# Kette -> (Sequenz, [Koordinaten je Residuum], [B-Faktoren je Residuum])
BASE_CHAINS = {
    "A": ("GGGGGG",
          [(100.0, 0.0, float(3 * i)) for i in range(6)],
          [70.0] * 6),
    "C": ("GIL",
          [(0.0, 0.0, 0.0), (0.0, 0.0, 10.0), (0.0, 0.0, 20.0)],
          [85.0, 85.0, 85.0]),
    "D": ("CAAW",
          [(5.0, 0.0, 0.0), (5.0, 0.0, 10.0), (20.0, 0.0, 0.0), (20.0, 0.0, 10.0)],
          [50.0, 80.0, 90.0, 100.0]),
    "E": ("CSSF",
          [(0.0, 7.0, 0.0), (0.0, 20.0, 0.0), (0.0, 20.0, 10.0), (0.0, 20.0, 20.0)],
          [10.0, 60.0, 70.0, 80.0]),
}

# Zusatzkette fuer den 5-Ketten-Fall (B2M-Analogon), ebenfalls weit weg.
B2M_CHAIN = ("GGGG",
             [(-100.0, 0.0, float(3 * i)) for i in range(4)],
             [65.0] * 4)

# Reihenfolge der Ketten im Tokenraum = alphabetisch, wie bei AF3.
CHAIN_ORDER_4 = ["A", "C", "D", "E"]
CHAIN_ORDER_5 = ["A", "B", "C", "D", "E"]


def _chains(five=False):
    ch = dict(BASE_CHAINS)
    if five:
        ch["B"] = B2M_CHAIN
    order = CHAIN_ORDER_5 if five else CHAIN_ORDER_4
    return ch, order


def tokens(five=False):
    """[(chain, res_id)] in Tokenreihenfolge."""
    ch, order = _chains(five)
    out = []
    for c in order:
        seq = ch[c][0]
        out.extend((c, i + 1) for i in range(len(seq)))
    return out


def write_cif(path, five=False, far_tcr=False):
    """Schreibt eine mmCIF mit _atom_site-Loop.

    far_tcr=True schiebt beide TCR-Ketten auf x=500 — erzeugt ein **leeres
    Interface** fuer den Randfalltest.
    """
    ch, order = _chains(five)
    lines = [
        "data_SYNTH",
        "#",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
    ]
    aid = 0
    for c in order:
        seq, coords, bfs = ch[c]
        for i, (aa, xyz, bf) in enumerate(zip(seq, coords, bfs), start=1):
            x, y, z = xyz
            if far_tcr and c in ("D", "E"):
                x = x + 500.0
            aid += 1
            lines.append(
                f"ATOM {aid} C CA {AA1TO3[aa]} {c} {i} "
                f"{x:.3f} {y:.3f} {z:.3f} 1.00 {bf:.2f} {i} {c}"
            )
    lines.append("#")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_confidences(path, pae_blocks=None, five=False, base_pae=30.0):
    """Schreibt confidences.json.

    pae_blocks: Liste von (chain_i, res_i, chain_j, res_j, wert). Alles
    nicht Gesetzte bleibt auf base_pae, Diagonale auf 0.
    """
    tok = tokens(five)
    n = len(tok)
    idx = {t: i for i, t in enumerate(tok)}
    pae = [[base_pae] * n for _ in range(n)]
    for i in range(n):
        pae[i][i] = 0.0
    for ci, ri, cj, rj, val in (pae_blocks or []):
        pae[idx[(ci, ri)]][idx[(cj, rj)]] = float(val)

    ch, _ = _chains(five)
    conf = {
        "atom_chain_ids": [c for c, _ in tok],
        "atom_plddts": [
            ch[c][2][r - 1] for c, r in tok
        ],
        "pae": pae,
        "token_chain_ids": [c for c, _ in tok],
        "token_res_ids": [r for _, r in tok],
        "contact_probs": [[0.0] * n for _ in range(n)],
    }
    with open(path, "w") as fh:
        json.dump(conf, fh)


def write_record(root, name, seeds, five=False, far_tcr=False):
    """Legt einen Record mit mehreren Seeds an.

    seeds: dict seed_nr -> pae_blocks (Liste wie in write_confidences).
    """
    assert name.startswith("SYNTH_"), "fabrizierte Records brauchen SYNTH_-Praefix"
    rdir = os.path.join(root, name)
    for seed, blocks in sorted(seeds.items()):
        sd = f"seed-{seed}_sample-0"
        os.makedirs(os.path.join(rdir, sd), exist_ok=True)
        stem = f"{name}_{sd}"
        write_cif(os.path.join(rdir, sd, f"{stem}_model.cif"),
                  five=five, far_tcr=far_tcr)
        write_confidences(os.path.join(rdir, sd, f"{stem}_confidences.json"),
                          pae_blocks=blocks, five=five)
    return rdir


def write_records_csv(path, names, epitope=EPITOPE):
    """Recordtabelle im Format von immrep26_nettcrfold.csv (Teilmenge)."""
    with open(path, "w") as fh:
        fh.write("name,epitope_aa,A3,B3\n")
        for n in names:
            fh.write(f"{n},{epitope},{CDR3A},{CDR3B}\n")


# Hilfsbloecke fuer die Tests -------------------------------------------------
def alpha_blocks(fwd, rev):
    """Peptid{1,2} x TCRalpha{1,2}: Hinrichtung fwd, Rueckrichtung rev."""
    out = []
    for pr in (1, 2):
        for ar in (1, 2):
            out.append(("C", pr, "D", ar, fwd))
            out.append(("D", ar, "C", pr, rev))
    return out


def beta_blocks(fwd, rev):
    """Peptid{1} x TCRbeta{1}."""
    return [("C", 1, "E", 1, fwd), ("E", 1, "C", 1, rev)]
