#!/usr/bin/env python3
"""Labelfreie Sequenz- und Repertoirefeatures, je Epitop gerechnet.

Braucht nur die Sequenztabelle (`test.csv` der Organisatoren oder die
Recordtabelle): CDR3alpha, CDR3beta und die V/J-Gene. **Keine Labels.**

  nn1_tcr, knn3/5/10_tcr   Abstand zum naechsten bzw. Mittel ueber die k
                           naechsten Nachbarn desselben Epitops, klein = gut
  nn1_a, knn10_a, …        dasselbe nur auf der Alpha- bzw. Betakette
  cnt_tcr_r120             Zahl der Nachbarn unter Schwelle 120
  cnt24_tcr|a|b            Zahl der Nachbarn unter Schwelle 24
  freq_vpair               Anteil der Records desselben Epitops mit
                           identischem TRAV|TRBV-Paar, gross = gut
  freq_trav|trbv|traj|trbj Dasselbe je Einzelgen
  share_a|b                Zahl weiterer Records mit identischer CDR3
  lendev_a|b               Abweichung der CDR3-Laenge vom Epitop-Modus

Aminosaeure-Chemie (29.10.2026), ebenfalls labelfrei:

  aa_{hyd,chg,vol,pol,arom}_{a,b}   Mittel je Skala ueber die ganze CDR3
  aa_{hyd,vol,pol}tip_{a,b}         dasselbe nur ueber die Kontaktzone
  aa_netchg_{a,b}                   Nettoladung der CDR3 bei pH 7
  aa_chemdev_{a,b}                  Abstand zum Chemie-Konsens des Epitops,
                                    klein = passt zum Epitop
  aa_nn1_chem, aa_knn10_chem        Nachbarschaft im Eigenschaftsraum statt
                                    im BLOSUM-Raum
  aa_comp_{charge,hyd,vol}          Komplementaritaet CDR3 x Epitop

Zur Logik: das hier ist ein **Denoising**-Problem — ein Record ist echt,
wenn sein TCR den echten Bindern *dieses* Epitops gleicht. Die absolute
Zusammensetzung einer CDR3 traegt deshalb vermutlich wenig; die Arbeit
machen die *Abweichungs*- und *Komplementaritaets*-Felder. Die
Zusammensetzungsfelder stehen daneben, damit die Regression den Vergleich
selbst ziehen kann — nicht weil eine Richtung erwartet wird (siehe die
Anmerkung bei DIRECTION).

Die Distanz ist eine **Naeherung an tcrdist**, bewusst einfach gehalten:
BLOSUM62-Kosten je Position, Laengendifferenz als Luecke (4 je Position, an
der guenstigsten inneren Stelle), CDR3 dreifach gewichtet, 12 je abweichendem
V-Gen. Fuer das echte Verfahren siehe `scripts/tcrdist_features.py`
(tcrdist3, gewichtet CDR1/CDR2/CDR2.5 mit) — diese Datei ist der
installationsfreie Ersatz und der Vergleichsmassstab dafuer.

Beispiel:
    python3 scripts/seq_features.py --records <pfad>/test.csv \\
        --out <data>/seq_features.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
_B62 = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
_lines = _B62.strip().splitlines()
_hdr = _lines[0].split()
B62 = {r.split()[0]: dict(zip(_hdr, map(int, r.split()[1:]))) for r in _lines[1:]}

# Substitutionskosten: 0 bei Gleichheit, sonst 4 - BLOSUM, gedeckelt bei 4.
COST = np.zeros((21, 21))
for _i, _a in enumerate(AA):
    for _j, _b in enumerate(AA):
        COST[_i, _j] = 0 if _a == _b else min(4, 4 - B62[_a][_b])
IDX = {a: i for i, a in enumerate(AA)}

GAP_PENALTY = 4.0
V_MISMATCH = 12.0
CDR3_WEIGHT = 3.0

# --------------------------------------------------------------------------
# Aminosaeure-Chemie (29.10.2026)
# --------------------------------------------------------------------------
# Fuenf Standardskalen, je Rest. Bewusst etablierte Tabellen statt eigener
# Zahlen, damit jeder Wert nachschlagbar und jeder Test von Hand pruefbar
# bleibt.
#   hyd  Kyte-Doolittle-Hydropathie
#   chg  Nettoladung bei pH 7 (D,E = -1; K,R = +1; H = +0.1)
#   vol  Restvolumen in A^3 (Zamyatnin)
#   pol  Polaritaet (Grantham)
#   arom Aromat (F,W,Y = 1)
HYD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
       "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
       "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
       "Y": -1.3, "V": 4.2}
CHG = {a: 0.0 for a in AA}
CHG.update({"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1})
VOL = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8,
       "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6,
       "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8,
       "Y": 193.6, "V": 140.0}
POL = {"A": 8.1, "R": 10.5, "N": 11.6, "D": 13.0, "C": 5.5, "Q": 10.5,
       "E": 12.3, "G": 9.0, "H": 10.4, "I": 5.2, "L": 4.9, "K": 11.3,
       "M": 5.7, "F": 5.2, "P": 8.0, "S": 9.2, "T": 8.6, "W": 5.4,
       "Y": 6.2, "V": 5.9}
AROM = {a: 0.0 for a in AA}
AROM.update({"F": 1.0, "W": 1.0, "Y": 1.0})

SCALES = {"hyd": HYD, "chg": CHG, "vol": VOL, "pol": POL, "arom": AROM}
SCALE_ORDER = ("hyd", "chg", "vol", "pol", "arom")

# Skalen z-standardisiert ueber die 20 Reste, damit im Chemieraum keine
# Skala die anderen allein durch ihre Einheit dominiert (vol in A^3 gegen
# arom in 0/1).
def _zscale(table):
    values = np.array([table[a] for a in AA], dtype=float)
    sd = values.std()
    return (values - values.mean()) / (sd if sd > 0 else 1.0)


ZPROP = np.vstack([_zscale(SCALES[s]) for s in SCALE_ORDER]).T   # (20, 5)

# Chemie-Kostenmatrix fuer die Nachbarschaftsrechnung: euklidischer Abstand
# der z-standardisierten Eigenschaftsvektoren, linear auf [0, 4] skaliert —
# dieselbe Spanne wie die BLOSUM-Kosten oben, damit GAP_PENALTY, V_MISMATCH
# und CDR3_WEIGHT unveraendert weiterverwendet werden koennen.
_d = np.linalg.norm(ZPROP[:, None, :] - ZPROP[None, :, :], axis=-1)
COST_CHEM = np.zeros((21, 21))
COST_CHEM[:20, :20] = 4.0 * _d / _d.max()
np.fill_diagonal(COST_CHEM, 0.0)

# Die konservierten Enden der CDR3 (C-A-S… bzw. …F) beruehren das Peptid
# nicht; die Kontaktzone ist die Schleifenmitte. Fenster wie in
# cdr3_distance: ab dem dritten Rest von vorn, bis zwei vor dem Ende.
TIP_START, TIP_END = 3, 2


def tip(seq):
    """Kontaktzone der CDR3. Zu kurze Schleifen geben die ganze Sequenz."""
    inner = seq[TIP_START:len(seq) - TIP_END]
    return inner if inner else seq


def profile(seq, scales=SCALE_ORDER):
    """Mittelwert je Skala ueber die Sequenz. Leer -> nan."""
    residues = [c for c in seq if c in SCALES["hyd"]]
    if not residues:
        return np.full(len(scales), np.nan)
    return np.array([np.mean([SCALES[s][c] for c in residues]) for s in scales])


def net_charge(seq):
    return float(sum(CHG.get(c, 0.0) for c in seq))


def zprofile(seq):
    """Profil im z-standardisierten Raum — fuer Abstaende vergleichbar."""
    idx = [IDX[c] for c in seq if c in IDX and IDX[c] < 20]
    if not idx:
        return np.full(len(SCALE_ORDER), np.nan)
    return ZPROP[idx].mean(axis=0)

ALIASES = {
    "id": ["tcr_id", "name", "record_id"],
    "epitope": ["epitope_aa", "epitope"],
    "cdr3_a": ["cdr3_alpha_aa", "A3", "cdr3a"],
    "cdr3_b": ["cdr3_beta_aa", "B3", "cdr3b"],
    "trav": ["TRAV_IMGT", "TRAV_vdjdb", "TRAV"],
    "trbv": ["TRBV_IMGT", "TRBV_vdjdb", "TRBV"],
    "traj": ["TRAJ_IMGT", "TRAJ_vdjdb", "TRAJ"],
    "trbj": ["TRBJ_IMGT", "TRBJ_vdjdb", "TRBJ"],
}
# Netzwerkradien auf der eigenen Distanz. Dasselbe Raster wie in
# tcrdist_features.py (dort auf der echten tcrdist3-Distanz); ein Test haelt
# die beiden Raster deckungsgleich. Es wird **immer das ganze Raster**
# gerechnet, nicht ein ausgewaehlter Radius: die Distanzmatrix ist der teure
# Teil und steht schon, jeder weitere Radius ist ein Schwellenvergleich
# darauf. Begruendung fuer das Nicht-Auswaehlen: docs/FEATUREWAHL.md,
# Abschnitt 9, und docs/RADIUS_UND_CHEMIE.md.
NET_RADII = (40, 60, 80, 90, 100, 120, 150, 180, 200, 240)
RADIUS_FEATURES = [f"cnt_tcr_r{r}" for r in NET_RADII]   # enthaelt cnt_tcr_r120

FEATURES = (["nn1_tcr", "knn3_tcr", "knn5_tcr", "knn10_tcr", "cnt24_tcr"]
            + RADIUS_FEATURES
            + [f"{p}_{c}" for c in "ab" for p in ("nn1", "knn3", "knn5", "knn10", "cnt24")]
            + ["freq_vpair", "freq_trav", "freq_trbv", "freq_traj", "freq_trbj",
               "share_a", "share_b", "lendev_a", "lendev_b"])

# Chemiefeatures (29.10.2026). Drei Gruppen, absichtlich getrennt gehalten:
#   1. Zusammensetzung    Mittelwert je Skala, ganze Schleife und Kontaktzone
#   2. Abweichung         Abstand zum Chemie-Konsens des Epitops, und
#                         Nachbarschaft im Chemieraum
#   3. Komplementaritaet  Wechselwirkung CDR3 x Epitop
# Alles labelfrei und je Epitop gerechnet, wie die uebrigen Features.
AA_COMPOSITION = ([f"aa_{s}_{c}" for c in "ab" for s in SCALE_ORDER]
                  + [f"aa_{s}tip_{c}" for c in "ab" for s in ("hyd", "vol", "pol")]
                  + [f"aa_netchg_{c}" for c in "ab"])
AA_DEVIATION = ["aa_chemdev_a", "aa_chemdev_b", "aa_nn1_chem", "aa_knn10_chem"]
AA_COMPLEMENT = ["aa_comp_charge", "aa_comp_hyd", "aa_comp_vol"]
AA_FEATURES = AA_COMPOSITION + AA_DEVIATION + AA_COMPLEMENT
FEATURES = FEATURES + AA_FEATURES

# Richtung je Feature — gross = eher validierend. Von
# tests/test_feature_direction.py festgehalten.
DIRECTION = {f: ("lower_better" if f.startswith(("nn1", "knn", "lendev")) else "higher_better")
             for f in FEATURES}

# Abweichungen und Abstaende: klein = passt zum Epitop = eher validierend.
# Dieselbe Begruendung wie bei lendev und nn1.
for _f in AA_DEVIATION + AA_COMPLEMENT:
    DIRECTION[_f] = "lower_better"

# WICHTIG, zur Richtung der Zusammensetzungsfeatures (AA_COMPOSITION):
# Fuer "mittlere Hydropathie der CDR3beta" gibt es **keine** biologische
# Vorzeichenerwartung — anders als bei einer Distanz. Die Eintraege stehen
# deshalb per **Konvention** auf higher_better. Das ist unschaedlich: die
# Rangnormalisierung ist monoton und die L2-Regression lernt das Vorzeichen
# im Koeffizienten. Betroffen ist nur der Einzelfeature-Bericht (A2-Stil),
# und dort ist ein AUROC < 0.5 genau die Aussage "Konvention umgekehrt" —
# also informativ, nicht falsch. Das unterscheidet diese Felder von dem
# Vorzeichenfehler am 23.10. (knn10_tcr, -0.11 AUROC): dort war die Richtung
# inhaltlich bekannt und wurde verletzt.


def _radius_tag(radius):
    """120.0 -> '120', 97.5 -> '97p5'. Spaltennamen bleiben CSV-tauglich."""
    if float(radius).is_integer():
        return str(int(radius))
    return str(radius).replace(".", "p")


def encode(seq):
    return np.array([IDX.get(c, 20) for c in seq], dtype=int)


def cdr3_distance(a, b, cost=None):
    """Substitutionskosten mit einer Luecke an der guenstigsten inneren Stelle.

    Die Luecke wandert nur zwischen dem dritten Rest von vorn und dem
    zweiten von hinten: die Enden der CDR3 sind konserviert (C… bzw. …F),
    dort eine Luecke zu setzen waere biologisch unsinnig.

    `cost` waehlt die Kostenmatrix: Default `COST` (BLOSUM62) wie bisher,
    `COST_CHEM` rechnet dieselbe Geometrie im Eigenschaftsraum.
    """
    if cost is None:
        cost = COST
    if len(a) < len(b):
        a, b = b, a
    gap = len(a) - len(b)
    if gap == 0:
        return float(cost[a, b].sum())
    if len(b) < 6:
        return GAP_PENALTY * gap + float(cost[a[:len(b)], b].sum())
    best = None
    for pos in range(3, len(b) - 2 + 1):
        padded = np.concatenate([b[:pos], np.full(gap, -1), b[pos:]])
        mask = padded >= 0
        d = float(cost[a[mask], padded[mask]].sum())
        if best is None or d < best:
            best = d
    return GAP_PENALTY * gap + best


def pairwise(seqs, cost=None):
    enc = [encode(s) for s in seqs]
    n = len(enc)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = cdr3_distance(enc[i], enc[j], cost)
    return D


def neighbour_stats(D, prefix, out, ks=(3, 5, 10), radius=24.0):
    X = D.copy()
    np.fill_diagonal(X, np.inf)
    S = np.sort(X, axis=1)
    out[f"nn1_{prefix}"] = S[:, 0]
    for k in ks:
        out[f"knn{k}_{prefix}"] = S[:, :min(k, S.shape[1])].mean(axis=1)
    out[f"cnt24_{prefix}"] = (X <= radius).sum(axis=1).astype(float)


def detect(fieldnames, role, override):
    if override:
        return override
    lower = {c.strip().lower(): c for c in fieldnames}
    for cand in ALIASES[role]:
        if cand.lower() in lower:
            return lower[cand.lower()]
    sys.exit(f"Spalte fuer {role} nicht gefunden. Versucht: {ALIASES[role]}")


def gene(value):
    """IMGT-Name ohne Allel-Suffix: TRAV12-2*01 -> TRAV12-2."""
    return str(value or "").strip().split("*")[0]


def build(rows, cols, threshold=120.0):
    by_epitope = {}
    for r in rows:
        by_epitope.setdefault(r[cols["epitope"]].strip().upper(), []).append(r)

    result = {}
    for epitope, group in sorted(by_epitope.items()):
        n = len(group)
        out = {}
        a_seqs = [r[cols["cdr3_a"]].strip().upper() for r in group]
        b_seqs = [r[cols["cdr3_b"]].strip().upper() for r in group]
        Da, Db = pairwise(a_seqs), pairwise(b_seqs)
        trav = [gene(r[cols["trav"]]) for r in group]
        trbv = [gene(r[cols["trbv"]]) for r in group]
        va = (np.array(trav)[:, None] != np.array(trav)[None, :]) * V_MISMATCH
        vb = (np.array(trbv)[:, None] != np.array(trbv)[None, :]) * V_MISMATCH
        D = CDR3_WEIGHT * (Da + Db) + va + vb

        neighbour_stats(D, "tcr", out)
        neighbour_stats(Da, "a", out)
        neighbour_stats(Db, "b", out)
        X = D.copy()
        np.fill_diagonal(X, np.inf)
        # Ganzes Radienraster, nicht ein gewaehlter Radius.
        for r in NET_RADII:
            out[f"cnt_tcr_r{r}"] = (X <= r).sum(axis=1).astype(float)

        pair = [f"{x}|{y}" for x, y in zip(trav, trbv)]
        for name, values in (("vpair", pair), ("trav", trav), ("trbv", trbv),
                             ("traj", [gene(r[cols["traj"]]) for r in group]),
                             ("trbj", [gene(r[cols["trbj"]]) for r in group])):
            counts = Counter(values)
            out[f"freq_{name}"] = np.array([counts[v] / n for v in values])

        for name, seqs in (("a", a_seqs), ("b", b_seqs)):
            counts = Counter(seqs)
            out[f"share_{name}"] = np.array([counts[s] - 1.0 for s in seqs])
            lengths = np.array([len(s) for s in seqs], dtype=float)
            mode = Counter(lengths).most_common(1)[0][0]
            out[f"lendev_{name}"] = np.abs(lengths - mode)

        # ---------------- Aminosaeure-Chemie (29.10.2026) ----------------
        # 1. Zusammensetzung je Kette: Mittel je Skala ueber die ganze
        #    Schleife, zusaetzlich nur ueber die Kontaktzone, dazu die
        #    Nettoladung (Summe, nicht Mittel — physikalisch ist die
        #    Gesamtladung die relevante Groesse).
        tips = {"a": [tip(s) for s in a_seqs], "b": [tip(s) for s in b_seqs]}
        for chain, seqs in (("a", a_seqs), ("b", b_seqs)):
            P = np.vstack([profile(s) for s in seqs])
            for k, scale in enumerate(SCALE_ORDER):
                out[f"aa_{scale}_{chain}"] = P[:, k]
            T = np.vstack([profile(t) for t in tips[chain]])
            for scale in ("hyd", "vol", "pol"):
                out[f"aa_{scale}tip_{chain}"] = T[:, SCALE_ORDER.index(scale)]
            out[f"aa_netchg_{chain}"] = np.array([net_charge(s) for s in seqs])

            # 2a. Abweichung vom Chemie-Konsens *dieses* Epitops, im
            #     z-standardisierten Raum der Kontaktzonen. Labelfrei: der
            #     Konsens ist der Mittelwert ueber alle Records des Epitops,
            #     positive und negative gleichermassen — genau wie bei
            #     lendev und den knn-Features.
            Z = np.vstack([zprofile(t) for t in tips[chain]])
            consensus = np.nanmean(Z, axis=0)
            out[f"aa_chemdev_{chain}"] = np.linalg.norm(Z - consensus, axis=1)

        # 2b. Nachbarschaft im Chemieraum: dieselbe Geometrie, dieselben
        #     Sequenzen, nur COST_CHEM statt BLOSUM62. So isoliert der
        #     Vergleich mit nn1_tcr/knn10_tcr genau die Kostenmatrix und
        #     nicht noch die Fensterwahl. Kostet zwei weitere O(n^2)-Laeufe
        #     je Epitop, also etwa doppelte Laufzeit dieses Skripts.
        Dchem = (CDR3_WEIGHT * (pairwise(a_seqs, COST_CHEM)
                                + pairwise(b_seqs, COST_CHEM)) + va + vb)
        Xc = Dchem.copy()
        np.fill_diagonal(Xc, np.inf)
        Sc = np.sort(Xc, axis=1)
        out["aa_nn1_chem"] = Sc[:, 0]
        out["aa_knn10_chem"] = Sc[:, :min(10, Sc.shape[1])].mean(axis=1)

        # 3. Komplementaritaet CDR3 x Epitop. Eine reine Epitopeigenschaft
        #    waere innerhalb eines Epitops konstant und unter der
        #    Rangnormalisierung (M3) wertlos; nur die Wechselwirkung variiert.
        #    Der Betrag ist in der CDR3-Groesse nicht monoton, die Rangfolge
        #    unterscheidet sich also wirklich von der des reinen CDR3-Werts.
        ep_prof = profile(epitope)
        ep_hyd = ep_prof[SCALE_ORDER.index("hyd")]
        ep_vol = ep_prof[SCALE_ORDER.index("vol")]
        total_charge = out["aa_netchg_a"] + out["aa_netchg_b"]
        out["aa_comp_charge"] = np.abs(total_charge + net_charge(epitope))
        out["aa_comp_hyd"] = np.abs(
            0.5 * (out["aa_hydtip_a"] + out["aa_hydtip_b"]) - ep_hyd)
        out["aa_comp_vol"] = np.abs(
            0.5 * (out["aa_voltip_a"] + out["aa_voltip_b"]) - ep_vol)

        for i, r in enumerate(group):
            result[r[cols["id"]].strip()] = {"epitope": epitope,
                                             **{f: float(out[f][i]) for f in FEATURES}}
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True, help="Sequenztabelle (z.B. test.csv)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threshold", type=float, default=120.0,
                    help="Nur noch fuer Rueckwaertskompatibilitaet; es wird immer das ganze Raster NET_RADII gerechnet (Default: %(default)s)")
    for role in ALIASES:
        ap.add_argument(f"--col-{role.replace('_', '-')}", default=None)
    a = ap.parse_args(argv)

    with open(a.records, newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        fields = reader.fieldnames or []
    if not rows:
        sys.exit(f"Eingabe ist leer: {a.records}")
    cols = {role: detect(fields, role, getattr(a, f"col_{role}")) for role in ALIASES}
    print("Spaltenzuordnung: " + ", ".join(f"{r}<-{c}" for r, c in cols.items()))

    feats = build(rows, cols, a.threshold)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["record_id", "epitope", *FEATURES])
        w.writeheader()
        for rid, values in feats.items():
            w.writerow({"record_id": rid, **values})
    print(f"{len(feats)} Records geschrieben nach {a.out}")

    empty = [f for f in FEATURES
             if len({round(v[f], 9) for v in feats.values()}) <= 1]
    if empty:
        print(f"WARNUNG: konstante Spalten (nicht verwendbar): {empty}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
