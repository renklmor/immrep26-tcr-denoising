#!/usr/bin/env python3
"""Geometrische Features aus den `model.cif` — **keine Konfidenzen**.

Warum das ueberhaupt einen Clusterjob rechtfertigt (K7 verlangt diese
Begruendung vor jedem Job): alles Konfidenzbasierte steckt in der 14.7-MB-
Metriktabelle und laeuft lokal. **Koordinaten stehen dort nicht.** Jede Groesse
hier — Winkel, Kontakte, Flaeche, Tiefe — braucht die Atompositionen, und die
gibt es nur in `model.cif` auf dem Cluster. Das ist der Unterschied zum
Fehlgriff vom 20.10., wo 12.7 GB fuer eine Metrik gelesen wurden, die E7
schon verworfen hatte: `confidences.json` wird hier **nicht** angefasst, nur
die `.cif`, und nur die des **einen gewaehlten Seeds** statt aller drei.

Die Frage dahinter ist nicht „noch ein Konfidenzmass", sondern: **sagt die
Form des Komplexes etwas, das die Konfidenz nicht sagt?** AF3-Konfidenzen
sind als Familie ausgereizt — 19 Features so gut wie das beste einzelne
(FEATUREWAHL, Abschnitt 9), und die Publikation findet dasselbe
(Figure S4B). Geometrie ist die einzige Groesse aus denselben Dateien, die
nicht aus demselben Netzkopf stammt.

**Das Entscheidungskriterium steht vorab:** ist |Spearman| zu `minpae_paper`
unter etwa 0.3, ist es neue Information und das Teilmodell lohnt, auch wenn
es allein schwach rankt. Darueber ist es eine Umschreibung der Konfidenz und
wird verworfen. Gerechnet von `scripts/geometry_report.py`.

Features
--------
Kreuzungswinkel (Rudolph/Garcia-Konvention, hier numerierungsfrei):

  cross_angle          Winkel des Vektors CDR3a-Zentroid -> CDR3b-Zentroid
                       gegen die Achse der grubenbildenden MHC-Helices, in
                       der Ebene der Grube. **Vorzeichenbehaftet,
                       (-180, 180]** — nicht auf 0-180 gefaltet, weil das
                       die umgekehrte Andockpolaritaet mit der kanonischen
                       verwechseln wuerde (siehe `crossing_angle`). Negative
                       Werte sind also erwartbar und kein Fehler
  cross_angle_dev      Winkelabstand zu CANON **mit Umlauf**, 0-180, CANON
                       per --canon-angle (45). Eine Pose bei -16 Grad ist
                       von +45 damit 61 Grad entfernt, nicht 29 — genau so
                       gewollt: umgekehrte Polaritaet ist weit von
                       kanonisch, nicht nah dran
  cross_angle_helixnum dasselbe mit der **numerierungsbasierten** Helixachse
                       (--helix1/--helix2) als Gegenprobe
  tcr_tilt             Erhebung desselben Vektors aus der Grubenebene heraus

Kontakte (Schweratome, < --contact-cutoff, Default 5 A):

  n_contacts_cdr3a_pep, n_contacts_cdr3b_pep, n_contacts_cdr3_pep
  n_res_cdr3a_pep, n_res_cdr3b_pep       beteiligte CDR3-Residuen
  n_contacts_tcr_pep, n_contacts_tcr_mhc ganze TCR-Ketten

Vergrabene Oberflaeche (Shrake-Rupley, Zweikoerper, Probe 1.4 A):

  bsa_tcra_pep, bsa_tcrb_pep, bsa_tcr_pep   Summe beider Seiten, A^2
  bsa_cdr3_pep                              nur die CDR3-Schleifen
  pep_burial_frac   vom TCR vergrabener Anteil der Peptidoberflaeche

Eindringtiefe in die Peptidfurche:

  pen_depth_a, pen_depth_b   Rand der Helices minus tiefstes CDR3-Schweratom
                             entlang der Grubennormale. Positiv = die
                             Schleifenspitze reicht unter den Rand
  pen_depth_max              das tiefere der beiden
  pen_atoms_a, pen_atoms_b   CDR3-Schweratome unterhalb des Randes

Kontaktchemie der beruehrenden Residuenpaare (30.10.2026). Nicht zu
verwechseln mit den `aa_*`-Spalten aus `seq_features.py`: die mitteln ueber
die **ganze** Schleife und kennen keine Koordinaten, diese hier mitteln
ueber die Paare, die sich **wirklich beruehren**:

  cc_hyd               Mittel von HYD(cdr3) * HYD(peptid) ueber alle
                       Kontaktpaare. Gross = hydrophob an hydrophob
  cc_charge            Mittel von -CHG * CHG. Gross = entgegengesetzt
                       geladen, also Bruecke moeglich
  n_saltbridge         geladene Paare mit Gegenvorzeichen unter
                       --salt-cutoff (4 A). Histidin zaehlt hier nicht
  saltbridge_frac      dasselbe je Kontaktpaar
  frac_apolar_contacts Anteil C-C unter allen Atomkontakten
  n_res_pairs          Zahl der Kontakt-Residuenpaare (Normierungsgroesse,
                       ohne Richtung)

**Abgrenzung, die in die Arbeit gehoert:** das ist *keine* gelernte
Kontaktenergie. `ENTSCHEIDUNGEN.md` schliesst TCRen und Verwandte aus, weil die bei
IMMREP25 die AF3-Scores signifikant verschlechtert haben. Hier wird
gezaehlt und gemittelt, nicht eine Energiefunktion aufaddiert.

Peptid- gegen MHC-getragen:

  pep_mhc_ratio        Kontakte(TCR,Peptid) / (Peptid + MHC), ganze Ketten
  pep_mhc_ratio_cdr3   dasselbe nur fuer die CDR3-Schleifen
  pep_mhc_ratio_alpha, pep_mhc_ratio_beta   je Kette

Seedwahl
--------
`--seed-select minpae_paper` (Default) nimmt pro Record den Seed mit dem
kleinsten `minpae_paper` aus `collected_af3metrics.csv` — also E8/E16: beste
Pose nach der Primaermetrik, bei PAE der kleinste Rohwert. Der gewaehlte
Seed steht als `seed_selected` in der Ausgabe, damit die Geometrie **auf
derselben Pose** sitzt wie die Konfidenzfeatures des Einreichungsmodells.
Ohne Metriktabelle faellt die Wahl auf `--seed-select first` zurueck; das ist
dann zu melden, nicht zu verschweigen.

Richtungen
----------
`DIRECTION` steht hier und nur hier (die Lehre aus K12: eine falsche
Richtung kostete 0.11 AUROC ohne Fehlermeldung). Die rohen Winkel stehen
**absichtlich nicht** darin: sie sind nicht monoton, nur ihre Abweichung vom
kanonischen Bereich ist als Ranker interpretierbar. Sie bleiben in der CSV
fuer die Plots.

Aufruf (auf dem Cluster, immer via sbatch — der Login-Knoten kann kein
numpy):

    sbatch jobs/geometry.sbatch

    python3 scripts/af3_geometry.py \\
        --struct-root <.../json_unpairedMSA_onqueryTemplate> \\
        --records     <.../immrep26_nettcrfold.csv> \\
        --metrics     <.../collected_af3metrics.csv> \\
        --out         <arbeitsverzeichnis>/geometry.csv
"""
from __future__ import annotations

import argparse
import ast
import csv
import importlib.util
import math
import os
import re
import sys
import time

import numpy as np

# --------------------------------------------------------------------------
# Richtungen. Begruendung je Feature, weil keine davon gemessen ist —
# alle [vermutet], vor der Auswertung festgelegt, nicht danach gedreht.
# --------------------------------------------------------------------------
DIRECTION = {
    # Naeher am kanonischen Bereich = eher ein Komplex, den die Natur so
    # baut. Die kanonische Lage ist [belegt] (Rudolph/Garcia), die Annahme
    # „kanonisch = eher validierend" ist unsere.
    "cross_angle_dev": "lower_better",
    # Mehr Kontakt und mehr vergrabene Flaeche = festere Einbettung.
    "n_contacts_cdr3a_pep": "higher_better",
    "n_contacts_cdr3b_pep": "higher_better",
    "n_contacts_cdr3_pep": "higher_better",
    "n_res_cdr3a_pep": "higher_better",
    "n_res_cdr3b_pep": "higher_better",
    "n_contacts_tcr_pep": "higher_better",
    "bsa_tcra_pep": "higher_better",
    "bsa_tcrb_pep": "higher_better",
    "bsa_tcr_pep": "higher_better",
    "bsa_cdr3_pep": "higher_better",
    "pep_burial_frac": "higher_better",
    # Tiefer in der Furche = die Schleife liest das Peptid, statt darueber
    # zu liegen.
    "pen_depth_a": "higher_better",
    "pen_depth_b": "higher_better",
    "pen_depth_max": "higher_better",
    "pen_atoms_a": "higher_better",
    "pen_atoms_b": "higher_better",
    # Peptidzentriert = spezifisch; MHC-getragen = koennte jedes Peptid sein.
    # Das ist die inhaltlich interessanteste Richtung dieses Satzes.
    "pep_mhc_ratio": "higher_better",
    "pep_mhc_ratio_cdr3": "higher_better",
    "pep_mhc_ratio_alpha": "higher_better",
    "pep_mhc_ratio_beta": "higher_better",
    # Kontaktchemie (30.10.2026). Alle vier [vermutet] und hier festgelegt,
    # bevor eine Zahl vorliegt. Begruendung je Feature:
    #   cc_hyd      hydrophob an hydrophob = trockene, feste Packung
    #   cc_charge   entgegengesetzte Ladung = Salzbruecke moeglich
    #   n_saltbridge/_frac  dasselbe gezaehlt statt gemittelt
    #   frac_apolar_contacts  apolarer Kern an der Grenzflaeche
    "cc_hyd": "higher_better",
    "cc_charge": "higher_better",
    "n_saltbridge": "higher_better",
    "saltbridge_frac": "higher_better",
    "frac_apolar_contacts": "higher_better",
}

# Van-der-Waals-Radien (Bondi 1964), wie in Shrake-Rupley ueblich. AF3
# schreibt keine Wasserstoffe, der H-Eintrag ist nur Vorsorge.
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.20,
       "P": 1.80, "SE": 1.90}
VDW_DEFAULT = 1.70

# Kyte-Doolittle, auf [-1, 1] skaliert (/4.5). Nur zum Mitteln ueber
# Kontaktpaare — kein Schwellenwert haengt daran.
KD_HYD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
          "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
          "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
          "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
HYD = {k: v / 4.5 for k, v in KD_HYD.items()}

# Formale Ladung bei pH 7.4. Histidin partiell — pKa der Seitenkette liegt
# bei 6.0, im Komplexinneren aber oft verschoben; 0.1 statt 0 oder 1 ist
# die vorsichtige Wahl und steht hier als [entschieden].
CHG = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}

_NAN = re.compile(r"\b(nan|inf|-inf|NaN|Infinity)\b")

# Kettenreihenfolge der positionellen Matrizen: alphabetisch nach Chain-ID.
# [gemessen] ENTSCHEIDUNGEN.md K3/minpae_paper.py — A=MHCa, C=Peptid, D=TRA, E=TRB.
ROLE_INDEX = {"mhc": 0, "peptide": 1, "tra": 2, "trb": 3}


def _import_af3_score():
    """mmCIF-Parser und Kettenzuordnung aus af3_score.py wiederverwenden.

    Nicht abschreiben: die Kettenzuordnung ueber Sequenzgleichheit ist der
    Teil, der in K3 ausdruecklich *nicht* auf die Konvention vertraut, und
    sie hat genau einen Record korrekt verweigert, naemlich den mit
    zeichengleichem CDR3alpha und CDR3beta. Eine zweite
    Kopie davon waere die naechste stille Fehlerquelle.
    """
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "af3_score.py")
    spec = importlib.util.spec_from_file_location("af3_score", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"af3_score.py nicht ladbar: {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --------------------------------------------------------------------------
# Shrake-Rupley
# --------------------------------------------------------------------------
def sphere_points(n):
    """Gleichmaessig verteilte Punkte auf der Einheitskugel (Fibonacci)."""
    i = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi),
                     np.cos(phi)], axis=1)


def sasa_subset(xyz, radii, subset, probe=1.4, points=None):
    """SASA der Atome in `subset`, verdeckt von **allen** Atomen in `xyz`.

    Nur die Teilmenge wird gerechnet, die Verdeckung kommt aber aus dem
    ganzen Satz. Genau das macht die Differenzbildung exakt und billig: fuer
    die vergrabene Flaeche interessieren nur die Atome am Rand, ihre eigene
    Umgebung muss aber vollstaendig sein.
    """
    if points is None:
        points = sphere_points(192)
    n_pts = len(points)
    r_ext = radii + probe
    out = np.zeros(len(subset), dtype=np.float64)
    for k, i in enumerate(subset):
        ri = r_ext[i]
        d = np.linalg.norm(xyz - xyz[i], axis=1)
        # Nachbarn, deren erweiterte Kugel die eigene schneiden kann.
        near = np.flatnonzero((d < ri + r_ext) & (d > 0.0))
        test = xyz[i] + points * ri
        if len(near):
            d2 = ((test[:, None, :] - xyz[near][None, :, :]) ** 2).sum(-1)
            free = ~(d2 < (r_ext[near] ** 2)[None, :]).any(axis=1)
            acc = int(free.sum())
        else:
            acc = n_pts
        out[k] = 4.0 * math.pi * ri * ri * acc / n_pts
    return out


def buried_area(xyz_a, rad_a, xyz_b, rad_b, probe=1.4, points=None, margin=10.0):
    """Vergrabene Oberflaeche zwischen zwei Atomsaetzen, in A^2.

    Konvention: **Summe beider Seiten** (dSASA_A + dSASA_B). Die
    „Grenzflaeche" waere die Haelfte davon — welche Zahl gemeint ist, muss
    in der Arbeit dabeistehen, beide Konventionen sind verbreitet.

    Zweikoerper, also ohne MHC. Das ist die Groesse, nach der gefragt ist
    („an der TCR-Peptid-Grenzflaeche"), und sie ist unabhaengig davon, wie
    viel der MHC daneben verdeckt.
    """
    if len(xyz_a) == 0 or len(xyz_b) == 0:
        return float("nan"), float("nan"), float("nan")
    if points is None:
        points = sphere_points(192)
    both = np.vstack([xyz_a, xyz_b])
    rad_both = np.concatenate([rad_a, rad_b])
    na = len(xyz_a)

    def rand(x_self, x_other, cut):
        d = np.sqrt(((x_self[:, None, :] - x_other[None, :, :]) ** 2).sum(-1))
        return np.flatnonzero(d.min(axis=1) < cut)

    # Nur Randatome koennen dSASA != 0 haben. margin = 10 A liegt weit
    # ueber 2*probe + 2*r_max (= 6.4 A), die Auswahl ist also exakt, nicht
    # genaehert.
    sub_a = rand(xyz_a, xyz_b, margin)
    sub_b = rand(xyz_b, xyz_a, margin)
    if len(sub_a) == 0 or len(sub_b) == 0:
        return 0.0, 0.0, 0.0
    free_a = sasa_subset(xyz_a, rad_a, sub_a, probe, points)
    free_b = sasa_subset(xyz_b, rad_b, sub_b, probe, points)
    comp_a = sasa_subset(both, rad_both, sub_a, probe, points)
    comp_b = sasa_subset(both, rad_both, sub_b + na, probe, points)
    d_a = float(max(0.0, (free_a - comp_a).sum()))
    d_b = float(max(0.0, (free_b - comp_b).sum()))
    return d_a + d_b, d_a, d_b


def total_sasa(xyz, radii, probe=1.4, points=None):
    return float(sasa_subset(xyz, radii, np.arange(len(xyz)), probe, points).sum())


# --------------------------------------------------------------------------
# Geometrie
# --------------------------------------------------------------------------
def heavy_mask(atoms):
    el = np.array([str(e).upper() for e in atoms["element"]], dtype=object)
    # AF3 schreibt type_symbol; fehlt es, ueber den Atomnamen behelfen.
    missing = el == ""
    if missing.any():
        el = el.copy()
        for i in np.flatnonzero(missing):
            el[i] = str(atoms["atom_name"][i])[:1].upper()
    return el != "H", el


def radii_for(el):
    return np.array([VDW.get(str(e).upper(), VDW_DEFAULT) for e in el],
                    dtype=np.float64)


def count_contacts(xyz_a, xyz_b, cutoff):
    """(Atompaare, Residuen-A-Indizes mit Kontakt) unter `cutoff`."""
    if len(xyz_a) == 0 or len(xyz_b) == 0:
        return 0, np.zeros(0, dtype=bool)
    d2 = ((xyz_a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(-1)
    close = d2 < cutoff * cutoff
    return int(close.sum()), close.any(axis=1)


def residue_pairs(xyz_a, res_a, xyz_b, res_b, cutoff):
    """Residuenpaare mit mindestens einem Schweratompaar unter `cutoff`.

    Rueckgabe: Menge von (res_id_a, res_id_b). Das Paar zaehlt **einmal**,
    unabhaengig davon, wie viele Atompaare es tragen — sonst gewichten
    grosse Seitenketten die Chemie allein durch ihre Atomzahl.
    """
    if len(xyz_a) == 0 or len(xyz_b) == 0:
        return set()
    d2 = ((xyz_a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(-1)
    ia, ib = np.nonzero(d2 < cutoff * cutoff)
    return {(int(res_a[i]), int(res_b[j])) for i, j in zip(ia, ib)}


def contact_chemistry(xyz_a, res_a, aa_a, xyz_b, res_b, aa_b,
                      el_a, el_b, cutoff, salt_cutoff):
    """Chemie der tatsaechlich kontaktierenden Residuenpaare.

    Der Unterschied zu den Zusammensetzungsfeatures aus `seq_features.py`:
    dort wird ueber die ganze Schleife gemittelt, hier **nur ueber Paare,
    die sich wirklich beruehren**. Dafuer braucht es die Koordinaten, und
    genau das ist die Begruendung, warum es hier und nicht lokal steht.

    `cc_hyd` und `cc_charge` sind Produkte, keine Abstaende: gleichsinnig
    hydrophob gibt ein positives Produkt, entgegengesetzt geladen ein
    negatives — letzteres wird gedreht, damit bei beiden gross = guenstig
    gilt und die Richtung in DIRECTION einheitlich ist.
    """
    out = {}
    pairs = residue_pairs(xyz_a, res_a, xyz_b, res_b, cutoff)
    if not pairs:
        for k in ("cc_hyd", "cc_charge", "saltbridge_frac"):
            out[k] = float("nan")
        out["n_saltbridge"] = 0
        out["n_res_pairs"] = 0
    else:
        hyd, chg = [], []
        for ra, rb in pairs:
            a, b = aa_a.get(ra, "X"), aa_b.get(rb, "X")
            if a in HYD and b in HYD:
                hyd.append(HYD[a] * HYD[b])
            chg.append(-CHG.get(a, 0.0) * CHG.get(b, 0.0))
        out["cc_hyd"] = float(np.mean(hyd)) if hyd else float("nan")
        out["cc_charge"] = float(np.mean(chg)) if chg else float("nan")
        out["n_res_pairs"] = len(pairs)
        # Salzbruecken auf dem engeren Schnitt, nur geladene Paare mit
        # entgegengesetztem Vorzeichen. Histidin zaehlt hier NICHT mit
        # (0.1 < 0.5), anders als in cc_charge — eine Bruecke ist eine
        # Ja/Nein-Aussage und 0.1 Ladung tut es dafuer nicht.
        tight = residue_pairs(xyz_a, res_a, xyz_b, res_b, salt_cutoff)
        n_salt = 0
        for ra, rb in tight:
            qa = CHG.get(aa_a.get(ra, "X"), 0.0)
            qb = CHG.get(aa_b.get(rb, "X"), 0.0)
            if abs(qa) >= 0.5 and abs(qb) >= 0.5 and qa * qb < 0:
                n_salt += 1
        out["n_saltbridge"] = n_salt
        out["saltbridge_frac"] = n_salt / len(pairs)

    # Apolarer Anteil auf ATOM-Ebene: beide Partner Kohlenstoff. Hier ist
    # die Atomzahl die richtige Einheit, nicht das Residuum — gefragt ist,
    # wie trocken die Grenzflaeche ist.
    if len(xyz_a) == 0 or len(xyz_b) == 0:
        out["frac_apolar_contacts"] = float("nan")
        return out
    d2 = ((xyz_a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(-1)
    close = d2 < cutoff * cutoff
    n_tot = int(close.sum())
    if n_tot == 0:
        out["frac_apolar_contacts"] = float("nan")
        return out
    cc = (np.asarray(el_a) == "C")[:, None] & (np.asarray(el_b) == "C")[None, :]
    out["frac_apolar_contacts"] = float((close & cc).sum()) / n_tot
    return out


def principal_axis(xyz):
    """Laengsachse einer Punktwolke (erste Hauptkomponente, normiert)."""
    c = xyz - xyz.mean(axis=0)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    v = vt[0]
    return v / np.linalg.norm(v)


def groove_frame(mhc_xyz_groove, pep_xyz, pep_axis, tcr_xyz, helix_axis):
    """Orthonormales Grubensystem (x = Helixachse, z = Richtung zum TCR).

    Rueckgabe (origin, x, y, z). `origin` ist das Peptidzentrum, damit z = 0
    auf Peptidhoehe liegt und Eindringtiefen ein natuerliches Vorzeichen
    bekommen.

    **Das Vorzeichen der Achse ist der kritische Punkt.** Die SVD liefert
    eine beliebige der beiden Richtungen — ohne Festlegung waere derselbe
    Komplex je nach Rundung 45 oder 135 Grad, also ein Feature aus Rauschen.
    `x` wird deshalb an der Peptidrichtung N->C ausgerichtet, `z` zeigt zum
    TCR, und `y = z x x` liegt damit fest. Erst dadurch ist der Winkel
    ueberhaupt zwischen Records vergleichbar — und er unterscheidet dann
    auch die kanonische von der umgekehrten Andockpolaritaet, statt beide
    aufeinanderzufalten.
    """
    origin = pep_xyz.mean(axis=0)
    x = helix_axis / np.linalg.norm(helix_axis)
    if np.dot(x, pep_axis) < 0:
        x = -x
    up = tcr_xyz.mean(axis=0) - mhc_xyz_groove.mean(axis=0)
    z = up - np.dot(up, x) * x
    nz = np.linalg.norm(z)
    if nz < 1e-6:
        return None
    z = z / nz
    y = np.cross(z, x)
    return origin, x, y, z


def crossing_angle(vec, frame):
    """Vorzeichenbehafteter Winkel in der Grubenebene, plus Erhebung.

    Rueckgabe (-180, 180]. Die Faltung auf 0-180 wuerde die umgekehrte
    Polaritaet mit der kanonischen verwechseln.
    """
    _, x, y, z = frame
    vx, vy, vz = np.dot(vec, x), np.dot(vec, y), np.dot(vec, z)
    planar = math.hypot(vx, vy)
    if planar < 1e-9:
        return float("nan"), float("nan")
    ang = math.degrees(math.atan2(vy, vx))
    tilt = math.degrees(math.atan2(vz, planar))
    return ang, tilt


def angle_dev(ang, canon):
    """Winkelabstand zum kanonischen Wert, 0-180, mit Umlauf."""
    if ang != ang:
        return float("nan")
    d = abs(ang - canon) % 360.0
    return min(d, 360.0 - d)


# --------------------------------------------------------------------------
# Seedwahl aus der Metriktabelle
# --------------------------------------------------------------------------
def lit(cell):
    if not cell:
        return None
    try:
        return ast.literal_eval(_NAN.sub("None", cell))
    except (ValueError, SyntaxError):
        return None


def pair_min(matrix, i, j):
    """Kleinerer der beiden Richtungen eines Kettenpaars (E16)."""
    vals = []
    for a, b in ((i, j), (j, i)):
        try:
            v = matrix[a][b]
        except (IndexError, TypeError):
            continue
        try:
            f = float(v)
        except (TypeError, ValueError):
            continue
        if not math.isnan(f):
            vals.append(f)
    return min(vals) if vals else None


def load_seed_choice(path):
    """record -> gewaehlter `seed-N_sample-M` nach kleinstem minpae_paper.

    minpae_paper = min ueber {TCRa, TCRb} x {Peptid} von
    `chain_pair_pae_min`, Peptid-Lesart (K8, dort gegen die pMHC-Lesart
    gemessen und gewaehlt).

    **Gleichstaende deterministisch, seit 30.10.2026.** `chain_pair_pae_min`
    ist auf zwei Dezimalstellen gerundet, und [gemessen] haben **144 der
    2 645 Records** zwei oder drei Seeds mit demselben Minimum. Vorher
    gewann, wer in der Tabelle zuerst stand — zwei Tabellen mit gleichen
    Werten aber anderer Zeilenreihenfolge waehlten damit fuer **43 Records
    einen anderen Seed**, und die Geometrie sitzt dann auf einer anderen
    Pose. Gleiche Konfidenz heisst nicht gleiche Struktur.

    Tie-Break ist deshalb der **kleinste Seedname**, und zwar nach Zahl
    sortiert, nicht als Zeichenkette (sonst stuende seed-10 vor seed-2).
    Die Wahl selbst ist beliebig; entscheidend ist, dass sie nicht von der
    Eingabereihenfolge abhaengt.
    """
    best = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            rec = (row.get("pdb_id") or "").strip()
            sample = (row.get("sample_name") or "").strip()
            if not rec or not sample:
                continue
            m = lit(row.get("chain_pair_pae_min"))
            if m is None:
                continue
            vals = [v for v in (pair_min(m, ROLE_INDEX["peptide"], ROLE_INDEX[t])
                                for t in ("tra", "trb")) if v is not None]
            if not vals:
                continue
            v = min(vals)
            schluessel = (v, sample_sort_key(sample))
            if rec not in best or schluessel < best[rec][1]:
                best[rec] = (sample, schluessel, v)
    return ({k: v[0] for k, v in best.items()},
            {k: v[2] for k, v in best.items()})


def sample_sort_key(sample):
    """Sortierschluessel fuer `seed-N_sample-M`: die Zahlen, nicht der Text.

    Rein lexikografisch stuende `seed-10` vor `seed-2`. Unbekannte Formen
    kommen hinten und behalten ihre Textordnung, statt eine Ausnahme zu
    werfen — der Name stammt aus einem Verzeichnisnamen, nicht aus einer
    Festlegung von uns.
    """
    zahlen = tuple(int(x) for x in re.findall(r"\d+", sample))
    return (0, zahlen, sample) if zahlen else (1, (), sample)


# --------------------------------------------------------------------------
# ein Record
# --------------------------------------------------------------------------
def geometry_record(cif_path, rec, af3, args, points):
    atoms = af3.parse_cif_atoms(cif_path)
    seqs, res_order = af3.chain_sequences(atoms)
    roles = af3.identify_chains(seqs, rec["epitope_aa"], rec.get("A3"), rec.get("B3"))
    if not roles["mhc"]:
        raise ValueError("keine MHC-Kette im Modell")
    mhc = roles["mhc"][0]
    pep, tra, trb = roles["peptide"], roles["tra"], roles["trb"]

    hv, el = heavy_mask(atoms)
    rad = radii_for(el)
    ch = atoms["chain"]
    rid = atoms["res_id"]
    xyz = atoms["xyz"]

    def sel(chain, residues=None):
        m = hv & (ch == chain)
        if residues is not None:
            m = m & np.isin(rid, list(residues))
        return np.flatnonzero(m)

    i_pep, i_tra, i_trb, i_mhc = sel(pep), sel(tra), sel(trb), sel(mhc)

    # CDR3-Residuen ueber die Sequenzposition, wie in af3_score.py.
    def cdr3_residues(chain, cdr3):
        pos = seqs[chain].find(cdr3) if cdr3 else -1
        if pos < 0:
            return None
        return res_order[chain][pos:pos + len(cdr3)]

    cdr3a = cdr3_residues(tra, rec.get("A3"))
    cdr3b = cdr3_residues(trb, rec.get("B3"))
    if cdr3a is None or cdr3b is None:
        raise ValueError("CDR3 nicht in der Modellsequenz auffindbar")
    i_c3a, i_c3b = sel(tra, cdr3a), sel(trb, cdr3b)
    if len(i_c3a) == 0 or len(i_c3b) == 0:
        raise ValueError("CDR3 ohne Schweratome")

    out = {"chain_map": f"peptide={pep}|tra={tra}|trb={trb}|mhc={mhc}"}
    cut = args.contact_cutoff

    # --- Kontakte -------------------------------------------------------
    n_c3a, hit_a = count_contacts(xyz[i_c3a], xyz[i_pep], cut)
    n_c3b, hit_b = count_contacts(xyz[i_c3b], xyz[i_pep], cut)
    out["n_contacts_cdr3a_pep"] = n_c3a
    out["n_contacts_cdr3b_pep"] = n_c3b
    out["n_contacts_cdr3_pep"] = n_c3a + n_c3b
    out["n_res_cdr3a_pep"] = len(set(rid[i_c3a][hit_a].tolist())) if n_c3a else 0
    out["n_res_cdr3b_pep"] = len(set(rid[i_c3b][hit_b].tolist())) if n_c3b else 0

    n_ap, _ = count_contacts(xyz[i_tra], xyz[i_pep], cut)
    n_bp, _ = count_contacts(xyz[i_trb], xyz[i_pep], cut)
    n_am, _ = count_contacts(xyz[i_tra], xyz[i_mhc], cut)
    n_bm, _ = count_contacts(xyz[i_trb], xyz[i_mhc], cut)
    out["n_contacts_tcr_pep"] = n_ap + n_bp
    out["n_contacts_tcr_mhc"] = n_am + n_bm

    def ratio(a, b):
        return a / (a + b) if (a + b) > 0 else float("nan")

    out["pep_mhc_ratio"] = ratio(n_ap + n_bp, n_am + n_bm)
    out["pep_mhc_ratio_alpha"] = ratio(n_ap, n_am)
    out["pep_mhc_ratio_beta"] = ratio(n_bp, n_bm)
    n_c3m_a, _ = count_contacts(xyz[i_c3a], xyz[i_mhc], cut)
    n_c3m_b, _ = count_contacts(xyz[i_c3b], xyz[i_mhc], cut)
    out["n_contacts_cdr3_mhc"] = n_c3m_a + n_c3m_b
    out["pep_mhc_ratio_cdr3"] = ratio(n_c3a + n_c3b, n_c3m_a + n_c3m_b)

    # --- Kontaktchemie CDR3 x Peptid ------------------------------------
    # Beide CDR3-Schleifen zusammen: bei effektiv n = 5 Epitopen ist eine
    # Aufspaltung nach Kette nicht tragbar — das Argument hinter dem am
    # 23.10. aufgehobenen Drei-Feature-Deckel gilt weiter, auch ohne
    # Regelstatus: mehr Spalten als Epitope kauft Varianz. Die Spezifitaet
    # sitzt ohnehin an der CDR3-Peptid-Grenzflaeche als ganzer.
    aa_by_res = {}
    for c, r, rn in zip(ch, rid, atoms["res_name"]):
        aa_by_res.setdefault((c, int(r)), af3.AA3TO1.get(str(rn).upper(), "X"))
    aa_pep = {int(r): aa_by_res[(pep, int(r))] for r in res_order[pep]}
    # Residuen-IDs sind nur innerhalb einer Kette eindeutig. TRA und TRB
    # koennen dieselbe Nummer tragen, deshalb wird die CDR3-Seite mit einem
    # Kettenoffset versehen, bevor beide zusammengelegt werden.
    off = int(max(rid)) + 1
    i_c3 = np.concatenate([i_c3a, i_c3b])
    r_c3 = np.concatenate([rid[i_c3a], rid[i_c3b] + off]).astype(np.int64)
    aa_c3 = {int(r): aa_by_res[(tra, int(r))] for r in cdr3a}
    aa_c3.update({int(r) + off: aa_by_res[(trb, int(r))] for r in cdr3b})
    out.update(contact_chemistry(
        xyz[i_c3], r_c3, aa_c3, xyz[i_pep], rid[i_pep], aa_pep,
        el[i_c3], el[i_pep], cut, args.salt_cutoff))

    # --- vergrabene Flaeche ---------------------------------------------
    bsa_a, _, _ = buried_area(xyz[i_tra], rad[i_tra], xyz[i_pep], rad[i_pep],
                              args.probe, points)
    bsa_b, _, _ = buried_area(xyz[i_trb], rad[i_trb], xyz[i_pep], rad[i_pep],
                              args.probe, points)
    i_tcr = np.concatenate([i_tra, i_trb])
    bsa_t, _, d_pep = buried_area(xyz[i_tcr], rad[i_tcr], xyz[i_pep], rad[i_pep],
                                  args.probe, points)
    bsa_c3, _, _ = buried_area(xyz[i_c3], rad[i_c3], xyz[i_pep], rad[i_pep],
                               args.probe, points)
    out["bsa_tcra_pep"] = bsa_a
    out["bsa_tcrb_pep"] = bsa_b
    out["bsa_tcr_pep"] = bsa_t
    out["bsa_cdr3_pep"] = bsa_c3
    pep_free = total_sasa(xyz[i_pep], rad[i_pep], args.probe, points)
    out["sasa_pep_free"] = pep_free
    out["pep_burial_frac"] = (d_pep / pep_free) if pep_free > 0 else float("nan")

    # --- Grubensystem ---------------------------------------------------
    # Grubenbildende MHC-Residuen numerierungsfrei: Ca-Atome innerhalb
    # --groove-radius vom Peptid. Das sind genau die a1/a2-Helices, und es
    # funktioniert unabhaengig davon, ob die Kette als a1a2 oder als ganze
    # Ektodomaene modelliert ist.
    ca = hv & (atoms["atom_name"] == "CA")
    i_mhc_ca = np.flatnonzero(ca & (ch == mhc))
    if len(i_mhc_ca) < 8:
        raise ValueError("zu wenige MHC-Ca-Atome")
    d_to_pep = np.sqrt(((xyz[i_mhc_ca][:, None, :]
                         - xyz[i_pep][None, :, :]) ** 2).sum(-1)).min(axis=1)
    i_groove = i_mhc_ca[d_to_pep < args.groove_radius]
    out["n_groove_res"] = int(len(i_groove))
    if len(i_groove) < 8:
        raise ValueError(f"nur {len(i_groove)} grubenbildende Residuen")

    # Peptidrichtung N->C als Vorzeichengeber fuer die Achse.
    pep_ids = res_order[pep]
    pep_n = xyz[sel(pep, pep_ids[:2])].mean(axis=0)
    pep_c = xyz[sel(pep, pep_ids[-2:])].mean(axis=0)
    pep_axis = pep_c - pep_n
    if np.linalg.norm(pep_axis) < 1e-6:
        raise ValueError("Peptidrichtung nicht bestimmbar")

    axis = principal_axis(xyz[i_groove])
    frame = groove_frame(xyz[i_groove], xyz[i_pep], pep_axis, xyz[i_tcr], axis)
    if frame is None:
        raise ValueError("Grubennormale nicht bestimmbar")
    origin, fx, fy, fz = frame

    vec = xyz[i_c3b].mean(axis=0) - xyz[i_c3a].mean(axis=0)
    ang, tilt = crossing_angle(vec, frame)
    out["cross_angle"] = ang
    out["cross_angle_dev"] = angle_dev(ang, args.canon_angle)
    out["tcr_tilt"] = tilt

    # Gegenprobe mit der numerierungsbasierten Helixachse. Scheitert sie,
    # bleibt sie leer — sie entscheidet nichts, sie prueft nur.
    h1, h2 = args.helix1, args.helix2
    i_hel = np.flatnonzero(ca & (ch == mhc)
                           & (((rid >= h1[0]) & (rid <= h1[1]))
                              | ((rid >= h2[0]) & (rid <= h2[1]))))
    if len(i_hel) >= 8:
        hax = principal_axis(xyz[i_hel])
        frame2 = groove_frame(xyz[i_hel], xyz[i_pep], pep_axis, xyz[i_tcr], hax)
        ang2 = crossing_angle(vec, frame2)[0] if frame2 else float("nan")
        out["cross_angle_helixnum"] = ang2
        out["helix_axis_agree_deg"] = math.degrees(
            math.acos(min(1.0, abs(float(np.dot(axis, hax)))))
        )
    else:
        out["cross_angle_helixnum"] = float("nan")
        out["helix_axis_agree_deg"] = float("nan")

    # --- Eindringtiefe --------------------------------------------------
    # Rand der Grube = oberes Ende der flankierenden Helices entlang z.
    # 90. Perzentil statt Maximum, damit ein einzelner Ausreisser den Rand
    # nicht nach oben zieht.
    z_groove = (xyz[i_groove] - origin) @ fz
    rim = float(np.percentile(z_groove, 90))
    out["rim_z"] = rim
    for key, idx in (("a", i_c3a), ("b", i_c3b)):
        z = (xyz[idx] - origin) @ fz
        out[f"pen_depth_{key}"] = rim - float(z.min())
        out[f"pen_atoms_{key}"] = int((z < rim).sum())
        out[f"cdr3{key}_z_mean"] = float(z.mean())
    out["pen_depth_max"] = max(out["pen_depth_a"], out["pen_depth_b"])
    return out


# --------------------------------------------------------------------------
def read_records(path, epitopes=None):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    need = {"name", "epitope_aa", "A3", "B3"}
    missing = need - set(rows[0] if rows else {})
    if missing:
        sys.exit(f"Recordtabelle fehlen Spalten: {sorted(missing)}")
    if epitopes:
        rows = [r for r in rows if r["epitope_aa"] in epitopes]
    return rows


def _range(text):
    a, b = text.split("-")
    return int(a), int(b)


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--struct-root", required=True,
                   help="Verzeichnis mit einem Unterordner je Record")
    p.add_argument("--records", required=True, help="immrep26_nettcrfold.csv")
    p.add_argument("--metrics", default=None,
                   help="collected_af3metrics.csv fuer die Seedwahl")
    p.add_argument("--out", required=True)
    p.add_argument("--seed-select", choices=("minpae_paper", "first"),
                   default="minpae_paper",
                   help="E8/E16: beste Pose nach der Primaermetrik "
                        "(Default: %(default)s)")
    p.add_argument("--contact-cutoff", type=float, default=5.0,
                   help="Schweratomabstand fuer Kontakte, A (Default: %(default)s)")
    p.add_argument("--salt-cutoff", type=float, default=4.0,
                   help="Schweratomabstand fuer eine Salzbruecke, A "
                        "(Default: 4.0)")
    p.add_argument("--probe", type=float, default=1.4,
                   help="Loesungsmittelradius fuer die SASA, A")
    p.add_argument("--sphere-points", type=int, default=192,
                   help="Punkte je Atomkugel (Shrake-Rupley)")
    p.add_argument("--canon-angle", type=float, default=45.0,
                   help="Mitte des kanonischen Kreuzungswinkels, Grad")
    p.add_argument("--groove-radius", type=float, default=12.0,
                   help="Ca-Abstand zum Peptid, der eine MHC-Kette als "
                        "grubenbildend zaehlt, A")
    p.add_argument("--helix1", type=_range, default=(50, 85),
                   help="Residuenbereich a1-Helix fuer die Gegenprobe")
    p.add_argument("--helix2", type=_range, default=(138, 180),
                   help="Residuenbereich a2-Helix fuer die Gegenprobe")
    p.add_argument("--epitopes", default=None, help="kommagetrennt, filtert")
    p.add_argument("--limit", type=int, default=0, help="nur die ersten N (Probelauf)")
    args = p.parse_args(argv)

    af3 = _import_af3_score()
    points = sphere_points(args.sphere_points)
    eps = {e.strip() for e in args.epitopes.split(",")} if args.epitopes else None
    records = read_records(args.records, eps)

    seed_of, minpae_of = {}, {}
    if args.seed_select == "minpae_paper":
        if not args.metrics:
            sys.exit("--seed-select minpae_paper braucht --metrics")
        seed_of, minpae_of = load_seed_choice(args.metrics)
        print(f"Seedwahl aus {os.path.basename(args.metrics)}: "
              f"{len(seed_of)} Records mit minpae_paper")

    if args.limit:
        records = records[:args.limit]

    rows, fehler, ohne_metrik = [], [], []
    t0 = time.time()
    for n, rec in enumerate(records, 1):
        name = rec["name"]
        rdir = os.path.join(args.struct_root, name)
        if not os.path.isdir(rdir):
            fehler.append((name, "kein Strukturverzeichnis"))
            continue
        seeds = sorted(d for d in os.listdir(rdir)
                       if d.startswith("seed-") and "_sample-" in d)
        if not seeds:
            fehler.append((name, "kein seed-*_sample-*"))
            continue
        chosen = seed_of.get(name)
        fallback = 0
        if chosen not in seeds:
            if args.seed_select == "minpae_paper" and chosen is not None:
                fehler.append((name, f"gewaehlter Seed {chosen} fehlt auf der Platte"))
                continue
            # Kein Eintrag in der Metriktabelle. NICHT still auf seed-1
            # ausweichen: diese Records werden dann nach einer **anderen**
            # Regel gewaehlt als alle uebrigen und verstossen gegen die
            # Homogenitaetsregel. [gemessen 30.10.] betrifft genau die 3
            # Records, die mit dem Datenstand vom 23.10. dazukamen und in
            # `collected_af3metrics.csv` (2 642) fehlen, waehrend
            # `allresults_merged_expanded.csv` 2 645 hat.
            chosen = seeds[0]
            if args.seed_select == "minpae_paper":
                fallback = 1
                ohne_metrik.append(name)
        cif = os.path.join(rdir, chosen, f"{name}_{chosen}_model.cif")
        if not os.path.exists(cif):
            fehler.append((name, f"{chosen}: model.cif fehlt"))
            continue
        try:
            g = geometry_record(cif, rec, af3, args, points)
        except Exception as exc:
            fehler.append((name, f"{chosen}: {type(exc).__name__}: {exc}"))
            continue
        g["record_id"] = name
        g["epitope"] = rec["epitope_aa"]
        g["seed_selected"] = chosen.split("_")[0].replace("seed-", "")
        g["minpae_paper"] = minpae_of.get(name, float("nan"))
        g["seed_fallback"] = fallback
        rows.append(g)
        if n % 100 == 0:
            dt = time.time() - t0
            print(f"  {n}/{len(records)}  {dt:6.1f}s  "
                  f"{dt / n:5.2f}s/Record  Fehler: {len(fehler)}", flush=True)

    if not rows:
        sys.exit("ABBRUCH: kein einziger Record gerechnet.")

    lead = ["record_id", "epitope", "seed_selected", "seed_fallback",
            "minpae_paper", "chain_map"]
    rest = sorted(k for k in rows[0] if k not in lead)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=lead + rest, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"\n{len(rows)} Records geschrieben -> {args.out}")
    print(f"Laufzeit: {time.time() - t0:.0f}s")
    if ohne_metrik:
        print(f"\n*** {len(ohne_metrik)} Record(s) OHNE Metrikzeile — Seedwahl "
              f"fiel auf den ersten Seed zurueck, nicht auf minpae_paper.")
        print("    Das ist eine Abweichung von der Homogenitaetsregel. In der "
              "Ausgabe als seed_fallback=1 markiert;")
        print("    geometry_report.py weist sie aus. Namentlich:")
        for name in ohne_metrik[:25]:
            print(f"      {name}")
        if len(ohne_metrik) > 25:
            print(f"      ... und {len(ohne_metrik) - 25} weitere")

    if fehler:
        print(f"\n{len(fehler)} Record(s) ohne Geometrie:")
        for name, why in fehler[:25]:
            print(f"  {name}: {why}")
        if len(fehler) > 25:
            print(f"  ... und {len(fehler) - 25} weitere")
    # Leere Spalten melden, nicht durchlassen (die Lehre aus K8).
    leer = [k for k in rest
            if all((r.get(k) != r.get(k)) or r.get(k) is None for r in rows)]
    if leer:
        print(f"\nWARNUNG: vollstaendig leere Spalten: {leer}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
