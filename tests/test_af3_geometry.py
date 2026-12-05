#!/usr/bin/env python3
"""Geometriefeatures gegen einen von Hand nachrechenbaren Idealkomplex.

WARNUNG — FABRIZIERTE DATEN, Praefix `SYNTH_`. Nichts hiervon darf in eine
Auswertung oder in die Arbeit gelangen.

Warum dieser Test ausfuehrlich ist: `af3_geometry.py` laeuft auf dem Cluster
auf Dateien, die wir hier nicht haben. Falsche Geometrie faellt nicht auf —
sie liefert Zahlen, nur die falschen. Genau der Fehlermodus von K8
(`pick_pair` lieferte still `nan`) und K12 (falsche Featurerichtung, 0.11
AUROC ohne Meldung).

Der Idealkomplex
----------------
Ein Atom je Residuum, alles in A, alles ablesbar:

    Peptid   C   9 Res   (3.5*i - 14, 0, 0)          Achse = +x, N->C
    MHC      A   24 Res  zwei Helices (3.0*i - 16.5, +-8, 2)
    TCRa     D   CDR3 bei (-5, -5, 6), Rumpf hoeher
    TCRb     E   CDR3 bei (+5, +5, 6), Rumpf hoeher

Daraus folgt nachrechenbar:
    Grubenachse  = +x (Streuung 33 A in x gegen 16 in y)
    z            = +z (TCR liegt ueber dem MHC)
    y            = z x x = +y
    Vektor CDR3a->CDR3b = (10, 10, 0)  ->  Winkel atan2(10,10) = +45 Grad
    Rand der Helices (90. Perzentil von z) = 2
"""
from __future__ import annotations

import math
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))

import af3_geometry as ag  # noqa: E402

AA1TO3 = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
          "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
          "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
          "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR"}

EPITOPE = "GILGFVFTL"
CDR3A = "AAW"
CDR3B = "SSF"


def ideal_chains():
    """chain -> (Sequenz, [(x,y,z)]). Siehe Modulkopf."""
    pep = [(3.5 * i - 14.0, 0.0, 0.0) for i in range(9)]
    mhc, seq_m = [], ""
    for side in (+8.0, -8.0):
        for i in range(12):
            mhc.append((3.0 * i - 16.5, side, 2.0))
            seq_m += "G"
    # TCRalpha: Res1 = Rumpf, Res2-4 = CDR3 ("AAW") um (-5,-5,6)
    tra = [(-5.0, -5.0, 16.0),
           (-6.5, -5.0, 6.0), (-5.0, -5.0, 6.0), (-3.5, -5.0, 6.0)]
    # TCRbeta: Res1 = Rumpf, Res2-4 = CDR3 ("SSF") um (+5,+5,6)
    trb = [(5.0, 5.0, 16.0),
           (3.5, 5.0, 6.0), (5.0, 5.0, 6.0), (6.5, 5.0, 6.0)]
    return {"A": (seq_m, mhc), "C": (EPITOPE, pep),
            "D": ("C" + CDR3A, tra), "E": ("C" + CDR3B, trb)}


def write_cif(path, chains, rot=None, shift=None):
    lines = ["data_SYNTH", "#", "loop_",
             "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
             "_atom_site.label_atom_id", "_atom_site.label_comp_id",
             "_atom_site.label_asym_id", "_atom_site.label_seq_id",
             "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
             "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
             "_atom_site.auth_seq_id", "_atom_site.auth_asym_id"]
    aid = 0
    for c in ("A", "C", "D", "E"):
        seq, coords = chains[c]
        for i, (aa, p) in enumerate(zip(seq, coords), start=1):
            v = np.asarray(p, dtype=float)
            if rot is not None:
                v = rot @ v
            if shift is not None:
                v = v + shift
            aid += 1
            lines.append(f"ATOM {aid} C CA {AA1TO3[aa]} {c} {i} "
                         f"{v[0]:.3f} {v[1]:.3f} {v[2]:.3f} 1.00 80.00 {i} {c}")
    lines.append("#")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def rotation(alpha, beta, gamma):
    ca, sa = math.cos(alpha), math.sin(alpha)
    cb, sb = math.cos(beta), math.sin(beta)
    cg, sg = math.cos(gamma), math.sin(gamma)
    rz = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]])
    ry = np.array([[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]])
    rx = np.array([[1.0, 0.0, 0.0], [0.0, cg, -sg], [0.0, sg, cg]])
    return rz @ ry @ rx


class Args:
    """Platzhalter fuer den argparse-Namespace."""
    contact_cutoff = 5.0
    salt_cutoff = 4.0
    probe = 1.4
    canon_angle = 45.0
    groove_radius = 12.0
    helix1 = (50, 85)
    helix2 = (138, 180)


REC = {"name": "SYNTH_ideal", "epitope_aa": EPITOPE, "A3": CDR3A, "B3": CDR3B}


def run(chains=None, rot=None, shift=None, points=96):
    chains = chains or ideal_chains()
    af3 = ag._import_af3_score()
    with tempfile.TemporaryDirectory() as td:
        cif = os.path.join(td, "SYNTH_model.cif")
        write_cif(cif, chains, rot, shift)
        return ag.geometry_record(cif, REC, af3, Args(),
                                  ag.sphere_points(points))


# --------------------------------------------------------------------------
class TestSASA(unittest.TestCase):
    """Shrake-Rupley gegen analytisch bekannte Faelle."""

    def test_einzelnes_atom_ist_die_kugeloberflaeche(self):
        xyz = np.zeros((1, 3))
        rad = np.array([1.70])
        got = ag.total_sasa(xyz, rad, 1.4, ag.sphere_points(2000))
        soll = 4.0 * math.pi * (1.70 + 1.4) ** 2
        self.assertAlmostEqual(got / soll, 1.0, places=2)

    def test_weit_entfernte_atome_addieren_sich(self):
        xyz = np.array([[0.0, 0.0, 0.0], [100.0, 0.0, 0.0]])
        rad = np.array([1.70, 1.52])
        got = ag.total_sasa(xyz, rad, 1.4, ag.sphere_points(2000))
        soll = 4 * math.pi * (3.10 ** 2 + 2.92 ** 2)
        self.assertAlmostEqual(got / soll, 1.0, places=2)

    def test_weit_entfernte_ketten_vergraben_nichts(self):
        a = np.array([[0.0, 0.0, 0.0]])
        b = np.array([[200.0, 0.0, 0.0]])
        r = np.array([1.70])
        total, da, db = ag.buried_area(a, r, b, r, 1.4, ag.sphere_points(96))
        self.assertEqual((total, da, db), (0.0, 0.0, 0.0))

    def test_beruehrende_atome_vergraben_etwas(self):
        a = np.array([[0.0, 0.0, 0.0]])
        b = np.array([[4.0, 0.0, 0.0]])
        r = np.array([1.70])
        total, da, db = ag.buried_area(a, r, b, r, 1.4, ag.sphere_points(2000))
        # Kugelkappe: A = 2*pi*R*h mit R = 3.1, h = R - d/2 = 1.1
        soll = 2.0 * 2.0 * math.pi * 3.10 * 1.10
        self.assertAlmostEqual(total / soll, 1.0, places=1)
        # Fibonacci-Punkte sind nicht spiegelsymmetrisch; beide Seiten sind
        # derselbe Wert bis auf die Quadraturgenauigkeit.
        self.assertAlmostEqual(da, db, delta=0.01 * da)


class TestGeometrie(unittest.TestCase):

    def setUp(self):
        self.g = run()

    def test_kreuzungswinkel_ist_45_grad(self):
        self.assertAlmostEqual(self.g["cross_angle"], 45.0, places=1)
        self.assertAlmostEqual(self.g["cross_angle_dev"], 0.0, places=1)

    def test_tilt_ist_null_weil_beide_cdr3_gleich_hoch_liegen(self):
        self.assertAlmostEqual(self.g["tcr_tilt"], 0.0, places=1)

    def test_negativer_winkel_ist_erlaubt_und_zaehlt_als_weit_weg(self):
        """Nachgeprueft 30.10.: der Vollauf liefert Winkel bis -16 Grad.

        Das ist kein Fehler, sondern die vorzeichenbehaftete Konvention.
        Entscheidend ist, dass `angle_dev` den Umlauf nimmt und eine
        umgekehrte Polaritaet damit **weit** von kanonisch liegt — sonst
        waere cross_angle_dev auf der Haelfte der Posen bedeutungslos.
        """
        self.assertAlmostEqual(ag.angle_dev(-16.0, 45.0), 61.0, places=6)
        self.assertAlmostEqual(ag.angle_dev(-170.0, 45.0), 145.0, places=6)
        self.assertAlmostEqual(ag.angle_dev(190.0, 45.0), 145.0, places=6)
        # Nie ausserhalb 0-180, egal was hereinkommt.
        for a in (-359.0, -180.0, 0.0, 44.0, 180.0, 359.0, 721.0):
            d = ag.angle_dev(a, 45.0)
            self.assertGreaterEqual(d, 0.0)
            self.assertLessEqual(d, 180.0)

    def test_vertauschte_ketten_drehen_den_winkel_um_180_grad(self):
        """Der Vektor zeigt von alpha nach beta — das ist eine Festlegung.

        Waere der Winkel auf 0-180 gefaltet, wuerde dieser Test nicht
        anschlagen und die umgekehrte Andockpolaritaet unsichtbar bleiben.
        """
        ch = ideal_chains()
        ch["D"], ch["E"] = (("C" + CDR3A, ch["E"][1]), ("C" + CDR3B, ch["D"][1]))
        g = run(ch)
        self.assertAlmostEqual(ag.angle_dev(g["cross_angle"], 45.0 + 180.0),
                               0.0, places=1)

    def test_rand_und_eindringtiefe(self):
        # Helices liegen auf z = 2, CDR3 auf z = 6 -> 4 A ueber dem Rand.
        self.assertAlmostEqual(self.g["rim_z"], 2.0, places=1)
        self.assertAlmostEqual(self.g["pen_depth_a"], -4.0, places=1)
        self.assertAlmostEqual(self.g["pen_depth_b"], -4.0, places=1)
        self.assertEqual(self.g["pen_atoms_a"], 0)

    def test_tiefere_schleife_dringt_ein(self):
        ch = ideal_chains()
        tra = list(ch["D"][1])
        tra[2] = (-5.0, -5.0, 0.5)          # Spitze unter den Rand
        ch["D"] = (ch["D"][0], tra)
        g = run(ch)
        self.assertAlmostEqual(g["pen_depth_a"], 1.5, places=1)
        self.assertEqual(g["pen_atoms_a"], 1)
        self.assertAlmostEqual(g["pen_depth_max"], 1.5, places=1)

    def test_kontakte_sind_ausgezaehlt(self):
        # CDR3a-Atome (y=-5, z=6) zum naechsten Peptidatom (y=0, z=0):
        # sqrt(25+36) = 7.81 > 5 -> kein Kontakt.
        self.assertEqual(self.g["n_contacts_cdr3a_pep"], 0)
        self.assertEqual(self.g["n_res_cdr3a_pep"], 0)

    def test_naher_kontakt_wird_gezaehlt(self):
        ch = ideal_chains()
        tra = list(ch["D"][1])
        # Res 3 direkt ueber Peptidrest 5 (0,0,0), Abstand 4 < 5.
        tra[2] = (0.0, 0.0, 4.0)
        ch["D"] = (ch["D"][0], tra)
        g = run(ch)
        self.assertEqual(g["n_contacts_cdr3a_pep"], 1)
        self.assertEqual(g["n_res_cdr3a_pep"], 1)
        self.assertGreater(g["bsa_cdr3_pep"], 0.0)

    def test_peptid_mhc_verhaeltnis_liegt_zwischen_0_und_1(self):
        for k in ("pep_mhc_ratio", "pep_mhc_ratio_alpha", "pep_mhc_ratio_beta"):
            v = self.g[k]
            if v == v:
                self.assertGreaterEqual(v, 0.0)
                self.assertLessEqual(v, 1.0)

    def test_verhaeltnis_ist_nan_ohne_jeden_kontakt(self):
        """Kein Kontakt heisst „nicht bestimmbar", nicht 0."""
        ch = ideal_chains()
        ch["D"] = (ch["D"][0], [(x, y, z + 400.0) for x, y, z in ch["D"][1]])
        g = run(ch)
        self.assertNotEqual(g["pep_mhc_ratio_alpha"], g["pep_mhc_ratio_alpha"])

    def test_grubenresiduen_werden_gefunden(self):
        self.assertEqual(self.g["n_groove_res"], 24)

    def test_fehlende_mhc_naehe_wird_gemeldet_statt_geraten(self):
        ch = ideal_chains()
        ch["A"] = (ch["A"][0], [(x, y + 300.0, z) for x, y, z in ch["A"][1]])
        with self.assertRaises(ValueError):
            run(ch)


class TestInvarianz(unittest.TestCase):
    """Jede Groesse hier ist geometrisch — sie darf nicht davon abhaengen,
    wie der Komplex im Raum liegt. Das ist der Test, der ein falsches
    Bezugssystem am zuverlaessigsten auffliegen laesst."""

    SKALARE = ("cross_angle", "cross_angle_dev", "tcr_tilt", "rim_z",
               "pen_depth_a", "pen_depth_b", "pen_depth_max",
               "pen_atoms_a", "pen_atoms_b",
               "n_contacts_cdr3_pep", "n_contacts_tcr_pep",
               "n_contacts_tcr_mhc", "pep_mhc_ratio",
               "bsa_tcr_pep", "pep_burial_frac", "n_groove_res")

    def test_rotation_und_verschiebung_aendern_nichts(self):
        ref = run()
        for alpha, beta, gamma, shift in (
            (0.7, -1.1, 2.4, np.array([137.0, -42.0, 9.5])),
            (2.9, 0.3, -0.8, np.array([-500.0, 500.0, 500.0])),
        ):
            got = run(rot=rotation(alpha, beta, gamma), shift=shift)
            for k in self.SKALARE:
                a, b = ref[k], got[k]
                if a != a:
                    self.assertNotEqual(b, b, k)
                    continue
                self.assertAlmostEqual(
                    float(a), float(b), delta=max(0.05, abs(float(a)) * 0.02),
                    msg=f"{k}: {a} -> {b} nach Drehung")


class TestKontaktchemie(unittest.TestCase):
    """`contact_chemistry` ist eine reine Funktion — von Hand nachrechenbar.

    Aufbau immer gleich: ein Atom je Seite, Abstand `d` entlang x, die
    Aminosaeuren frei waehlbar. Damit ist jede Zahl unten eine Kopfrechnung
    und kein Regressionswert.
    """

    def chem(self, aa_a, aa_b, d=3.0, el_a="C", el_b="C"):
        return ag.contact_chemistry(
            np.array([[0.0, 0.0, 0.0]]), np.array([1]), {1: aa_a},
            np.array([[d, 0.0, 0.0]]), np.array([1]), {1: aa_b},
            [el_a], [el_b], 5.0, 4.0)

    def test_ohne_kontakt_alles_nan_und_null(self):
        """Kein Kontakt heisst „nicht bestimmbar", nicht 0 — wie bei ratio."""
        g = self.chem("V", "V", d=50.0)
        for k in ("cc_hyd", "cc_charge", "frac_apolar_contacts"):
            self.assertNotEqual(g[k], g[k], k)
        self.assertEqual(g["n_saltbridge"], 0)
        self.assertEqual(g["n_res_pairs"], 0)

    def test_hydrophob_an_hydrophob_ist_positiv(self):
        # V = 4.2/4.5 = 0.9333; Produkt = 0.8711
        g = self.chem("V", "V")
        self.assertAlmostEqual(g["cc_hyd"], (4.2 / 4.5) ** 2, places=4)

    def test_hydrophob_an_polar_ist_negativ(self):
        # V = +0.9333, R = -1.0  ->  Produkt negativ
        self.assertLess(self.chem("V", "R")["cc_hyd"], 0.0)

    def test_gegensaetzliche_ladung_zaehlt_positiv(self):
        """K/D: -(+1 * -1) = +1. Gross = guenstig, wie in DIRECTION."""
        self.assertAlmostEqual(self.chem("K", "D")["cc_charge"], 1.0, places=6)

    def test_gleiche_ladung_zaehlt_negativ(self):
        self.assertAlmostEqual(self.chem("K", "R")["cc_charge"], -1.0, places=6)

    def test_ungeladen_ist_null_nicht_nan(self):
        self.assertAlmostEqual(self.chem("A", "G")["cc_charge"], 0.0, places=6)

    def test_salzbruecke_nur_im_engeren_schnitt(self):
        """4.0 A trennt: innerhalb Bruecke, dazwischen nur cc_charge."""
        nah = self.chem("K", "D", d=3.0)
        self.assertEqual(nah["n_saltbridge"], 1)
        self.assertAlmostEqual(nah["saltbridge_frac"], 1.0, places=6)
        weit = self.chem("K", "D", d=4.5)
        self.assertEqual(weit["n_saltbridge"], 0)
        self.assertAlmostEqual(weit["cc_charge"], 1.0, places=6)

    def test_histidin_ist_keine_bruecke_aber_ladung(self):
        """H hat 0.1 — zaehlt in cc_charge, nicht als Ja/Nein-Bruecke."""
        g = self.chem("H", "D", d=3.0)
        self.assertEqual(g["n_saltbridge"], 0)
        self.assertAlmostEqual(g["cc_charge"], 0.1, places=6)

    def test_apolarer_anteil(self):
        self.assertAlmostEqual(self.chem("A", "A")["frac_apolar_contacts"],
                               1.0, places=6)
        self.assertAlmostEqual(
            self.chem("A", "A", el_b="N")["frac_apolar_contacts"],
            0.0, places=6)

    def test_residuenpaar_zaehlt_einmal_egal_wie_viele_atome(self):
        """Sonst gewichten grosse Seitenketten die Chemie ueber die Atomzahl."""
        a = np.array([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]])
        b = np.array([[3.0, 0.0, 0.0], [3.5, 0.0, 0.0]])
        g = ag.contact_chemistry(a, np.array([7, 7, 7]), {7: "K"},
                                 b, np.array([9, 9]), {9: "D"},
                                 ["C"] * 3, ["C"] * 2, 5.0, 4.0)
        self.assertEqual(g["n_res_pairs"], 1)
        self.assertEqual(g["n_saltbridge"], 1)
        self.assertAlmostEqual(g["cc_charge"], 1.0, places=6)

    def test_unbekanntes_residuum_kippt_nichts(self):
        g = self.chem("X", "D")
        self.assertNotEqual(g["cc_hyd"], g["cc_hyd"])   # X nicht in HYD
        self.assertAlmostEqual(g["cc_charge"], 0.0, places=6)

    def test_im_idealkomplex_ohne_kontakt_nan(self):
        """Integration: die Schleifen liegen 7.8 A weg, also nan."""
        g = run()
        self.assertNotEqual(g["cc_hyd"], g["cc_hyd"])

    def test_im_idealkomplex_mit_kontakt_gerechnet(self):
        """Integration: CDR3a-Rest 3 ('A') direkt ueber Peptidrest 5 ('F')."""
        ch = ideal_chains()
        tra = list(ch["D"][1])
        tra[2] = (0.0, 0.0, 4.0)
        ch["D"] = (ch["D"][0], tra)
        g = run(ch)
        self.assertEqual(g["n_res_pairs"], 1)
        # A = 1.8/4.5, F = 2.8/4.5, beide hydrophob -> positiv
        self.assertAlmostEqual(g["cc_hyd"], (1.8 / 4.5) * (2.8 / 4.5), places=4)
        self.assertEqual(g["n_saltbridge"], 0)
        self.assertAlmostEqual(g["frac_apolar_contacts"], 1.0, places=6)

    def test_kettenoffset_trennt_gleiche_residuennummern(self):
        """TRA und TRB tragen beide Res 2-4. Ohne Offset wuerden ihre
        Kontaktpaare verschmelzen und die Chemie waere zu klein gezaehlt."""
        ch = ideal_chains()
        tra, trb = list(ch["D"][1]), list(ch["E"][1])
        tra[2] = (0.0, 0.0, 4.0)        # D Res 3 ueber Peptidrest 5
        trb[2] = (3.5, 0.0, 4.0)        # E Res 3 ueber Peptidrest 6
        ch["D"] = (ch["D"][0], tra)
        ch["E"] = (ch["E"][0], trb)
        g = run(ch)
        self.assertEqual(g["n_res_pairs"], 2)


class TestRichtungen(unittest.TestCase):

    def test_rohe_winkel_haben_absichtlich_keine_richtung(self):
        """Nicht monoton — nur die Abweichung ist als Ranker lesbar."""
        for k in ("cross_angle", "cross_angle_helixnum", "tcr_tilt", "rim_z"):
            self.assertNotIn(k, ag.DIRECTION)

    def test_jede_richtung_ist_gueltig_und_das_feature_existiert(self):
        g = run()
        for name, richtung in ag.DIRECTION.items():
            self.assertIn(richtung, ("higher_better", "lower_better"), name)
            self.assertIn(name, g, f"{name} steht in DIRECTION, wird aber "
                                   f"nicht berechnet")


class TestSeedwahl(unittest.TestCase):

    def test_kleinster_minpae_gewinnt(self):
        import csv
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, "m.csv")
            with open(path, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["pdb_id", "sample_name", "chain_pair_pae_min"])
                # Reihenfolge [A, C, D, E]; Peptid=1, TRA=2, TRB=3.
                def mat(pep_tra, pep_trb):
                    m = [[0.5] * 4 for _ in range(4)]
                    m[1][2] = m[2][1] = pep_tra
                    m[1][3] = m[3][1] = pep_trb
                    return str(m)
                w.writerow(["SYNTH_x", "seed-1_sample-0", mat(9.0, 8.0)])
                w.writerow(["SYNTH_x", "seed-2_sample-0", mat(3.0, 7.0)])
                w.writerow(["SYNTH_x", "seed-3_sample-0", mat(6.0, 6.5)])
            seeds, vals = ag.load_seed_choice(path)
        self.assertEqual(seeds["SYNTH_x"], "seed-2_sample-0")
        self.assertAlmostEqual(vals["SYNTH_x"], 3.0)

    def test_bares_nan_kippt_die_zelle_nicht(self):
        self.assertIsNone(ag.lit("nan"))
        self.assertEqual(ag.lit("[[nan, 1.0]]"), [[None, 1.0]])
        self.assertEqual(ag.pair_min([[None, 1.0], [2.0, None]], 0, 1), 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestSeedGleichstand(unittest.TestCase):
    """Gleichstand im Minimum darf nicht von der Zeilenreihenfolge abhaengen.

    [gemessen 30.10.2026] 144 der 2 645 Records haben zwei oder drei Seeds
    mit demselben minpae_paper, weil chain_pair_pae_min auf zwei
    Dezimalstellen gerundet ist. Zwei Tabellen mit gleichen Werten aber
    anderer Reihenfolge waehlten fuer 43 Records einen anderen Seed — und
    gleiche Konfidenz heisst nicht gleiche Struktur.
    """

    def schreibe(self, pfad, zeilen):
        kopf = "pdb_id,seed,sample,sample_name,chain_pair_pae_min\n"
        with open(pfad, "w") as fh:
            fh.write(kopf)
            for rec, seed, mat in zeilen:
                fh.write(f'{rec},{seed},0,seed-{seed}_sample-0,"{mat}"\n')

    def matrix(self, tra_pep, trb_pep):
        """4x4 nach ROLE_INDEX: 0=mhc, 1=peptide, 2=tra, 3=trb."""
        m = [[0.0] * 4 for _ in range(4)]
        m[2][1] = m[1][2] = tra_pep
        m[3][1] = m[1][3] = trb_pep
        return m

    def waehle(self, zeilen):
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "m.csv")
            self.schreibe(p, zeilen)
            return ag.load_seed_choice(p)

    def test_gleichstand_waehlt_kleinsten_seed(self):
        z = [("R", "3", self.matrix(1.3, 9.0)),
             ("R", "1", self.matrix(1.3, 9.0)),
             ("R", "2", self.matrix(1.9, 9.0))]
        seed, _ = self.waehle(z)
        self.assertEqual(seed["R"], "seed-1_sample-0")

    def test_reihenfolge_aendert_nichts(self):
        """Derselbe Inhalt, umgedreht — dieselbe Wahl."""
        z = [("R", "1", self.matrix(1.3, 9.0)),
             ("R", "2", self.matrix(1.3, 9.0)),
             ("R", "3", self.matrix(1.3, 9.0))]
        a, _ = self.waehle(z)
        b, _ = self.waehle(list(reversed(z)))
        self.assertEqual(a["R"], b["R"])
        self.assertEqual(a["R"], "seed-1_sample-0")

    def test_echtes_minimum_schlaegt_den_kleineren_seed(self):
        """Der Tie-Break darf nur bei Gleichstand greifen."""
        z = [("R", "1", self.matrix(2.0, 9.0)),
             ("R", "2", self.matrix(1.0, 9.0))]
        seed, mp = self.waehle(z)
        self.assertEqual(seed["R"], "seed-2_sample-0")
        self.assertAlmostEqual(mp["R"], 1.0, places=6)

    def test_zweistellige_seeds_numerisch_sortiert(self):
        """Lexikografisch stuende seed-10 vor seed-2."""
        self.assertLess(ag.sample_sort_key("seed-2_sample-0"),
                        ag.sample_sort_key("seed-10_sample-0"))

    def test_unbekannte_form_kommt_hinten_statt_zu_werfen(self):
        self.assertLess(ag.sample_sort_key("seed-1_sample-0"),
                        ag.sample_sort_key("seltsam"))

    def test_minimum_ueber_beide_tcr_ketten(self):
        """Die kleinere der beiden Interface-Werte gewinnt, nicht TRA allein."""
        z = [("R", "1", self.matrix(5.0, 1.0))]
        _, mp = self.waehle(z)
        self.assertAlmostEqual(mp["R"], 1.0, places=6)
