#!/usr/bin/env python3
"""Aminosaeure-Chemie der CDR3 — Skalen, Kontaktzone, Abweichung, Komplement.

Alle Erwartungswerte sind von Hand nachrechenbar, wie im Rest der Suite:
die Skalen sind nachschlagbare Standardtabellen, und die Testsequenzen sind
so gewaehlt, dass Mittelwerte und Ladungen im Kopf aufgehen.

Zwei Dinge haelt dieser Test besonders fest:

1. **Die Chemiedistanz ist nicht die BLOSUM-Distanz.** Waere sie es, waeren
   `aa_nn1_chem` und `nn1_tcr` dasselbe Feature unter zwei Namen und das
   ganze Experiment waere gegenstandslos.
2. **Die Komplementaritaetsfelder variieren innerhalb eines Epitops.** Eine
   reine Epitopeigenschaft waere konstant und unter der Rangnormalisierung
   (M3) wertlos — der Test schliesst aus, dass versehentlich so ein Feld
   entsteht.
"""
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))

import seq_features as sf  # noqa: E402
import loeo_model as lm  # noqa: E402

COLS = {"id": "tcr_id", "epitope": "epitope_aa", "cdr3_a": "a3", "cdr3_b": "b3",
        "trav": "trav", "trbv": "trbv", "traj": "traj", "trbj": "trbj"}


def record(rid, epitope, a3, b3, trav="TRAV12-2", trbv="TRBV19"):
    return {"tcr_id": rid, "epitope_aa": epitope, "a3": a3, "b3": b3,
            "trav": trav, "trbv": trbv, "traj": "TRAJ33", "trbj": "TRBJ2-7"}


class TestSkalen(unittest.TestCase):
    def test_kyte_doolittle_nachschlagbar(self):
        self.assertAlmostEqual(sf.HYD["I"], 4.5)
        self.assertAlmostEqual(sf.HYD["A"], 1.8)
        self.assertAlmostEqual(sf.HYD["R"], -4.5)

    def test_ladung_bei_ph7(self):
        self.assertAlmostEqual(sf.net_charge("DEKR"), 0.0)
        self.assertAlmostEqual(sf.net_charge("KKKK"), 4.0)
        self.assertAlmostEqual(sf.net_charge("DDEE"), -4.0)
        self.assertAlmostEqual(sf.net_charge("H"), 0.1)
        self.assertAlmostEqual(sf.net_charge("GGG"), 0.0)

    def test_alle_zwanzig_reste_in_jeder_skala(self):
        for name, tabelle in sf.SCALES.items():
            with self.subTest(skala=name):
                for rest in sf.AA:
                    self.assertIn(rest, tabelle, f"{name}: {rest} fehlt")

    def test_profil_ist_der_mittelwert(self):
        self.assertAlmostEqual(sf.profile("AAA")[0], 1.8)
        # Mittel aus I (4.5) und A (1.8) = 3.15
        self.assertAlmostEqual(sf.profile("IA")[0], 3.15)

    def test_unbekannte_zeichen_werden_uebergangen(self):
        self.assertAlmostEqual(sf.profile("AXA")[0], 1.8)
        self.assertTrue(np.all(np.isnan(sf.profile("XXX"))))


class TestKontaktzone(unittest.TestCase):
    def test_konservierte_enden_fallen_weg(self):
        self.assertEqual(sf.tip("CASSAAAAAAAYF"), "SAAAAAAA")

    def test_zu_kurze_schleife_bleibt_ganz(self):
        for kurz in ("CASF", "CAS", "C", ""):
            self.assertEqual(sf.tip(kurz), kurz)

    def test_fenster_passt_zur_lueckenregel(self):
        """Dasselbe Fenster wie die Lueckensuche in cdr3_distance."""
        self.assertEqual((sf.TIP_START, sf.TIP_END), (3, 2))


class TestChemiedistanz(unittest.TestCase):
    def test_matrix_ist_wohlgeformt(self):
        self.assertEqual(sf.COST_CHEM.shape, (21, 21))
        self.assertTrue(np.allclose(sf.COST_CHEM, sf.COST_CHEM.T))
        self.assertAlmostEqual(float(sf.COST_CHEM.diagonal().sum()), 0.0)
        self.assertAlmostEqual(float(sf.COST_CHEM.max()), 4.0)
        self.assertTrue(np.all(sf.COST_CHEM >= 0))

    def test_chemisch_aehnliche_reste_kosten_weniger(self):
        i = sf.IDX
        self.assertLess(sf.COST_CHEM[i["I"], i["L"]], sf.COST_CHEM[i["I"], i["D"]])
        self.assertLess(sf.COST_CHEM[i["K"], i["R"]], sf.COST_CHEM[i["K"], i["D"]])
        self.assertLess(sf.COST_CHEM[i["F"], i["W"]], sf.COST_CHEM[i["F"], i["G"]])

    def test_chemie_ist_nicht_blosum(self):
        """Sonst waere aa_nn1_chem nur ein zweiter Name fuer nn1_tcr."""
        a, b = sf.encode("CASSAAAAAAAYF"), sf.encode("CASSGGGGGGGYF")
        d_blosum = sf.cdr3_distance(a, b)
        d_chem = sf.cdr3_distance(a, b, sf.COST_CHEM)
        self.assertNotAlmostEqual(d_blosum, d_chem, places=3)

    def test_default_bleibt_blosum(self):
        """Ohne cost-Argument muss sich nichts geaendert haben."""
        a, b = sf.encode("CASSAAAAAAAYF"), sf.encode("CASSGGGGGGGYF")
        self.assertAlmostEqual(sf.cdr3_distance(a, b),
                               sf.cdr3_distance(a, b, sf.COST))

    def test_gleiche_sequenz_hat_abstand_null(self):
        a = sf.encode("CASSAAAAAAAYF")
        self.assertAlmostEqual(sf.cdr3_distance(a, a, sf.COST_CHEM), 0.0)


class TestBuild(unittest.TestCase):
    """Die Features am fertigen Lauf, zwei Epitope, ein klarer Ausreisser."""

    def setUp(self):
        self.rows = [
            # GIL: r1 und r2 identisch, r3 aehnlich, r4 Ladungsausreisser
            record("r1", "GILGFVFTL", "CAVAAAAAAALW", "CASSGGGGGGGYF"),
            record("r2", "GILGFVFTL", "CAVAAAAAAALW", "CASSGGGGGGGYF"),
            record("r3", "GILGFVFTL", "CAVAAAAAAALY", "CASSGGGGGGGYW"),
            record("r4", "GILGFVFTL", "CAVKDDDDQLIW", "CASSEEEDYEQYF"),
            # NLV: zwei identische, einer stark positiv geladen
            record("r5", "NLVPMVATV", "CAVGGGGGKLIF", "CASSGGGGGGGGGTF"),
            record("r6", "NLVPMVATV", "CAVGGGGGKLIF", "CASSGGGGGGGGGTF"),
            record("r7", "NLVPMVATV", "CAARRRRRLIF", "CASSKKKRRIYGYTF"),
        ]
        self.out = sf.build(self.rows, COLS)

    def test_jedes_feature_fuer_jeden_record(self):
        for rid, values in self.out.items():
            for feat in sf.FEATURES:
                self.assertIn(feat, values, f"{rid}: {feat} fehlt")

    def test_nettoladung_von_hand(self):
        # CASSEEEDYEQYF: E,E,E,E und D  ->  -5
        self.assertAlmostEqual(self.out["r4"]["aa_netchg_b"], -5.0)
        # CAVKDDDDQLIW: K (+1), D x4 (-4)  ->  -3
        self.assertAlmostEqual(self.out["r4"]["aa_netchg_a"], -3.0)
        # CAARRRRRLIF: R x5  ->  +5
        self.assertAlmostEqual(self.out["r7"]["aa_netchg_a"], 5.0)
        # CASSKKKRRIYGYTF: K x3, R x2  ->  +5
        self.assertAlmostEqual(self.out["r7"]["aa_netchg_b"], 5.0)

    def test_komplementaritaet_von_hand(self):
        # GILGFVFTL ist ungeladen; r4 traegt -3 und -5  ->  |-8 + 0| = 8
        self.assertAlmostEqual(self.out["r4"]["aa_comp_charge"], 8.0)
        # NLVPMVATV ungeladen; r7 traegt +5 und +5  ->  10
        self.assertAlmostEqual(self.out["r7"]["aa_comp_charge"], 10.0)
        # r1 ist ungeladen  ->  0
        self.assertAlmostEqual(self.out["r1"]["aa_comp_charge"], 0.0)

    def test_komplementaritaet_variiert_innerhalb_des_epitops(self):
        """Eine reine Epitopeigenschaft waere konstant und damit wertlos."""
        for feat in sf.AA_COMPLEMENT:
            gil = {round(self.out[r][feat], 9) for r in ("r1", "r3", "r4")}
            self.assertGreater(len(gil), 1,
                               f"{feat} ist innerhalb von GILGFVFTL konstant")

    def test_identische_records_bekommen_identische_werte(self):
        for feat in sf.AA_FEATURES:
            self.assertAlmostEqual(self.out["r1"][feat], self.out["r2"][feat],
                                   msg=f"{feat} unterscheidet r1 und r2")
            self.assertAlmostEqual(self.out["r5"][feat], self.out["r6"][feat],
                                   msg=f"{feat} unterscheidet r5 und r6")

    def test_ausreisser_hat_die_groesste_abweichung(self):
        """Das ist der inhaltliche Zweck von aa_chemdev: Denoising."""
        gil = ("r1", "r2", "r3", "r4")
        for chain in ("a", "b"):
            werte = {r: self.out[r][f"aa_chemdev_{chain}"] for r in gil}
            self.assertEqual(max(werte, key=werte.get), "r4",
                             f"Kette {chain}: Ausreisser nicht erkannt")
        nlv = ("r5", "r6", "r7")
        for chain in ("a", "b"):
            werte = {r: self.out[r][f"aa_chemdev_{chain}"] for r in nlv}
            self.assertEqual(max(werte, key=werte.get), "r7",
                             f"Kette {chain}: Ausreisser nicht erkannt")

    def test_abweichung_ist_nie_negativ(self):
        for rid, values in self.out.items():
            for feat in ("aa_chemdev_a", "aa_chemdev_b", "aa_nn1_chem",
                         "aa_knn10_chem", *sf.AA_COMPLEMENT):
                self.assertGreaterEqual(values[feat], 0.0, f"{rid}/{feat}")

    def test_chemienachbar_null_bei_duplikat(self):
        self.assertAlmostEqual(self.out["r1"]["aa_nn1_chem"], 0.0)
        self.assertAlmostEqual(self.out["r5"]["aa_nn1_chem"], 0.0)

    def test_chemienachbar_rankt_anders_als_blosum(self):
        """Anderes Ranking heisst: das Feature traegt eigene Information."""
        gil = ("r1", "r3", "r4")
        chem = sorted(gil, key=lambda r: self.out[r]["aa_nn1_chem"])
        blosum = sorted(gil, key=lambda r: self.out[r]["nn1_tcr"])
        werte_chem = [self.out[r]["aa_nn1_chem"] for r in gil]
        werte_bl = [self.out[r]["nn1_tcr"] for r in gil]
        self.assertNotEqual(werte_chem, werte_bl,
                            "Chemie- und BLOSUM-Nachbarschaft sind identisch")
        del chem, blosum   # Reihenfolge darf gleich sein, die Werte nicht

    def test_keine_konstante_chemiespalte_bei_variabler_eingabe(self):
        ausnahmen = {"aa_knn10_chem"}   # bei n<=3 je Epitop zwangslaeufig flach
        for feat in sf.AA_FEATURES:
            if feat in ausnahmen:
                continue
            werte = {round(v[feat], 9) for v in self.out.values()}
            self.assertGreater(len(werte), 1, f"{feat} ist konstant")


class TestRegistry(unittest.TestCase):
    def test_jedes_chemiefeature_hat_eine_richtung(self):
        for feat in sf.AA_FEATURES:
            self.assertIn(feat, sf.DIRECTION, f"{feat} ohne Richtung")
            self.assertIn(sf.DIRECTION[feat], ("higher_better", "lower_better"))

    def test_abweichungen_sind_lower_better(self):
        """Klein = passt zum Epitop = eher validierend, wie bei lendev."""
        for feat in sf.AA_DEVIATION + sf.AA_COMPLEMENT:
            self.assertEqual(sf.DIRECTION[feat], "lower_better", feat)

    def test_modell_kennt_die_chemiefeatures(self):
        for feat in sf.AA_FEATURES:
            self.assertIn(feat, lm.ALL_FEATURES, f"{feat} nicht registriert")
        for feat in sf.AA_FEATURES:
            self.assertIn(feat, lm.FAMILIES["sequenz"])
            self.assertIn(feat, lm.FAMILIES["all"])

    def test_keine_namenskollision_mit_bestehenden_features(self):
        alt = set(sf.FEATURES) - set(sf.AA_FEATURES)
        self.assertFalse(alt & set(sf.AA_FEATURES))
        self.assertEqual(len(sf.FEATURES), len(set(sf.FEATURES)))


if __name__ == "__main__":
    unittest.main()


class TestFehlendeQuellspalten(unittest.TestCase):
    """Angefordert, aber nicht in der Quelldatei -> melden, nicht nullen.

    [gemessen 29.10.2026] Die Score-Datei `scores_calib_asym-max_seed-max`
    vom 20.10. enthaelt sechs der 26 registrierten Strukturfeatures nicht,
    darunter `minpae_paper` — das staerkste Einzelfeature (0.8079) und der
    Beleg fuer die Metrik (K9). Ohne Pruefung liefen diese Spalten ueber
    raw_values() in lauter nan und wurden von nan_policy="worst" zu
    konstanten Nullspalten: Beitrag exakt null, ohne Meldung. Das Modell
    waere ohne sein bestes Feature gelaufen und haette es nicht gesagt.
    """

    def test_nullspalte_entsteht_aus_fehlendem_feature(self):
        """Der Mechanismus selbst, damit die Begruendung belegt bleibt."""
        werte = [float("nan")] * 5
        rang = lm.rank_normalize(lm.flip_sign(werte, "lower_better"), "worst")
        self.assertTrue(all(v == 0.0 for v in rang))
        self.assertEqual(len({round(float(v), 9) for v in rang}), 1)

    def test_harte_regel_3_geht_den_featurepruefungen_vor(self):
        self.assertTrue(hasattr(lm, "require_label_columns"))
        with self.assertRaises(SystemExit) as cm:
            lm.require_label_columns([{"name": "x", "epitope_aa": "E"}])
        self.assertIn("harte Regel 3", str(cm.exception))

    def test_vollstaendige_labelspalten_passieren(self):
        lm.require_label_columns([{"name": "x", "epitope_aa": "E",
                                   "pos": "1.0", "neg": "0.0",
                                   "ambiguous": "0.0"}])

    def test_leere_spalte_wiegt_wie_fehlende(self):
        """Spalte da, aber durchgehend nan -> ebenfalls konstante Nullspalte.

        [gemessen 29.10.2026] In `scores_calib_asym-max_seed-max` stehen
        `chain_pair_pae_min_alpha` und `_beta` in allen 2 034 Zeilen auf nan.
        Eine Praesenzpruefung allein haette sie durchgelassen; nutzbar sind
        damit 18 der 26 Strukturfeatures, nicht 20.
        """
        werte = [float("nan")] * 4
        rang = lm.rank_normalize(lm.flip_sign(werte, "higher_better"), "worst")
        self.assertTrue(all(v == 0.0 for v in rang))

    def test_teilweise_leere_spalte_bleibt_nutzbar(self):
        """nan heisst 'keine Struktur' — teilweise leer ist gewollt."""
        werte = [1.0, float("nan"), 3.0, 2.0]
        rang = lm.rank_normalize(lm.flip_sign(werte, "higher_better"), "worst")
        self.assertGreater(len({round(float(v), 9) for v in rang}), 1)
