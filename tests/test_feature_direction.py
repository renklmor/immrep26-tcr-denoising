#!/usr/bin/env python3
"""Richtung jedes Features festhalten — gross = eher validierend.

Warum es diesen Test gibt: am 23.10.2026 stand `knn10_tcr` in einem
Pruefskript mit falschem Vorzeichen. Das Modell fiel von 0.864 auf 0.749,
**ohne Fehlermeldung**. Eine Richtung ist eine inhaltliche Festlegung und
gehoert deshalb in einen Test, nicht nur in ein Dict.
"""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(HERE_FILE := __file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))

import af3_confidence as ac  # noqa: E402
import seq_features as sf  # noqa: E402
import loeo_model as lm  # noqa: E402
import plausibility_features as pl  # noqa: E402
import repertoire_dichte as rd  # noqa: E402

# Erwartete Richtungen, hier bewusst ausgeschrieben statt importiert: der
# Test prueft genau, dass die Skripte diese Festlegung einhalten.
ERWARTET = {
    # Distanzen und Abweichungen: klein = aehnlich = eher validierend
    "nn1_tcr": "lower_better", "knn3_tcr": "lower_better",
    "knn5_tcr": "lower_better", "knn10_tcr": "lower_better",
    "nn1_a": "lower_better", "knn10_a": "lower_better",
    "nn1_b": "lower_better", "knn10_b": "lower_better",
    "lendev_a": "lower_better", "lendev_b": "lower_better",
    # Nachbarschaftsgroesse und Haeufigkeit: gross = konvergent = eher echt
    "cnt24_tcr": "higher_better", "cnt_tcr_r120": "higher_better",
    "freq_vpair": "higher_better", "freq_trav": "higher_better",
    "share_a": "higher_better",
    # AF3-Konfidenzen: ipTM/pTM hoch = sicher; PAE und CDR-Metrik klein = sicher
    "cpiptm_alpha": "higher_better", "cpiptm_beta": "higher_better",
    "cpiptm_tcr": "higher_better", "chain_iptm_pep": "higher_better",
    "chain_ptm_trb": "higher_better",
    "cppae_alpha": "lower_better", "cppae_beta": "lower_better",
    "cdrmet_alpha": "lower_better", "cdrmet_beta": "lower_better",
    # Chemie (29.10.): Abweichung und Komplementaritaet sind Abstaende —
    # klein = passt zum Epitop. Die Zusammensetzungsfelder (aa_hyd_* usw.)
    # stehen bewusst **nicht** hier: fuer sie gibt es keine biologische
    # Vorzeichenerwartung, higher_better ist dort reine Konvention und die
    # Regression lernt das Vorzeichen selbst. Vergleiche die Anmerkung in
    # seq_features.py bei DIRECTION.
    "aa_chemdev_a": "lower_better", "aa_chemdev_b": "lower_better",
    "aa_nn1_chem": "lower_better", "aa_knn10_chem": "lower_better",
    "aa_comp_charge": "lower_better", "aa_comp_hyd": "lower_better",
    "aa_comp_vol": "lower_better",
    # Eintragsplausibilitaet: plausibler Eintrag = eher validierend. Vorab
    # festgelegt; vier der Features widerlegen die Annahme empirisch, das
    # Vorzeichen wird deshalb trotzdem NICHT gedreht (FEATUREWAHL.md, 16).
    "pgen_a_log": "higher_better", "pgen_b_log": "higher_better",
    "pgen_min_log": "higher_better",
    "llr_a": "lower_better", "llr_b": "lower_better",
    "llr_max": "lower_better",
    "vj_plaus_a": "higher_better", "vj_plaus_b": "higher_better",
    # Repertoire-Dichte (26.11., Debrief-Nachbau): `lso_dens*` ist eine
    # Cosinusdistanz zu den naechsten VDJdb-Klonen desselben Epitops —
    # klein = dicht umgeben = eher validierend. `lso_contrast*` ist
    # Hintergrund minus eigen, also schon vorzeichenrichtig. `lso_rest`
    # ist die Groesse der Referenzmenge nach dem
    # Leave-one-reference-out, gross = besser geschaetzt.
    "lso_dens1": "lower_better", "lso_dens5": "lower_better",
    "lso_dens7": "lower_better", "lso_dens20": "lower_better",
    "lso_contrast1": "higher_better", "lso_contrast5": "higher_better",
    "lso_contrast7": "higher_better", "lso_contrast20": "higher_better",
    "lso_rest": "higher_better",
}


class TestRichtung(unittest.TestCase):
    def test_jede_erwartete_richtung_stimmt(self):
        gemeinsam = {**sf.DIRECTION, **ac.DIRECTION, **pl.DIRECTION,
                     **rd.DIRECTION}
        for feat, richtung in ERWARTET.items():
            with self.subTest(feature=feat):
                self.assertIn(feat, gemeinsam, f"{feat} fehlt in DIRECTION")
                self.assertEqual(gemeinsam[feat], richtung)

    def test_jedes_feature_hat_eine_richtung(self):
        for feat in sf.FEATURES:
            self.assertIn(feat, sf.DIRECTION, f"seq_features: {feat} ohne Richtung")
        for feat in ac.FEATURES:
            self.assertIn(feat, ac.DIRECTION, f"af3_confidence: {feat} ohne Richtung")
        for feat in pl.FEATURES:
            self.assertIn(feat, pl.DIRECTION,
                          f"plausibility_features: {feat} ohne Richtung")
        for feat in rd.feature_names():
            self.assertIn(feat, rd.DIRECTION,
                          f"repertoire_dichte: {feat} ohne Richtung")

    def test_nur_zwei_zulaessige_werte(self):
        for name, table in (("seq_features", sf.DIRECTION),
                            ("af3_confidence", ac.DIRECTION),
                            ("plausibility_features", pl.DIRECTION),
                            ("repertoire_dichte", rd.DIRECTION)):
            for feat, richtung in table.items():
                self.assertIn(richtung, ("higher_better", "lower_better"),
                              f"{name}: {feat} hat '{richtung}'")

    def test_modell_kennt_die_neuen_features(self):
        """loeo_model importiert die Richtungen, statt sie abzuschreiben."""
        for feat in ("knn10_tcr", "freq_vpair", "cpiptm_beta", "cppae_alpha",
                     "aa_chemdev_b", "td_neighbors_r90"):
            self.assertIn(feat, lm.ALL_FEATURES, f"{feat} nicht registriert")
        self.assertEqual(lm.ALL_FEATURES["knn10_tcr"], "lower_better")
        self.assertEqual(lm.ALL_FEATURES["cpiptm_beta"], "higher_better")
        self.assertEqual(lm.ALL_FEATURES["aa_chemdev_b"], "lower_better")
        self.assertEqual(lm.ALL_FEATURES["td_neighbors_r90"], "higher_better")

    def test_einreichung_kennt_die_repertoire_richtungen(self):
        """predict_stacking.py zieht sie aus dem Skript, nicht aus einer Kopie.

        Genau diese Doppelpflege hat am 30.10. das Einreichungsskript
        gestoppt, waehrend loeo_model.py noch lief.
        """
        import predict_stacking as ps
        for feat in rd.feature_names():
            self.assertIn(feat, ps.DIRECTION,
                          f"{feat} fehlt in predict_stacking.DIRECTION")
            self.assertEqual(ps.DIRECTION[feat], rd.DIRECTION[feat])

    def test_familien_sind_disjunkt_und_vollstaendig(self):
        s, q = set(lm.FAMILIES["struktur"]), set(lm.FAMILIES["sequenz"])
        self.assertFalse(s & q, "Familien ueberschneiden sich")
        self.assertEqual(s | q, set(lm.FAMILIES["all"]))
        self.assertNotIn("nndist", lm.FAMILIES["all"],
                         "nndist wird seit 23.10. nicht mehr genutzt")

    def test_abdeckungsmarken_sind_keine_praediktoren(self):
        """covered_* sagt nur, ob pgen_* interpretierbar ist (FEATUREWAHL.md, 16)."""
        for feat in pl.NICHT_PRAEDIKTOR:
            self.assertIn(feat, pl.FEATURES)
            self.assertNotIn(feat, lm.FAMILIES["all"],
                             f"{feat} ist eine Gueltigkeitsmarke, kein Feature")


if __name__ == "__main__":
    unittest.main()
