#!/usr/bin/env python3
"""Unit-Tests fuer scripts/loeo_model.py.

Schwerpunkt ist die Metrik. Wenn AUC_0.1 falsch implementiert ist, ist jede
spaetere Zahl im Projekt wertlos — und der Fehler faellt nicht auf, weil die
Werte plausibel aussehen. Deshalb hier nur Faelle mit von Hand bekanntem
Ergebnis.

Aufruf:  python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import csv
import math
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))

import numpy as np                   # noqa: E402
import loeo_model as lm              # noqa: E402


class TestPartialAUC(unittest.TestCase):
    """Alle Erwartungswerte von Hand gerechnet, max_fpr = 0.1.

    raw-Flaeche: Zufall 0.005, perfekt 0.1
    mcclish:     0.5 * (1 + (raw - 0.005) / (0.1 - 0.005))
    """

    def test_perfect_separation(self):
        y = np.array([1] * 10 + [0] * 10)
        s = np.arange(20, 0, -1, dtype=float)      # alle Positiven zuerst
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "raw"), 0.1, places=9)
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "frac"), 1.0, places=9)
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "mcclish"), 1.0, places=9)

    def test_all_tied_is_exactly_random(self):
        # Konstante Scores: ROC ist die Diagonale, Flaeche = 0.005
        y = np.array([1] * 10 + [0] * 10)
        s = np.full(20, 0.42)
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "raw"), 0.005, places=9)
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "mcclish"), 0.5, places=9)

    def test_inverted_classifier(self):
        # Alle Negativen zuerst: bis FPR 0.1 bleibt TPR = 0 -> raw = 0
        y = np.array([1] * 10 + [0] * 10)
        s = np.arange(20, dtype=float)             # aufsteigend = falsch herum
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "raw"), 0.0, places=9)
        expected = 0.5 * (1.0 + (0.0 - 0.005) / (0.1 - 0.005))
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "mcclish"),
                               expected, places=9)

    def test_only_top_region_matters(self):
        """AUC_0.1 ignoriert alles unterhalb von FPR 0.1.

        Zwei Scorer, die sich nur im unteren Teil der Rangliste
        unterscheiden, muessen denselben Wert ergeben. Genau das ist der
        Grund, warum in ENTSCHEIDUNGEN.md die obersten Negativen den Wert bestimmen.
        """
        y = np.array([1] * 10 + [0] * 10)
        a = np.concatenate([np.arange(20, 10, -1, dtype=float),
                            np.arange(10, 0, -1, dtype=float)])
        b = a.copy()
        b[10:] = b[10:][::-1]          # nur die Negativen untereinander getauscht
        self.assertAlmostEqual(lm.partial_auc(y, a, 0.1, "mcclish"),
                               lm.partial_auc(y, b, 0.1, "mcclish"), places=9)

    def test_one_top_negative_costs_a_lot(self):
        """Mit 10 Negativen entspricht FPR 0.1 genau einem Negativen.

        Rutscht ein einzelner Negativer an die Spitze, faellt der Wert
        drastisch — das belegt die Warnung aus ENTSCHEIDUNGEN.md, dass bei ~110
        Records pro Epitop die obersten drei bis fuenf Negativen den ganzen
        Wert entscheiden.
        """
        y = np.array([1] * 10 + [0] * 10)
        good = np.arange(20, 0, -1, dtype=float)
        bad = good.copy()
        bad[10] = 21.0                 # ein Negativer ganz nach oben
        v_good = lm.partial_auc(y, good, 0.1, "mcclish")
        v_bad = lm.partial_auc(y, bad, 0.1, "mcclish")
        self.assertAlmostEqual(v_good, 1.0, places=9)
        self.assertLess(v_bad, 0.6)

    def test_auroc_hand_values(self):
        """K9: voller AUROC, die Wettbewerbsmetrik."""
        y = np.array([1] * 10 + [0] * 10)
        self.assertAlmostEqual(
            lm.partial_auc(y, np.arange(20, 0, -1, dtype=float), mode="auroc"),
            1.0, places=9)
        self.assertAlmostEqual(
            lm.partial_auc(y, np.arange(20, dtype=float), mode="auroc"),
            0.0, places=9)
        self.assertAlmostEqual(
            lm.partial_auc(y, np.full(20, 0.42), mode="auroc"), 0.5, places=9)

    def test_auroc_equals_mann_whitney_with_ties(self):
        """AUROC = P(s_pos > s_neg) + 0.5 * P(gleich), wie sklearn.

        Grobe Scores erzwingen viele Ties, damit die Tie-Behandlung
        tatsaechlich geprueft wird.
        """
        rng = np.random.default_rng(7)
        y = rng.integers(0, 2, size=300)
        s = np.round(rng.normal(size=300) + 0.8 * y, 1)
        pos, neg = s[y == 1], s[y == 0]
        diff = pos[:, None] - neg[None, :]
        expected = ((diff > 0).sum() + 0.5 * (diff == 0).sum()) / diff.size
        self.assertAlmostEqual(lm.partial_auc(y, s, mode="auroc"),
                               expected, places=9)

    def test_auroc_ignores_max_fpr(self):
        y = np.array([1, 0, 1, 0, 1, 0])
        s = np.array([6, 5, 4, 3, 2, 1], dtype=float)
        self.assertAlmostEqual(lm.partial_auc(y, s, 0.1, "auroc"),
                               lm.partial_auc(y, s, 0.5, "auroc"), places=12)

    def test_single_class_returns_nan(self):
        self.assertTrue(math.isnan(
            lm.partial_auc(np.ones(5), np.arange(5, dtype=float), 0.1)))
        self.assertTrue(math.isnan(
            lm.partial_auc(np.zeros(5), np.arange(5, dtype=float), 0.1)))

    def test_macro_weights_epitopes_equally(self):
        """Ein grosses und ein kleines Epitop muessen gleich zaehlen.

        GIL ist 3.5x so gross wie GLC; ungewichtet wuerde GIL dominieren.
        """
        big_y = np.array([1] * 100 + [0] * 100)
        big_s = np.arange(200, 0, -1, dtype=float)          # perfekt -> 1.0
        small_y = np.array([1] * 10 + [0] * 10)
        small_s = np.arange(20, dtype=float)                 # invertiert
        macro, per = lm.macro_pauc({"big": (big_y, big_s),
                                    "small": (small_y, small_s)})
        self.assertAlmostEqual(macro, 0.5 * (per["big"] + per["small"]), places=9)
        self.assertAlmostEqual(per["big"], 1.0, places=9)


class TestRankNormalize(unittest.TestCase):
    def test_monotone_to_unit_interval(self):
        r = lm.rank_normalize([10.0, 20.0, 30.0, 40.0])
        np.testing.assert_allclose(r, [0.0, 1 / 3, 2 / 3, 1.0], atol=1e-12)

    def test_ties_get_mean_rank(self):
        r = lm.rank_normalize([5.0, 5.0, 9.0])
        # Beide 5er teilen die Raenge 0 und 1 -> 0.5, normiert auf /2
        np.testing.assert_allclose(r, [0.25, 0.25, 1.0], atol=1e-12)

    def test_nan_policy_worst_is_not_best(self):
        # nan heisst "Vorhersage fehlgeschlagen", nicht "fehlender Messwert".
        # Eine 0.5 oder gar 1.0 wuerde solche Records nach oben spuelen.
        r = lm.rank_normalize([1.0, 2.0, float("nan")], nan_policy="worst")
        self.assertEqual(r[2], 0.0)

    def test_nan_policy_median(self):
        r = lm.rank_normalize([1.0, 2.0, float("nan")], nan_policy="median")
        self.assertEqual(r[2], 0.5)

    def test_nan_policy_drop_keeps_nan(self):
        r = lm.rank_normalize([1.0, 2.0, float("nan")], nan_policy="drop")
        self.assertTrue(np.isnan(r[2]))

    def test_rank_normalization_is_metric_free(self):
        """Rangnormalisierung darf die Rangfolge nicht aendern (M3).

        Sie ist nur erlaubt, weil AUC_0.1 pro Epitop gerechnet wird und
        epitop-interne monotone Transformationen damit kostenlos sind.
        """
        raw = np.array([3.0, 1.0, 7.0, 2.0])
        r = lm.rank_normalize(raw)
        self.assertEqual(list(np.argsort(raw)), list(np.argsort(r)))


class TestFlipSign(unittest.TestCase):
    def test_lower_better_is_negated(self):
        np.testing.assert_allclose(
            lm.flip_sign([1.0, 5.0], "lower_better"), [-1.0, -5.0])

    def test_higher_better_unchanged(self):
        np.testing.assert_allclose(
            lm.flip_sign([1.0, 5.0], "higher_better"), [1.0, 5.0])

    def test_pae_ranking_after_flip(self):
        # Rohes PAE: kleiner = besser. Nach dem Dreh muss gross = besser sein.
        pae = [2.0, 10.0, 4.0]
        f = lm.flip_sign(pae, "lower_better")
        self.assertEqual(int(np.argmax(f)), 0)


class TestLogReg(unittest.TestCase):
    def test_recovers_informative_feature(self):
        """Nicht-trennbare Daten mit bekannter Richtung.

        Perfekt trennbare Daten waeren hier der falsche Test: die Likelihood
        ist dann unbeschraenkt, die Koeffizienten laufen weg und greifen
        dabei Rauschen im uninformativen Feature auf. Geprueft wird deshalb
        das Verhaeltnis, nicht der Absolutwert.
        """
        rng = np.random.default_rng(0)
        X = rng.normal(size=(2000, 2))
        p = 1.0 / (1.0 + np.exp(-2.0 * X[:, 0]))
        y = (rng.random(2000) < p).astype(float)
        m = lm.LogReg(l2=1.0).fit(X, y)
        self.assertGreater(m.beta[1], 1.0)
        self.assertGreater(abs(m.beta[1]), 5.0 * abs(m.beta[2]))

    def test_sample_weights_shift_fit(self):
        X = np.array([[0.0], [1.0]])
        y = np.array([0.0, 1.0])
        light = lm.LogReg(l2=1.0).fit(X, y, w=np.array([1.0, 1.0]))
        heavy = lm.LogReg(l2=1.0).fit(X, y, w=np.array([1.0, 50.0]))
        self.assertGreater(heavy.beta[1], light.beta[1])

    def test_converges_on_constant_feature(self):
        X = np.zeros((20, 1))
        y = np.array([1.0] * 10 + [0.0] * 10)
        m = lm.LogReg(l2=1.0).fit(X, y)
        self.assertTrue(np.all(np.isfinite(m.beta)))


class TestLabelConventions(unittest.TestCase):
    def _recs(self):
        return [
            {"name": "r1", "epitope_aa": "AAA", "pos": "1", "neg": "0", "ambiguous": "0"},
            {"name": "r2", "epitope_aa": "AAA", "pos": "0", "neg": "1", "ambiguous": "0"},
            {"name": "r3", "epitope_aa": "AAA", "pos": "0", "neg": "0", "ambiguous": "1"},
            {"name": "r4", "epitope_aa": "AAA", "pos": "0", "neg": "0", "ambiguous": "0"},
        ]

    def test_drop_ambiguous_e9(self):
        lab = lm.load_labels(self._recs(), "drop_ambiguous")
        self.assertEqual(lab, {"r1": 1, "r2": 0})
        self.assertNotIn("r3", lab)

    def test_ambiguous_as_negative_e15(self):
        lab = lm.load_labels(self._recs(), "ambiguous_neg")
        self.assertEqual(lab, {"r1": 1, "r2": 0, "r3": 0})

    def test_unlabeled_rows_are_ignored(self):
        # r4 hat 0/0/0 — das sind die Zielepitope, die kein Label haben.
        for conv in ("drop_ambiguous", "ambiguous_neg"):
            self.assertNotIn("r4", lm.load_labels(self._recs(), conv))


class TestFrequencyBaseline(unittest.TestCase):
    def test_inverse_frequency(self):
        recs = [
            {"name": "a", "A3": "CASS", "B3": "CASF"},
            {"name": "b", "A3": "CASS", "B3": "CASF"},
            {"name": "c", "A3": "CAXX", "B3": "CAYY"},
        ]
        f = lm.build_frequency_baseline(recs)
        self.assertAlmostEqual(f["a"], 0.5)
        self.assertAlmostEqual(f["c"], 1.0)

    def test_study_baseline_returns_rate_per_origin(self):
        recs = [{"name": n, "epitope_aa": "AAA"} for n in ("a", "b", "c", "d")]
        labels = {"a": 1, "b": 1, "c": 0, "d": 0}
        origin = {"a": "S1", "b": "S1", "c": "S2", "d": "S2"}
        m = lm.build_study_baseline(recs, labels, origin)
        self.assertAlmostEqual(m["S1"], 1.0)
        self.assertAlmostEqual(m["S2"], 0.0)

    def test_study_baseline_is_fold_dependent(self):
        """Das Feature darf nur aus Trainingsepitopen gebaut werden."""
        self.assertIn("study_positive_rate", lm.FOLD_DEPENDENT)


class TestStudyBaselineLeak(unittest.TestCase):
    """Regression fuer das Label-Leck vom 18.10.2026.

    `TCRvdb_10_2026.csv` enthaelt genau EINE data_origin. Eine
    Leave-one-out-Rate ueber den Gesamtdatensatz macht daraus
        (Summe_pos - eigenes_Label) / (n - 1),
    also eine streng monotone Funktion des eigenen Labels. Die Regression
    dreht das Vorzeichen und trennt perfekt: Gate 1 meldete macro = 1.0000
    fuer eine Baseline, deren Einzelfeatures bei 0.4999 und 0.4737 lagen.

    Der Test prueft, dass die Studienrate bei nur einer Studie **konstant**
    ist und damit keine Trennung mehr erlaubt.
    """

    def _dataset(self, n_per_ep=40, n_studies=1):
        rng = np.random.default_rng(7)
        records, scores, labels, origin = [], {}, {}, {}
        for ep in ("E1", "E2", "E3"):
            for i in range(n_per_ep):
                nm = f"{ep}_{i}"
                y = int(i % 2 == 0)
                records.append({"name": nm, "epitope_aa": ep,
                                "A3": f"CA{i}", "B3": f"CB{i}"})
                labels[nm] = y
                origin[nm] = f"S{i % n_studies}"
                scores[nm] = {"epitope": ep,
                              "pae_iface_alpha": float(rng.normal())}
        return lm.Dataset(records, scores, labels, origin)

    def test_single_study_rate_is_constant_within_fold(self):
        ds = self._dataset(n_studies=1)
        m = ds.study_map_for("E1")
        self.assertEqual(len(m), 1)
        X = ds.matrix("E1", [("study_positive_rate", "higher_better")], {},
                      m, "worst")
        # Alle Werte identisch -> keine Rangordnung -> keine Trennung
        self.assertEqual(len(set(X[:, 0].tolist())), 1)

    def test_single_study_baseline_is_not_predictive(self):
        ds = self._dataset(n_studies=1)
        macro, _ = lm.single_feature(ds, "study_positive_rate",
                                     "higher_better", {}, "worst",
                                     "mcclish", 0.1)
        # Konstantes Feature = Zufall. Vor dem Fix kam hier ~0.47 heraus und
        # im Modell 1.0000.
        self.assertAlmostEqual(macro, 0.5, places=6)

    def test_single_study_model_cannot_separate(self):
        ds = self._dataset(n_studies=1)
        macro, per, _, notes = lm.loeo(
            ds, [("study_positive_rate", "higher_better")], {}, "worst",
            2.0, 1.0, "mcclish", 0.1)
        self.assertLess(macro, 0.75, "konstantes Feature trennt — Leck zurueck")
        self.assertTrue(notes, "degenerierter Fall muss gemeldet werden")

    def test_two_studies_still_usable(self):
        # Mit echter Studienvarianz bleibt das Feature zulaessig.
        ds = self._dataset(n_studies=2)
        m = ds.study_map_for("E1")
        self.assertEqual(len(m), 2)


class TestHardRules(unittest.TestCase):
    """Harte Regeln muessen das Programm abbrechen, nicht warnen."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.rec = os.path.join(self.tmp.name, "rec.csv")
        self.sco = os.path.join(self.tmp.name, "sco.csv")

    def tearDown(self):
        self.tmp.cleanup()

    def _write(self, epitope):
        with open(self.rec, "w") as fh:
            fh.write("name,epitope_aa,A3,B3,pos,neg,ambiguous,vdjdb_score\n")
            for i in range(4):
                fh.write(f"r{i},{epitope},CASS{i},CASF{i},"
                         f"{i % 2},{1 - i % 2},0,0\n")
        with open(self.sco, "w") as fh:
            w = csv.writer(fh)
            w.writerow(["record_id", "epitope", "score", "pae_iface_alpha",
                        "pae_iface_beta", "cdr3_plddt"])
            for i in range(4):
                w.writerow([f"r{i}", epitope, 25.0 + i, 5.0 - i, 5.0 - i, 80 + i])

    def test_target_epitope_in_scores_aborts(self):
        # Zielepitop taucht auf und wird NICHT ausgeschlossen -> Abbruch
        self._write("LLWNGPMAV")
        with self.assertRaises(SystemExit) as cm:
            lm.main(["--scores", self.sco, "--records", self.rec,
                     "--exclude-epitopes", ""])
        self.assertIn("harte Regel 2", str(cm.exception))

    def test_more_than_three_features_is_allowed(self):
        """Der Drei-Feature-Deckel (E10) ist am 23.10.2026 aufgehoben.

        Frueher brach das Skript hier ab. Jetzt muss es durchlaufen — der
        Test haelt die Lockerung fest, damit sie nicht versehentlich
        zurueckkehrt.
        """
        # Zwei Epitope, damit LOEO ueberhaupt trainieren kann.
        with open(self.rec, "w") as fh:
            fh.write("name,epitope_aa,A3,B3,pos,neg,ambiguous,vdjdb_score\n")
            for ep in ("YLQPRTFLL", "GILGFVFTL"):
                for i in range(4):
                    fh.write(f"r{ep}{i},{ep},CASS{i},CASF{i},"
                             f"{i % 2},{1 - i % 2},0,0\n")
        with open(self.sco, "w") as fh:
            w = csv.writer(fh)
            w.writerow(["record_id", "epitope", "score", "pae_iface_alpha",
                        "pae_iface_beta", "cdr3_plddt", "iptm"])
            for ep in ("YLQPRTFLL", "GILGFVFTL"):
                for i in range(4):
                    w.writerow([f"r{ep}{i}", ep, 25.0 + i, 5.0 - i,
                                5.0 - i, 80 + i, 0.5 + i / 10])
        lm.main(["--scores", self.sco, "--records", self.rec,
                 "--features", "pae_iface_alpha,pae_iface_beta,"
                               "cdr3_plddt,iptm"])

    def test_unknown_feature_still_aborts(self):
        self._write("YLQPRTFLL")
        with self.assertRaises(SystemExit) as cm:
            lm.main(["--scores", self.sco, "--records", self.rec,
                     "--features", "gibtsnicht"])
        self.assertIn("unbekannte Features", str(cm.exception))

    def test_missing_label_columns_aborts(self):
        with open(self.rec, "w") as fh:
            fh.write("name,epitope_aa,A3,B3\nr0,YLQPRTFLL,C,C\n")
        with open(self.sco, "w") as fh:
            fh.write("record_id,epitope,score,pae_iface_alpha\n"
                     "r0,YLQPRTFLL,25.0,5.0\n")
        with self.assertRaises(SystemExit) as cm:
            lm.main(["--scores", self.sco, "--records", self.rec])
        self.assertIn("harte Regel 3", str(cm.exception))

    def test_unknown_feature_aborts(self):
        self._write("YLQPRTFLL")
        with self.assertRaises(SystemExit):
            lm.main(["--scores", self.sco, "--records", self.rec,
                     "--features", "erfundenes_feature"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
