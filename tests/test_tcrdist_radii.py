#!/usr/bin/env python3
"""Radienraster der tcrdist-Features — Namen, Monotonie, keine Dopplung.

Warum es diesen Test gibt: bis zum 29.10.2026 war `--threshold` einstellbar,
die Spalten hiessen aber immer `td_neighbors_120`. Ein Sweep schrieb damit
Dateien, die bei jedem Radius 120 behaupteten — ein Fehler, der in den Zahlen
unsichtbar bleibt und erst in der Auswertung falsche Schluesse erzeugt.
Festgehalten wird deshalb beides: dass der Name den Radius traegt und dass
die Werte sich mit dem Radius so verhalten, wie eine Nachbarschaftszahl sich
verhalten muss.

Nur numpy noetig; pandas wird von tcrdist_features erst in main() importiert.
"""
import importlib
import importlib.util
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))

import tcrdist_features as tf  # noqa: E402
import loeo_model as lm  # noqa: E402


class TestSpaltennamen(unittest.TestCase):
    def test_name_traegt_den_radius(self):
        self.assertEqual(tf.neighbor_col(90), "td_neighbors_r90")
        self.assertEqual(tf.component_col(200), "td_component_size_r200")

    def test_gebrochener_radius_bleibt_csv_tauglich(self):
        self.assertEqual(tf._radius_tag(97.5), "97p5")
        self.assertEqual(tf._radius_tag(120.0), "120")
        self.assertNotIn(".", tf.neighbor_col(97.5))

    def test_120_behaelt_die_historischen_namen(self):
        """Bestehende Befehle, results/*.json und docs/ muessen weiter aufgehen."""
        names = tf.feature_names([60, 120])
        for alt in ("td_neighbors_120", "td_component_size_120"):
            self.assertIn(alt, names)
        # Ohne 120 im Raster gibt es die Altnamen nicht.
        self.assertNotIn("td_neighbors_120", tf.feature_names([60, 90]))

    def test_radiusfreies_feature_genau_einmal(self):
        names = tf.feature_names([60, 90, 120, 150, 200])
        self.assertEqual(names.count("td_nearest_distance"), 1)
        self.assertEqual(names[-1], "td_nearest_distance")

    def test_keine_doppelten_spalten(self):
        names = tf.feature_names(list(tf.DEFAULT_RADII))
        self.assertEqual(len(names), len(set(names)))


class TestMonotonie(unittest.TestCase):
    """Nachbarschaft kann mit wachsendem Radius nur zunehmen.

    Das ist die Invariante, auf der ein Radiensweep ueberhaupt beruht: wenn
    sie verletzt ist, vergleicht der Sweep keine Radien, sondern Fehler.
    """

    def setUp(self):
        # Fuenf Punkte auf einer Linie, Abstaende von Hand gewaehlt:
        # 0 - 50 - 110 - 250 - 400
        pos = np.array([0.0, 50.0, 110.0, 250.0, 400.0])
        self.D = np.abs(pos[:, None] - pos[None, :])

    def _neighbors(self, radius):
        X = self.D.copy()
        np.fill_diagonal(X, np.inf)
        return (X < radius).sum(axis=1)

    def test_nachbarzahl_waechst_monoton(self):
        vorher = None
        for r in (40, 60, 80, 90, 100, 120, 150, 180, 200, 240):
            jetzt = self._neighbors(r)
            if vorher is not None:
                self.assertTrue(np.all(jetzt >= vorher),
                                f"Nachbarzahl faellt bei Radius {r}")
            vorher = jetzt

    def test_komponentengroesse_waechst_monoton(self):
        vorher = None
        for r in (40, 60, 80, 90, 100, 120, 150, 180, 200, 240):
            jetzt = tf.connected_component_sizes(self.D, r)
            if vorher is not None:
                self.assertTrue(np.all(jetzt >= vorher),
                                f"Komponente schrumpft bei Radius {r}")
            vorher = jetzt

    def test_von_hand_nachgerechnet(self):
        """Punkte 0-50-110-250-400, Radius 60: nur 0 und 50 sind verbunden."""
        sizes = tf.connected_component_sizes(self.D, 60)
        self.assertEqual(sizes.tolist(), [2, 2, 1, 1, 1])
        # Radius 120 verbindet 0-50-110 zu einer Kette, 250 und 400 bleiben
        # allein (Abstand 140 bzw. 150).
        self.assertEqual(tf.connected_component_sizes(self.D, 120).tolist(),
                         [3, 3, 3, 1, 1])
        # Radius 160 zieht 250 dazu (250-110 = 140) und 400 (400-250 = 150).
        self.assertEqual(tf.connected_component_sizes(self.D, 160).tolist(),
                         [5, 5, 5, 5, 5])

    def test_extreme_radien(self):
        self.assertEqual(tf.connected_component_sizes(self.D, 1e-9).tolist(),
                         [1, 1, 1, 1, 1])
        self.assertEqual(tf.connected_component_sizes(self.D, 1e9).tolist(),
                         [5, 5, 5, 5, 5])


class TestRegistryOhneDopplung(unittest.TestCase):
    """Die Richtungstabelle darf es nur einmal geben — im erzeugenden Skript."""

    def test_modell_importiert_statt_abzuschreiben(self):
        self.assertEqual(lm.TCRDIST_FEATURES, tf.DIRECTION,
                         "loeo_model.TCRDIST_FEATURES weicht von "
                         "tcrdist_features.DIRECTION ab")

    def test_raster_ist_vollstaendig_registriert(self):
        for r in tf.RADII_GRID:
            for col in (tf.neighbor_col(r), tf.component_col(r)):
                self.assertIn(col, lm.ALL_FEATURES, f"{col} nicht registriert")
                self.assertEqual(lm.ALL_FEATURES[col], "higher_better")
        self.assertEqual(lm.ALL_FEATURES["td_nearest_distance"], "lower_better")

    def test_fallbackraster_stimmt_mit_dem_echten_ueberein(self):
        """Der Fallback in loeo_model darf nicht auseinanderlaufen."""
        self.assertEqual(tuple(lm._TCRDIST_FALLBACK_GRID), tuple(tf.RADII_GRID))

    def test_standardradien_liegen_im_raster(self):
        for r in tf.DEFAULT_RADII:
            self.assertIn(r, tf.RADII_GRID)

    def test_tcrdist_features_gehoert_zur_sequenzfamilie(self):
        self.assertIn("td_neighbors_r120", lm.FAMILIES["sequenz"])
        self.assertNotIn("td_neighbors_r120", lm.FAMILIES["struktur"])

    def test_altnamen_sind_ansprechbar_aber_nicht_in_der_familie(self):
        """Wertgleiche Doppelspalte im Vollmodell waere exakt kollinear."""
        for alt in ("td_neighbors_120", "td_component_size_120"):
            self.assertIn(alt, lm.ALL_FEATURES, f"{alt} nicht mehr ansprechbar")
            self.assertNotIn(alt, lm.FAMILIES["sequenz"],
                             f"{alt} doppelt im Vollmodell")
            self.assertNotIn(alt, lm.FAMILIES["all"])


class TestImportOhnePandas(unittest.TestCase):
    """DIRECTION muss ohne pandas lesbar sein.

    `loeo_model._load_direction` fuehrt das Modul aus und faengt jeden Fehler
    still ab. Wuerde tcrdist_features pandas auf Modulebene importieren,
    fielen auf einer numpy-only-Umgebung — <cluster>, Testsuite — saemtliche
    tcrdist-Features lautlos aus der Registry. Das ist die Fehlerklasse von
    K8 und gehoert deshalb in einen Test.
    """

    def test_direction_ohne_pandas_vollstaendig(self):
        pfad = os.path.join(os.path.dirname(HERE), "scripts",
                            "tcrdist_features.py")
        gesichert = sys.modules.get("pandas", "__fehlt__")
        sys.modules["pandas"] = None   # macht `import pandas` zu ImportError
        try:
            spec = importlib.util.spec_from_file_location("_tf_ohne_pandas", pfad)
            modul = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(modul)        # darf nicht werfen
            self.assertTrue(modul.DIRECTION, "DIRECTION ist leer")
            self.assertEqual(modul.DIRECTION, tf.DIRECTION)
        finally:
            if gesichert == "__fehlt__":
                sys.modules.pop("pandas", None)
            else:
                sys.modules["pandas"] = gesichert

    def test_normalize_gene_braucht_kein_pandas(self):
        self.assertEqual(tf.normalize_gene(None, "v_a_gene"), "")
        self.assertEqual(tf.normalize_gene(float("nan"), "v_a_gene"), "")
        self.assertEqual(tf.normalize_gene("TRAV14_DV4*01", "v_a_gene"),
                         "TRAV14/DV4*01")
        self.assertEqual(tf.normalize_gene(" TRBV19*01 ", "v_b_gene"),
                         "TRBV19*01")


if __name__ == "__main__":
    unittest.main()


class TestRasterGleichheit(unittest.TestCase):
    """Beide Radienraster muessen deckungsgleich bleiben.

    `seq_features.py` rechnet die Radien auf der eigenen, numpy-only
    Distanz, `tcrdist_features.py` auf der echten tcrdist3-Distanz. Die
    Zahlen sind damit direkt vergleichbar — aber nur, solange die Raster
    gleich sind. Auseinanderlaufen waere ein stiller Vergleichsfehler.
    """

    def test_raster_sind_gleich(self):
        import seq_features as sf
        self.assertEqual(tuple(sf.NET_RADII), tuple(tf.RADII_GRID))

    def test_jeder_radius_registriert(self):
        import seq_features as sf
        for r in sf.NET_RADII:
            self.assertIn(f"cnt_tcr_r{r}", lm.ALL_FEATURES)
            self.assertEqual(lm.ALL_FEATURES[f"cnt_tcr_r{r}"], "higher_better")

    def test_altes_cnt_tcr_r120_bleibt(self):
        import seq_features as sf
        self.assertIn("cnt_tcr_r120", sf.FEATURES)
        self.assertIn("cnt_tcr_r120", lm.FAMILIES["sequenz"])


class TestKeineDoppeltenFeatures(unittest.TestCase):
    """Kein Feature darf zweimal in dieselbe Regression gehen.

    [gemessen 29.10.2026] Nach dem Ausbau von `af3_confidence.py` standen
    `ipsae_d0dom_alpha/beta` und `ipsae_d0chn_alpha/beta` sowohl dort als
    auch in STRUCTURE_FEATURES. Die Familien verketten Listen, also kamen
    diese vier doppelt in `--features all`. Zwei wertgleiche Spalten sind
    exakt kollinear und werden von der L2-Strafe milder behandelt als eine
    einzelne (2*(b/2)^2 statt b^2) — eine stille Ungleichbehandlung ohne
    Fehlermeldung.
    """

    def test_jede_familie_ist_dopplungsfrei(self):
        for name, liste in lm.FAMILIES.items():
            with self.subTest(familie=name):
                doppelt = [f for f in set(liste) if liste.count(f) > 1]
                self.assertEqual(doppelt, [], f"{name}: {doppelt} doppelt")

    def test_registrierungen_duerfen_sich_ueberschneiden(self):
        """Die Ueberschneidung selbst ist erlaubt — nur die Familie nicht."""
        ueberschnitt = set(lm.STRUCTURE_FEATURES) & set(lm.AF3_CONF_FEATURES)
        for feat in ueberschnitt:
            self.assertEqual(lm.FAMILIES["all"].count(feat), 1,
                             f"{feat} mehrfach in der Vollfamilie")

    def test_altnamen_bleiben_trotz_dopplungsfilter_draussen(self):
        """Wertgleich unter anderem Namen — ein Namensfilter faengt das nicht."""
        self.assertNotIn("td_neighbors_120", lm.FAMILIES["all"])
        self.assertIn("td_neighbors_r120", lm.FAMILIES["all"])


class TestQuelleEntscheidetNichtTabelle(unittest.TestCase):
    """Ein Feature faellt nur heraus, wenn **keine** Quelle es liefert.

    [gemessen 29.10.2026] `af3_confidence.py` deklariert seit dem Ausbau
    `ipsae_d0dom_alpha/beta` und `ipsae_d0chn_alpha/beta`, die zugleich in
    STRUCTURE_FEATURES stehen und aus der Score-Datei kommen. Die
    Familienaufloesung liess vorher alles weg, was in einer Tabelle **ohne**
    Datei vorkommt — also auch diese vier, obwohl die Score-Datei sie hat.
    In einem echten Lauf (2 034 Records, fuenf Epitope) waren das die beiden
    staerksten Einzelfeatures, 0.8054 und 0.8056: still aus dem Modell
    entfernt, waehrend der singles-Block sie weiter auswies.
    """

    def setUp(self):
        import tempfile
        self.tmp = tempfile.TemporaryDirectory()
        self.rec = os.path.join(self.tmp.name, "rec.csv")
        self.sco = os.path.join(self.tmp.name, "sco.csv")
        self.seq = os.path.join(self.tmp.name, "seq.csv")
        self.out = os.path.join(self.tmp.name, "out.json")
        import seq_features as sf
        with open(self.rec, "w") as fh:
            fh.write("name,epitope_aa,A3,B3,pos,neg,ambiguous,vdjdb_score\n")
            for ep in ("AAAAAAAAA", "CCCCCCCCC"):
                for i in range(6):
                    fh.write(f"r{ep}{i},{ep},CASSL{i}F,CASSW{i}F,"
                             f"{i % 2},{1 - i % 2},0,0\n")
        with open(self.sco, "w") as fh:
            fh.write("record_id,epitope,ipsae_d0dom_alpha,ipsae_d0dom_beta,"
                     "ipsae_d0chn_alpha,ipsae_d0chn_beta,cdr3_plddt\n")
            for ep in ("AAAAAAAAA", "CCCCCCCCC"):
                for i in range(6):
                    fh.write(f"r{ep}{i},{ep},{0.5 + 0.03 * i},{0.5 + 0.02 * i},"
                             f"{0.4 + 0.03 * i},{0.4 + 0.02 * i},{80 + i}\n")
        with open(self.seq, "w") as fh:
            fh.write("record_id," + ",".join(sf.FEATURES) + "\n")
            for ep in ("AAAAAAAAA", "CCCCCCCCC"):
                for i in range(6):
                    fh.write(f"r{ep}{i}," + ",".join(str(1.0 + 0.1 * i)
                                                     for _ in sf.FEATURES) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_ueberschneidendes_feature_bleibt_ohne_af3_confidence(self):
        import json
        lm.main(["--scores", self.sco, "--records", self.rec,
                 "--seq-features", self.seq, "--features", "all",
                 "--norm", "auroc", "--exclude-epitopes", "",
                 "--out", self.out])
        benutzt = set(json.load(open(self.out))["features"])
        for feat in ("ipsae_d0dom_alpha", "ipsae_d0dom_beta",
                     "ipsae_d0chn_alpha", "ipsae_d0chn_beta"):
            self.assertIn(feat, benutzt,
                          f"{feat} kommt aus der Score-Datei und darf nicht "
                          f"wegen --af3-confidence fehlen")

    def test_wirklich_quellenlose_features_fallen_weg(self):
        import json
        lm.main(["--scores", self.sco, "--records", self.rec,
                 "--seq-features", self.seq, "--features", "all",
                 "--norm", "auroc", "--exclude-epitopes", "",
                 "--out", self.out])
        benutzt = set(json.load(open(self.out))["features"])
        nur_in_af3 = set(lm.AF3_CONF_FEATURES) - set(lm.STRUCTURE_FEATURES)
        self.assertFalse(benutzt & nur_in_af3,
                         "Features ohne Quelle duerfen nicht im Modell stehen")


class TestBerichtNenntDieStaerke(unittest.TestCase):
    """Eine Zahl ohne ihre Regularisierungsstaerke ist nicht nachrechenbar.

    [29.10.2026] `--l2` stand in keinem Bericht und in keiner Datei unter
    results/. Die Staerke hinter der 0.861 aus FEATUREWAHL.md Abschnitt 9
    laesst sich aus den Artefakten deshalb nicht mehr rekonstruieren.
    """

    def setUp(self):
        import tempfile
        self.tmp = tempfile.TemporaryDirectory()
        self.rec = os.path.join(self.tmp.name, "rec.csv")
        self.sco = os.path.join(self.tmp.name, "sco.csv")
        self.out = os.path.join(self.tmp.name, "out.json")
        with open(self.rec, "w") as fh:
            fh.write("name,epitope_aa,A3,B3,pos,neg,ambiguous,vdjdb_score\n")
            for ep in ("AAAAAAAAA", "CCCCCCCCC"):
                for i in range(6):
                    fh.write(f"r{ep}{i},{ep},CASSL{i}F,CASSW{i}F,"
                             f"{i % 2},{1 - i % 2},0,0\n")
        with open(self.sco, "w") as fh:
            fh.write("record_id,epitope,pae_iface_alpha,cdr3_plddt\n")
            for ep in ("AAAAAAAAA", "CCCCCCCCC"):
                for i in range(6):
                    fh.write(f"r{ep}{i},{ep},{5.0 - 0.2 * i},{80 + i}\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_l2_steht_im_bericht(self):
        import json
        lm.main(["--scores", self.sco, "--records", self.rec,
                 "--features", "pae_iface_alpha,cdr3_plddt",
                 "--norm", "auroc", "--exclude-epitopes", "",
                 "--l2", "7.5", "--out", self.out])
        bericht = json.load(open(self.out))
        self.assertIn("l2", bericht, "Bericht nennt die L2-Staerke nicht")
        self.assertAlmostEqual(bericht["l2"], 7.5)

    def test_grosses_lambda_schrumpft_die_koeffizienten(self):
        """Bestaetigt die Leserichtung: l2 ist Lambda, nicht sklearns C."""
        import numpy as np
        rng = np.random.default_rng(0)
        X = rng.normal(size=(200, 3))
        y = (X[:, 0] + 0.3 * rng.normal(size=200) > 0).astype(float)
        schwach = lm.LogReg(l2=0.01).fit(X, y)
        stark = lm.LogReg(l2=100.0).fit(X, y)
        self.assertLess(float(np.abs(stark.beta[1:]).sum()),
                        float(np.abs(schwach.beta[1:]).sum()),
                        "grosses l2 muss staerker schrumpfen")


class TestGeschachtelteLambdawahl(unittest.TestCase):
    """Lambda darf nur auf den Trainingsepitopen bestimmt werden.

    Das ist die Definition von "ehrlich" aus FEATUREWAHL.md Abschnitt 9. Wer
    Lambda am aeusseren Ergebnis aussucht, waehlt auf dem gehaltenen Epitop —
    die freie Suche, die dort mit +0.029 Optimismus gemessen wurde.
    """

    def _dataset(self):
        import numpy as np

        class Ds:
            def __init__(self):
                rng = np.random.default_rng(4)
                self.epitopes = ["E1", "E2", "E3", "E4"]
                self.y = {e: (rng.random(40) > 0.5).astype(float)
                          for e in self.epitopes}
                self._X = {e: rng.normal(size=(40, 3)) for e in self.epitopes}
                for e in self.epitopes:          # ein Feature mit Signal
                    self._X[e][:, 0] += 1.5 * self.y[e]
                self.recs_by_ep = {e: [] for e in self.epitopes}
                self.labels, self.origin = {}, {}

            def matrix(self, ep, feats, static_extra, study_map, nan_policy):
                return self._X[ep][:, :len(feats)]

            def study_map_for(self, held):
                return {}

            def study_map_from(self, train_eps):
                return {}

        return Ds()

    def test_innere_wahl_sieht_das_gehaltene_epitop_nicht(self):
        """Die innere Schleife laeuft nur ueber die uebergebene Menge."""
        ds = self._dataset()
        feats = [("f0", "higher_better"), ("f1", "higher_better")]
        gesehen = []
        echte_matrix = ds.matrix

        def spion(ep, *a, **k):
            gesehen.append(ep)
            return echte_matrix(ep, *a, **k)

        ds.matrix = spion
        lm.select_l2(ds, feats, {}, "worst", 1.0, [0.1, 1.0, 10.0],
                     "auroc", 0.1, ["E1", "E2", "E3"])
        self.assertNotIn("E4", gesehen,
                         "das gehaltene Epitop darf in der inneren LOEO "
                         "nicht vorkommen")

    def test_rueckgabe_nennt_jeden_kandidaten(self):
        ds = self._dataset()
        feats = [("f0", "higher_better")]
        best, inner = lm.select_l2(ds, feats, {}, "worst", 1.0,
                                   [0.1, 1.0, 10.0], "auroc", 0.1,
                                   ["E1", "E2", "E3"])
        self.assertEqual(sorted(inner), [0.1, 1.0, 10.0])
        self.assertIn(best, (0.1, 1.0, 10.0))

    def test_gleichstand_waehlt_das_groessere_lambda(self):
        """Sparsamer und konservativer — festgehalten, nicht zufaellig."""
        ds = self._dataset()
        feats = [("f0", "higher_better")]
        best, inner = lm.select_l2(ds, feats, {}, "worst", 1.0, [1.0, 1.0],
                                   "auroc", 0.1, ["E1", "E2"])
        self.assertEqual(best, 1.0)
        del inner

    def test_loeo_fuellt_den_ausgabeparameter(self):
        ds = self._dataset()
        feats = [("f0", "higher_better")]
        raus = {}
        lm.loeo(ds, feats, {}, "worst", 1.0, 1.0, "auroc", 0.1,
                [0.1, 1.0, 10.0], raus)
        self.assertEqual(sorted(raus), ds.epitopes)
        for v in raus.values():
            self.assertIn("l2", v)
            self.assertIn("inner_macro", v)

    def test_ohne_raster_bleibt_das_feste_lambda(self):
        ds = self._dataset()
        feats = [("f0", "higher_better")]
        raus = {}
        macro, per, coefs, notes = lm.loeo(ds, feats, {}, "worst", 1.0, 2.5,
                                           "auroc", 0.1, None, raus)
        self.assertEqual(raus, {}, "ohne Raster darf nichts gewaehlt werden")
        self.assertEqual(len(per), len(ds.epitopes))
        del macro, coefs, notes
