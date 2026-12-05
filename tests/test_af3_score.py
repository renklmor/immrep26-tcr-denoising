#!/usr/bin/env python3
"""Unit-Tests fuer scripts/af3_score.py.

Gegen **fabrizierte** AF3-Outputs (tests/synthetic_af3.py), deren
Erwartungswerte von Hand nachrechenbar sind. Die Verifikation gegen echte
Strukturen laeuft getrennt ueber scripts/verify_against_cluster.sh.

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

import synthetic_af3 as syn          # noqa: E402
import af3_score                     # noqa: E402


def run_scorer(struct_root, records_csv, out_csv, **flags):
    argv = ["--struct-root", struct_root, "--records", records_csv,
            "--out", out_csv, "--quiet"]
    for k, v in flags.items():
        argv += [f"--{k.replace('_', '-')}", str(v)]
    af3_score.main(argv)
    with open(out_csv, newline="") as fh:
        return list(csv.DictReader(fh))


def f(row, key):
    v = row[key]
    return float("nan") if v in ("", "nan") else float(v)


class ScorerBase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = os.path.join(self.tmp.name, "struct")
        os.makedirs(self.root, exist_ok=True)
        self.csv_path = os.path.join(self.tmp.name, "records.csv")
        self.out = os.path.join(self.tmp.name, "out.csv")

    def tearDown(self):
        self.tmp.cleanup()


class TestSingleSeed(ScorerBase):
    """Ein Seed, alle Werte von Hand nachgerechnet.

    Gerechnet fuer die **woertliche** Fassung der Asymmetrieregel, die seit
    E16 (20.10.2026) nicht mehr der Default ist. Die Flags stehen deshalb
    hier explizit; den neuen Default prueft TestAsymmetryDefault.

    alpha: Hinrichtung 2.0, Rueckrichtung 4.0  -> asym max = 4.0
    beta:  Hinrichtung 1.0, Rueckrichtung 3.0  -> asym max = 3.0
    tcr:   max(4.0, 3.0) = 4.0                 -> score = 31 - 4 = 27
    """

    def setUp(self):
        super().setUp()
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_one", {1: blocks})
        syn.write_records_csv(self.csv_path, ["SYNTH_one"])
        self.row = run_scorer(self.root, self.csv_path, self.out,
                              asym="max", tcr_combine="max")[0]

    def test_interface_pae_alpha_beta(self):
        self.assertAlmostEqual(f(self.row, "pae_iface_alpha"), 4.0, places=6)
        self.assertAlmostEqual(f(self.row, "pae_iface_beta"), 3.0, places=6)

    def test_combined_and_score(self):
        self.assertAlmostEqual(f(self.row, "pae_iface_tcr"), 4.0, places=6)
        self.assertAlmostEqual(f(self.row, "score"), 27.0, places=6)

    def test_interface_membership_is_geometric(self):
        # TCRalpha: Residuen 1,2 liegen 5 A vom Peptid, 3,4 liegen 20 A weg.
        self.assertEqual(int(f(self.row, "n_iface_res_alpha")), 2)
        self.assertEqual(int(f(self.row, "n_iface_res_beta")), 1)
        # Peptid{1,2} x TCRalpha{1,2} = 4 Paare; Peptid{1} x TCRbeta{1} = 1
        self.assertEqual(int(f(self.row, "n_iface_pairs_alpha")), 4)
        self.assertEqual(int(f(self.row, "n_iface_pairs_beta")), 1)

    def test_cdr3_plddt_uses_cdr3_residues_only(self):
        # TCRalpha B-Faktoren 50,80,90,100; CDR3alpha = Residuen 2-4
        self.assertAlmostEqual(f(self.row, "cdr3_plddt_alpha"), 90.0, places=6)
        # TCRbeta 10,60,70,80; CDR3beta = Residuen 2-4
        self.assertAlmostEqual(f(self.row, "cdr3_plddt_beta"), 70.0, places=6)
        self.assertAlmostEqual(f(self.row, "cdr3_plddt"), 80.0, places=6)

    def test_chain_map_is_verified_not_assumed(self):
        self.assertIn("peptide=C", self.row["chain_map"])
        self.assertIn("tra=D", self.row["chain_map"])
        self.assertIn("trb=E", self.row["chain_map"])

    def test_contract_columns_present_and_ordered(self):
        with open(self.out, newline="") as fh:
            header = next(csv.reader(fh))
        self.assertEqual(header[:3], ["record_id", "epitope", "score"])


class TestAsymmetryFlags(ScorerBase):
    def setUp(self):
        super().setUp()
        self.blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_asym", {1: self.blocks})
        syn.write_records_csv(self.csv_path, ["SYNTH_asym"])

    def test_asym_min_and_mean(self):
        r = run_scorer(self.root, self.csv_path, self.out, asym="min")[0]
        self.assertAlmostEqual(f(r, "pae_iface_alpha"), 2.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_beta"), 1.0, places=6)
        r = run_scorer(self.root, self.csv_path, self.out, asym="mean")[0]
        self.assertAlmostEqual(f(r, "pae_iface_alpha"), 3.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_beta"), 2.0, places=6)

    def test_tcr_combine_changes_only_combined_column(self):
        r = run_scorer(self.root, self.csv_path, self.out, asym="max",
                       tcr_combine="min")[0]
        self.assertAlmostEqual(f(r, "pae_iface_alpha"), 4.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_beta"), 3.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_tcr"), 3.0, places=6)
        self.assertAlmostEqual(f(r, "score"), 28.0, places=6)


class TestAsymmetryDefault(ScorerBase):
    """E16: ohne Flags gilt die richtungserhaltende Lesart, also `min`.

    Das ist eine Festlegung, keine Messung — der Test haelt sie fest, damit
    ein stiller Wechsel des Defaults auffaellt.
    """

    def setUp(self):
        super().setUp()
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_def", {1: blocks})
        syn.write_records_csv(self.csv_path, ["SYNTH_def"])

    def test_default_is_direction_preserving_min(self):
        r = run_scorer(self.root, self.csv_path, self.out)[0]
        self.assertAlmostEqual(f(r, "pae_iface_alpha"), 2.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_beta"), 1.0, places=6)
        self.assertAlmostEqual(f(r, "pae_iface_tcr"), 1.0, places=6)
        self.assertAlmostEqual(f(r, "score"), 30.0, places=6)


class TestFiveChains(ScorerBase):
    """Der 5-Ketten-Fall (B2M-Analogon).

    Die Zusatzkette B verschiebt jeden Tokenindex ab C um 4. Die
    Peptid:TCR-Werte muessen identisch bleiben — sonst indexiert der Scorer
    ueber Positionen statt ueber (Kette, Residuum).
    """

    def test_identical_to_four_chain_case(self):
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_c4", {1: blocks}, five=False)
        syn.write_record(self.root, "SYNTH_c5", {1: blocks}, five=True)
        syn.write_records_csv(self.csv_path, ["SYNTH_c4", "SYNTH_c5"])
        rows = {r["record_id"]: r for r in
                run_scorer(self.root, self.csv_path, self.out)}
        for col in ("pae_iface_alpha", "pae_iface_beta", "pae_iface_tcr",
                    "score", "cdr3_plddt_alpha", "cdr3_plddt_beta"):
            self.assertAlmostEqual(f(rows["SYNTH_c4"], col),
                                   f(rows["SYNTH_c5"], col), places=6,
                                   msg=f"{col} weicht zwischen 4 und 5 Ketten ab")

    def test_extra_chain_not_in_tcr_interface(self):
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_c5b", {1: blocks}, five=True)
        syn.write_records_csv(self.csv_path, ["SYNTH_c5b"])
        r = run_scorer(self.root, self.csv_path, self.out)[0]
        self.assertEqual(int(f(r, "n_iface_res_alpha")), 2)
        self.assertEqual(int(f(r, "n_iface_res_beta")), 1)


class TestEmptyInterface(ScorerBase):
    """Randfall: TCR 500 A entfernt, kein Residuum im 8-A-Interface."""

    def setUp(self):
        super().setUp()
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_far", {1: blocks}, far_tcr=True)
        syn.write_records_csv(self.csv_path, ["SYNTH_far"])
        self.row = run_scorer(self.root, self.csv_path, self.out)[0]

    def test_no_crash_and_nan_not_zero(self):
        # Entscheidend: NICHT 0.0. Eine 0 waere ein perfekter PAE und wuerde
        # den Record faelschlich an die Spitze der Rangliste setzen.
        self.assertTrue(math.isnan(f(self.row, "pae_iface_alpha")))
        self.assertTrue(math.isnan(f(self.row, "pae_iface_beta")))
        self.assertTrue(math.isnan(f(self.row, "pae_iface_tcr")))
        self.assertTrue(math.isnan(f(self.row, "score")))

    def test_pair_counts_zero(self):
        self.assertEqual(int(f(self.row, "n_iface_pairs_alpha")), 0)
        self.assertEqual(int(f(self.row, "n_iface_res_alpha")), 0)

    def test_cdr3_plddt_still_defined(self):
        # pLDDT haengt nicht am Interface und muss weiter nutzbar sein.
        self.assertAlmostEqual(f(self.row, "cdr3_plddt_alpha"), 90.0, places=6)


class TestSeedAggregation(ScorerBase):
    """Drei Seeds mit bekannten tcr-Werten: 4.0, 8.0, 3.0.

    Die Werte setzen die woertliche Asymmetriefassung voraus; die Flags
    stehen deshalb explizit, damit der E16-Default die Erwartungswerte
    nicht verschiebt. Geprueft wird hier die Seed-Aggregation, nichts sonst.
    """

    def setUp(self):
        super().setUp()
        beta = syn.beta_blocks(1.0, 3.0)          # beta konstant -> 3.0
        seeds = {
            1: syn.alpha_blocks(2.0, 4.0) + beta,  # alpha 4.0 -> tcr 4.0
            2: syn.alpha_blocks(6.0, 8.0) + beta,  # alpha 8.0 -> tcr 8.0
            3: syn.alpha_blocks(0.5, 1.0) + beta,  # alpha 1.0 -> tcr 3.0
        }
        syn.write_record(self.root, "SYNTH_seeds", seeds)
        syn.write_records_csv(self.csv_path, ["SYNTH_seeds"])

    def test_n_seeds_detected(self):
        r = run_scorer(self.root, self.csv_path, self.out)[0]
        self.assertEqual(int(f(r, "n_seeds")), 3)

    def test_max_picks_best_pose_lowest_raw_pae(self):
        # E8: "max ueber die Seeds (beste Pose nach der Primaermetrik)".
        # PAE ist kleiner=besser, die beste Pose ist also tcr = 3.0.
        r = run_scorer(self.root, self.csv_path, self.out, asym="max", tcr_combine="max", seed_agg="max")[0]
        self.assertAlmostEqual(f(r, "pae_iface_tcr"), 3.0, places=6)
        self.assertAlmostEqual(f(r, "score"), 28.0, places=6)
        self.assertEqual(r["seed_selected"], "3")

    def test_mean_averages_over_seeds(self):
        # mean(4.0, 8.0, 3.0) = 5.0 -> score 26.0
        r = run_scorer(self.root, self.csv_path, self.out, asym="max", tcr_combine="max", seed_agg="mean")[0]
        self.assertAlmostEqual(f(r, "pae_iface_tcr"), 5.0, places=6)
        self.assertAlmostEqual(f(r, "score"), 26.0, places=6)
        self.assertEqual(r["seed_selected"], "mean")

    def test_spread_reported(self):
        r = run_scorer(self.root, self.csv_path, self.out, asym="max", tcr_combine="max", seed_agg="mean")[0]
        self.assertAlmostEqual(f(r, "seed_pae_spread"), 5.0, places=6)  # 8.0 - 3.0

    def test_best_cdr3plddt_selects_a_real_seed(self):
        # Alle Seeds haben dieselbe Struktur, also denselben CDR3-pLDDT.
        # Der Test prueft nur, dass eine echte Pose gewaehlt wird und der
        # Wert nicht gemittelt ist.
        r = run_scorer(self.root, self.csv_path, self.out,
                       asym="max", tcr_combine="max",
                       seed_agg="best_cdr3plddt")[0]
        self.assertIn(r["seed_selected"], {"1", "2", "3"})
        self.assertIn(round(f(r, "pae_iface_tcr"), 6), {4.0, 8.0, 3.0})


class TestRankInvariance(ScorerBase):
    """Die Konstante 31 ist ein No-op fuer eine Rangmetrik.

    Belegt die Behauptung aus ENTSCHEIDUNGEN.md empirisch: die Rangfolge nach `score`
    ist exakt die Umkehrung der Rangfolge nach rohem Interface-PAE.
    """

    def test_score_ranking_is_reverse_of_raw_pae(self):
        beta = syn.beta_blocks(0.5, 0.5)
        names = []
        for i, v in enumerate([1.0, 7.5, 3.25, 12.0, 0.75], start=1):
            n = f"SYNTH_rank{i}"
            syn.write_record(self.root, n, {1: syn.alpha_blocks(v, v) + beta})
            names.append(n)
        syn.write_records_csv(self.csv_path, names)
        rows = run_scorer(self.root, self.csv_path, self.out)
        by_raw = [r["record_id"] for r in
                  sorted(rows, key=lambda r: f(r, "pae_iface_tcr"))]
        by_score = [r["record_id"] for r in
                    sorted(rows, key=lambda r: -f(r, "score"))]
        self.assertEqual(by_raw, by_score)


class TestChainIdentificationFailures(ScorerBase):
    """Fehlschlaege muessen den Record ueberspringen, nicht stillschweigend
    auf die Konvention A/C/D/E zurueckfallen."""

    def test_ambiguous_cdr3_is_skipped(self):
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_amb", {1: blocks})
        # "C" kommt in "CAAW" und in "CSSF" vor -> mehrdeutig
        with open(self.csv_path, "w") as fh:
            fh.write("name,epitope_aa,A3,B3\n")
            fh.write(f"SYNTH_amb,{syn.EPITOPE},C,SSF\n")
        with open(self.out, "w") as fh:
            fh.write("")
        af3_score.main(["--struct-root", self.root, "--records", self.csv_path,
                        "--out", self.out, "--quiet"])
        with open(self.out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(rows, [], "mehrdeutige Kette haette uebersprungen werden muessen")

    def test_wrong_epitope_is_skipped(self):
        blocks = syn.alpha_blocks(2.0, 4.0) + syn.beta_blocks(1.0, 3.0)
        syn.write_record(self.root, "SYNTH_badep", {1: blocks})
        with open(self.csv_path, "w") as fh:
            fh.write("name,epitope_aa,A3,B3\n")
            # Laenge 5 passt auf keine Kette (6/3/4/4)
            fh.write(f"SYNTH_badep,KKKKK,{syn.CDR3A},{syn.CDR3B}\n")
        af3_score.main(["--struct-root", self.root, "--records", self.csv_path,
                        "--out", self.out, "--quiet"])
        with open(self.out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(rows, [])


class TestMetricCellParsing(unittest.TestCase):
    """Die Zellen in collected_af3metrics.csv sind Python-Literale mit
    einfachen Anfuehrungszeichen und barem `nan` — kein JSON."""

    def test_literal_eval_handles_nan_and_single_quotes(self):
        cell = ("{'A': {'A': nan, 'C': 0.95, 'D': 0.84}, "
                "'C': {'A': 0.86, 'C': nan, 'D': 0.63}}")
        obj = af3_score._lit(cell)
        self.assertIsInstance(obj, dict)
        self.assertAlmostEqual(obj["A"]["C"], 0.95)
        # Bare `nan` werden bewusst zu None: `float('nan')` ist ein
        # Funktionsaufruf und damit kein Literal, das literal_eval annimmt.
        # Fehlender Wert und nan sind fuer uns dasselbe.
        self.assertIsNone(obj["A"]["A"])

    def test_nan_inside_key_survives(self):
        # Die Ersetzung laeuft auf Wortgrenzen, ein Schluessel mit "nan"
        # darin darf nicht zerstoert werden.
        obj = af3_score._lit("{'nanobody': {'A': nan, 'B': 0.5}}")
        self.assertIn("nanobody", obj)
        self.assertAlmostEqual(obj["nanobody"]["B"], 0.5)

    def test_pick_pair_combines_both_directions(self):
        obj = {"A": {"D": 0.80}, "D": {"A": 0.90}}
        self.assertAlmostEqual(af3_score.pick_pair(obj, "A", "D", "max"), 0.90)
        self.assertAlmostEqual(af3_score.pick_pair(obj, "A", "D", "min"), 0.80)

    def test_pick_pair_nan_only_returns_nan(self):
        obj = {"A": {"D": float("nan")}, "D": {"A": float("nan")}}
        self.assertTrue(math.isnan(af3_score.pick_pair(obj, "A", "D", "max")))

    def test_broken_cell_returns_none(self):
        self.assertIsNone(af3_score._lit("{not: valid"))
        self.assertIsNone(af3_score._lit(""))


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestSeedSpreadWithMissingInterface(ScorerBase):
    """Ein Seed ohne Interface darf die Seed-Streuung nicht auf nan ziehen.

    Regression: vorher wurde seed_pae_spread aus max/min ueber ALLE Seeds
    gebildet; ein einzelner nan-Seed machte den Wert unbrauchbar. Auf echten
    Daten trat das bei Record <record-id:YLQPRTFLL> auf.
    """

    def setUp(self):
        super().setUp()
        beta = syn.beta_blocks(1.0, 3.0)
        # Seed 2 bekommt die PAE-Bloecke, aber eine Geometrie ohne Interface
        # laesst sich pro Seed nicht mischen — stattdessen wird hier ein
        # Record mit einem Seed gebaut, dessen Interface leer ist, und einer
        # mit gueltigem. Dafuer zwei Records, je einer pro Fall.
        syn.write_record(self.root, "SYNTH_ok",
                         {1: syn.alpha_blocks(2.0, 4.0) + beta,
                          2: syn.alpha_blocks(6.0, 8.0) + beta})
        syn.write_record(self.root, "SYNTH_noif",
                         {1: syn.alpha_blocks(2.0, 4.0) + beta}, far_tcr=True)
        syn.write_records_csv(self.csv_path, ["SYNTH_ok", "SYNTH_noif"])
        # asym explizit: der Spread-Erwartungswert ist fuer die woertliche
        # Fassung gerechnet, nicht fuer den E16-Default.
        self.rows = {r["record_id"]: r for r in
                     run_scorer(self.root, self.csv_path, self.out,
                                asym="max", tcr_combine="max")}

    def test_valid_seed_count_reported(self):
        self.assertEqual(int(f(self.rows["SYNTH_ok"], "n_seeds_valid")), 2)
        self.assertEqual(int(f(self.rows["SYNTH_noif"], "n_seeds_valid")), 0)

    def test_spread_finite_when_seeds_valid(self):
        # tcr-Werte 4.0 und 8.0 -> Spread 4.0
        self.assertAlmostEqual(f(self.rows["SYNTH_ok"], "seed_pae_spread"),
                               4.0, places=6)

    def test_spread_zero_not_nan_when_nothing_valid(self):
        self.assertEqual(f(self.rows["SYNTH_noif"], "seed_pae_spread"), 0.0)
