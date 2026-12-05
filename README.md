# IMMREP26 — strukturbasierte Spur

ZHAW-Projektarbeit, 5. Semester. Moritz Renkl und Johannes Lorenz.

Vorhersage, welche VDJdb-Einträge für drei zurückgehaltene pMHC echte
Positive sind — ein **Denoising-Problem auf bestehenden Records**, kein
Binding-Prediction-Problem. Diese Spur arbeitet mit AF3-Confidence-Scores
aus NetTCRfold-1.0; Johannes' Spur mit tcrdist3 und Clustering.

| Dokument | Inhalt |
|---|---|
| `VORGEHEN.md` | der Plan: sechs Stufen, vier Gates, aktueller Stand |
| `docs/NETTCRFOLD.md` | Eingabeformat, MSA-Wiederverwendung, verifiziertes AF3-Schema |
| `docs/VERSUCHSHISTORIE.md` | **die Historie: was ausprobiert wurde, was trug und was nicht** |
| `docs/FEATUREWAHL.md` | die Begründungen und Zahlen dazu im Detail |

Die Regeln, Entscheidungen und Belegstufen stehen in einer lokalen
Arbeitsdatei (`ENTSCHEIDUNGEN.md`), die nicht im Repo liegt. Verweise darauf
bleiben in den Dokumenten stehen, damit nachvollziehbar ist, worauf sich eine
Festlegung stützt.

**Dies ist der veröffentlichte Stand.** Vertrauliches ist entfernt oder
ersetzt — was genau, steht in [`docs/ZENSUR.md`](docs/ZENSUR.md).

## Skripte

Alle Python-Skripte nehmen Pfade als Argument, nichts ist hartkodiert. Die
Cluster-Skripte in `jobs/` und `scripts/sync_cluster_data.sh` erwarten
stattdessen `ARBEIT`, `STRUKTUREN`, `PROJEKT` und `CLUSTER_HOST` in der
Umgebung und brechen ohne sie ab — die ursprünglichen Pfade sind zensiert.

```bash
# A1/D9 — Scoring fertiger AF3-Vorhersagen
python3 scripts/af3_score.py --struct-root <dir> --records <csv> \
    --metrics <collected_af3metrics.csv> --out <csv> [--seed-agg max|mean|best_cdr3plddt]

# A2/A3/A4 + Gate 1 — LOEO, logistische Regression
python3 scripts/loeo_model.py --scores <csv> --records <csv> \
    [--tcrvdb <csv>] [--features f1,f2,f3] --out <json>

# D1 — Kaggle-Samplesheet gegen den Recordpool
python3 scripts/match_samplesheet.py <samplesheet.csv> --records <csv> \
    --struct-root <dir> --out <csv>

# D4/F1 — Einreichung bauen
python3 scripts/make_submission.py --coverage <csv> --scores <csv> --out <csv>
```

Auf dem Cluster über die eigene venv und **immer** über `srun`/`sbatch` — der
Login-Knoten kann kein `numpy`.

Die Skripte brauchen die Rohdaten, die hier nicht liegen (siehe **Daten**
unten). Ohne sie sind sie lesbar, aber nicht lauffähig; die Testsuite läuft
dagegen vollständig, weil sie mit fabrizierten Daten arbeitet.

## Tests

```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy scikit-learn pandas
.venv/bin/python -m unittest discover -s tests
```

181 Tests, grün. `numpy` genügt für die meisten, die LOEO-Tests brauchen
zusätzlich `scipy` und `scikit-learn`. Sie laufen gegen **fabrizierte** AF3-Outputs
(`tests/synthetic_af3.py`) mit von Hand nachrechenbaren Erwartungswerten —
Geometrie und PAE-Werte sind so gewählt, dass jedes Ergebnis auf dem Papier
überprüfbar ist. Fabrizierte Records tragen das Präfix `SYNTH_` und dürfen
nie in eine Auswertung gelangen.

Schwerpunkte: die 8-Å-Interface-Definition (auch bei fünf Ketten, wo sich
alle Tokenindizes verschieben), leeres Interface, Seed-Aggregation, die
Rangmetriken — voller AUROC als Wettbewerbsmetrik, dazu der partielle
AUC₀.₁ — und vier Regressionstests gegen ein Label-Leck in der
Studien-Baseline.

## Daten

Rohdaten liegen **nicht** im Repo: TCRvdb untersagt Weiterverbreitung, und
VDJdb-Dumps bleiben lokal bzw. auf dem Cluster. Versioniert werden nur Code
und abgeleitete Aggregate. Record-Level-Ausgaben gehören nach `data/`
(gitignoriert), nicht nach `results/` — letzteres ist in `.gitignore`
ausdrücklich freigegeben.

## Lizenz

MIT, siehe [`LICENSE`](LICENSE). Die Lizenz deckt **nur den Code und die
Dokumentation in diesem Repo** — nicht die Daten von TCRvdb, VDJdb oder
IMMREP26, die hier ohnehin nicht liegen, und nicht die AlphaFold-3-Outputs,
für die die AF3-Output-Terms gelten.
