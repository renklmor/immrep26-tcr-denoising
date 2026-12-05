# Radius und Chemie — zwei Experimente, 29.10.2026

> ## ⚠ Nachtrag 30.10.2026 — gerechnet, Ergebnis negativ
>
> **Der Satz „die Zahlen fehlen" weiter unten ist überholt.** Er stand noch
> im Text, als dieses Dokument eingecheckt wurde, obwohl im selben Commit
> vier Berichte mit echten Daten lagen (n = 1 782, 910 Positive). Beides
> bleibt stehen, damit nachvollziehbar ist, was wann galt.
>
> **Johannes' eigener Lauf:** Macro-AUROC **0.8577**, Boden 0.774,
> 77 Features, L2 je Fold per innerer LOEO.
>
> **Nachgerechnet auf unserem Datenstand** (`asym=min`, `seed=max`, L2-Raster
> 3–1000, sonst identisch), mit beiden Featuregruppen einzeln abgeschaltet:
>
> | Variante | nF | Macro | Boden |
> |---|---|---|---|
> | alles | 77 | 0.8590 | 0.774 |
> | ohne Chemie | 52 | 0.8591 | 0.773 |
> | ohne die neuen Radien | 68 | 0.8583 | 0.774 |
> | **ohne beides** | 43 | **0.8596** | 0.768 |
>
> Und gegen das **eingereichte** Modell (Stacking, Public Score 0.870),
> einmal mit und einmal ohne die neuen Featuredateien:
>
> | Stacking | Macro | Boden | GIL | YLQ | TTD | NLV | GLC |
> |---|---|---|---|---|---|---|---|
> | ohne | 0.8645 | 0.790 | 0.897 | 0.930 | 0.805 | 0.901 | 0.790 |
> | mit | 0.8655 | **0.796** | 0.898 | 0.930 | 0.803 | 0.900 | **0.796** |
>
> Gepaart über die Epitope, die nach K12 richtige Einheit: **+0.0010,
> SE 0.0015, t = 0.69, 3 von 5 positiv.**
>
> **Verdikt: beide Fragen sind negativ beantwortet.** Ein anderer Radius als
> 120 trägt nichts, die Chemie der Zusammensetzung trägt nichts. +0.001
> Macro liegt zwei Grössenordnungen unter der Nachweisgrenze 0.03, und in
> der LR-Variante ist der Wert *ohne* die neuen Features nominell der
> höchste.
>
> **Das Einzige, was nicht null ist:** der Boden steigt um +0.0065, und das
> ist vollständig GLCTLVAML. Der Boden ist die Grösse, auf die es bei einem
> Mittel über drei private Epitope ankommt (das Argument hinter dem am
> 23.10. aufgehobenen E17 — es bleibt als Argument richtig, auch ohne
> Regelstatus) — aber ein Epitop von fünf und nicht
> signifikant. Als Befund trägt es nicht, als Negativbefund mit saubererer
> Begründung sehr wohl: die Chemiefrage ist jetzt gemessen statt offen.
>
> **Was daraus folgte:** nicht die Zusammensetzung, sondern die
> **Kontaktchemie** — welche Aminosäuren sich wirklich berühren. Das braucht
> Koordinaten und steht seit dem 30.10. in `scripts/af3_geometry.py`
> (`cc_hyd`, `cc_charge`, `n_saltbridge`, `saltbridge_frac`,
> `frac_apolar_contacts`). Siehe `docs/VERSUCHSHISTORIE.md`, Abschnitt 7a.
>
> **Zu den vier Berichten in `results/`:**
> `loeo_nested.json` und `loeo_20261029_radien_chemie_nested.json` sind
> **nicht** dasselbe, auch wenn beide Macro 0.8577 nennen — sie
> unterscheiden sich im durchsuchten L2-Raster (0.1–30 gegen 3–1000).
> Beide wählen je Fold dasselbe L2 und liefern in allen gemeinsamen
> Schlüsseln identische Werte. Das ist also eine **Robustheitsprobe gegen
> die Rasterwahl**, keine Dublette, und beide bleiben liegen.

> **Ausführen:** Abschnitt 0 (lokal) bzw. 0b (Cluster). Kurzform: beides
> läuft lokal mit `numpy` allein, zusammen unter drei Minuten auf 2 642
> Records. Nur die echte `tcrdist3`-Distanz braucht zusätzlich `pandas` +
> `tcrdist3`.

---

## 0. Lokal ausführen

### Umgebung

Für `seq_features.py` und `loeo_model.py` reicht **numpy**. Beide Experimente
hängen nur an diesen zwei Skripten.

```bash
cd <repo>
git apply radien_chemie.patch
python3 -m venv .venv && . .venv/bin/activate
pip install numpy
python3 -m unittest discover -s tests      # 121 Tests
```

`pip install -e .` **nicht** benutzen: `pyproject.toml` fordert
`requires-python >= 3.13` und zieht `pandas` und `tcrdist3` mit. Wer das
will, braucht lokal Python ≥ 3.13; für die beiden Experimente ist es
unnötig.

### Was lokal vorliegen muss

Der Code ist vollständig, die **Daten sind das Nadelöhr** — sie liegen nach
`README.md` bewusst nicht im Repo:

| Datei | woher | wofür |
|---|---|---|
| `immrep26_nettcrfold.csv` | Cluster `$P/`, lokal kopieren | Records, CDR3, V/J, Labels `pos`/`neg`/`ambiguous` |
| `scores_calib_seedmax.csv` | Ausgabe von `af3_score.py` | Strukturfeatures |
| `af3_confidence.csv` | Ausgabe von `af3_confidence.py` | optional, 15 weitere Spalten |
| `TCRvdb_10_2026.csv` | Cluster, **nicht weiterverbreiten** | optional, nur für die Studien-Baseline |

Die beiden Feature-Dateien sind Record-Level und gehören nach `data/` (in
`.gitignore`). Die JSON-Berichte nach `results/` — die werden versioniert,
Record-Level-CSVs dort nicht.

```bash
mkdir -p data results
```

### Der Lauf

```bash
# 1 — Sequenz-, Chemie- und Radienfeatures, ein Lauf
python3 scripts/seq_features.py \
    --records data/immrep26_nettcrfold.csv \
    --col-id name --col-cdr3-a A3 --col-cdr3-b B3 \
    --out data/seq_features.csv

# 2 — das Modell
python3 scripts/loeo_model.py \
    --scores data/scores_calib_seedmax.csv \
    --records data/immrep26_nettcrfold.csv \
    --seq-features data/seq_features.csv \
    --af3-confidence data/af3_confidence.csv \
    --features all --norm auroc \
    --out results/loeo_$(date +%Y%m%d)_radien_chemie.json
```

Der Macro-AUROC steht im Bericht unter `conventions.drop_ambiguous.model`;
`singles` gibt jedes Feature einzeln, `per_epitope` die fünf Epitope. Die
Kopfzeile nennt jetzt die tatsächliche Featurezahl.

**3 — C neu bestimmen.** Die Featurezahl steigt von 45 auf etwa 100, das
Optimum wandert zu stärkerer Regularisierung. C = 0.1/0.3 war für 45
Features begründet, für 100 nicht mehr:

```bash
for L in 0.03 0.1 0.3 1 3 10 30; do
  python3 scripts/loeo_model.py \
      --scores data/scores_calib_seedmax.csv \
      --records data/immrep26_nettcrfold.csv \
      --seq-features data/seq_features.csv \
      --af3-confidence data/af3_confidence.csv \
      --features all --norm auroc --l2 $L \
      --out results/l2_$L.json
done
```

Gewählt wird der per **innerer** LOEO beste Wert, nicht der mit dem besten
Gesamtergebnis — sonst ist es wieder eine Auswahl auf dem gehaltenen Epitop.

**4 — Die Ablation**, die die Chemiefrage beantwortet: derselbe Lauf ohne
die `aa_*`-Spalten, dann per Epitop vergleichen.

```bash
OHNE=$(python3 -c "import sys; sys.path.insert(0,'scripts'); import loeo_model as lm, seq_features as sf
print(','.join(f for f in lm.FAMILIES['all'] if f not in set(sf.AA_FEATURES)))")
python3 scripts/loeo_model.py ... --features "$OHNE" --out results/ohne_chemie.json
```

Analog für die Radien: `--features` ohne die `cnt_tcr_r*` ausser `r120`.

### Laufzeit [gemessen 29.10., 2 642 synthetische Records, 5 Epitope]

| Schritt | Zeit | Speicher |
|---|---|---|
| `seq_features.py` (inkl. Chemie und 10 Radien) | **2.0 min** | 116 MB |
| `loeo_model.py`, 100 Features | **3.8 s** | 75 MB |
| C-Sweep, 7 Werte | < 1 min | — |

Alles laptoptauglich; nichts davon braucht den Cluster. Grösstes Epitop im
Test 900 Records, das dominiert die O(n²)-Paarrechnung. Echte Daten sind
eher schneller, weil CDR3-Duplikate vorkommen.

### Optional: die echte tcrdist3-Distanz

Nur dafür braucht es mehr als numpy:

```bash
pip install "pandas>=2" "tcrdist3>=0.3"
python3 scripts/tcrdist_features.py \
    --records data/immrep26_nettcrfold.csv \
    --thresholds 60,90,120,150,200 \
    --out data/tcrdist_features.csv
```

und `--tcrdist-features data/tcrdist_features.csv` an Schritt 2 anhängen.
Johannes rechnet `tcrdist3` auf seiner Spur — seine Datei einzulesen ist der
kürzere Weg, sofern die Record-IDs dieselben sind (`--tcrdist-features`
prüft den Join und bricht bei null Treffern ab). Die Radien auf unserer
eigenen Distanz (`cnt_tcr_r*`) sind dieselbe Frage auf schwächerer
Grundlage, aber ohne Installation.

---

## 0b. Auf dem Cluster

### Wohin

Die geänderten Dateien ersetzen die gleichnamigen im Repo; zwei Testdateien
und dieses Dokument kommen dazu:

```
scripts/tcrdist_features.py      ersetzt
scripts/seq_features.py          ersetzt
scripts/loeo_model.py            ersetzt
tests/test_tcrdist_radii.py      neu
tests/test_aa_features.py        neu
tests/test_feature_direction.py  ersetzt
docs/RADIUS_UND_CHEMIE.md        neu (diese Datei)
```

Als Patch auf `cd33fdb`:

```bash
cd <repo>
git apply radien_chemie.patch
python3 -m unittest discover -s tests      # 121 Tests, nur numpy
```

Auf `<cluster>` liegen die Skripte nach Abschnitt 8 von `CLUSTER_STATUS.md` in
`$W/scripts/`. Also dorthin kopieren, nicht ins Repo auf dem Login-Knoten
rechnen:

```bash
W="$ARBEIT"
scp scripts/{seq_features,loeo_model,tcrdist_features}.py <cluster>:$W/scripts/
```

**Record-Level-Ausgaben nach `$W/data/`** (gitignoriert), die aggregierten
JSON-Berichte nach `$W/results/` — die Regel aus `README.md`. Die
Feature-CSVs sind Record-Level.

### Was heute läuft und was nicht

| | braucht | in der venv? |
|---|---|---|
| `seq_features.py` (Chemie **und** Radienraster) | numpy | ✅ |
| `loeo_model.py` | numpy | ✅ |
| `tcrdist_features.py` (echte tcrdist3-Radien) | numpy, pandas, tcrdist3 | ❌ |

`CLUSTER_STATUS.md` Abschnitt 5 sagt: `.venv` hat `numpy 2.5.4`, Python
3.12.3, „mehr braucht keines unserer Skripte". Das stimmt jetzt nicht mehr
für `tcrdist_features.py`. Nebenbei: `pyproject.toml` fordert
`requires-python >= 3.13`, die venv ist 3.12.3 — ein `uv sync` gegen diese
`pyproject.toml` läuft dort also ohnehin nicht durch.

**Das Radienexperiment hängt nicht daran.** `seq_features.py` ist der
installationsfreie Ersatz und rechnet das Raster auf unserer eigenen
Distanz. Die echte `tcrdist3`-Distanz ist die bessere Grundlage, aber nicht
die Voraussetzung.

### Der Lauf, Schritt für Schritt

```bash
W="$ARBEIT"
P="$STRUKTUREN"
PY=$W/.venv/bin/python
SRUN="srun -A $SLURM_ACCOUNT -p $PARTITION -n1 -c4 --mem=8G"
```

**1 — Sequenz-, Chemie- und Radienfeatures** (ein Lauf, alles drin):

```bash
$SRUN -t 00:40:00 $PY $W/scripts/seq_features.py \
    --records $P/immrep26_nettcrfold.csv \
    --col-id name --col-cdr3-a A3 --col-cdr3-b B3 \
    --out $W/data/seq_features.csv
```

Etwa doppelte Laufzeit wie bisher (zwei weitere O(n²)-Läufe je Epitop für
die Chemienachbarschaft), daher `-t 00:40:00`. **Die Warnung über konstante
Spalten am Ende ist ein Ergebnis, kein Rauschen** — sie sagt, welche Radien
überhaupt Struktur im Graphen finden.

**2 — Das Modell, voll:**

```bash
$SRUN -t 00:30:00 $PY $W/scripts/loeo_model.py \
    --scores $W/results/scores_calib_seedmax.csv \
    --records $P/immrep26_nettcrfold.csv \
    --tcrvdb <PROJEKT>/TCRvdb_10_2026.csv \
    --seq-features $W/data/seq_features.csv \
    --af3-confidence $W/data/af3_confidence.csv \
    --features all --norm auroc --l2 1.0 \
    --out $W/results/loeo_$(date +%Y%m%d)_radien_chemie.json
```

Der Macro-AUROC steht im Bericht unter `conventions.drop_ambiguous`; der
`singles`-Block gibt jedes Feature einzeln, der `per`-Block die fünf
Epitope.

**3 — C neu bestimmen.** Die Featurezahl steigt von 45 auf etwa 100, das
Optimum wandert zu stärkerer Regularisierung. Jeden Wert einzeln, dann den
per **innerer** LOEO besten nehmen — nicht den mit dem besten
Gesamtergebnis:

```bash
for L in 0.03 0.1 0.3 1 3 10 30; do
  $SRUN -t 00:30:00 $PY $W/scripts/loeo_model.py \
      --scores $W/results/scores_calib_seedmax.csv \
      --records $P/immrep26_nettcrfold.csv \
      --tcrvdb <PROJEKT>/TCRvdb_10_2026.csv \
      --seq-features $W/data/seq_features.csv \
      --af3-confidence $W/data/af3_confidence.csv \
      --features all --norm auroc --l2 $L \
      --out $W/results/l2_$L.json
done
```

**4 — Die Ablation**, die die Chemiefrage beantwortet: derselbe Lauf mit
einer Featureliste ohne die `aa_*`-Spalten, dann per Epitop vergleichen.
Die Liste erzeugt

```bash
$PY -c "import sys; sys.path.insert(0,'$W/scripts'); import loeo_model as lm, seq_features as sf
print(','.join(f for f in lm.FAMILIES['all'] if f not in set(sf.AA_FEATURES)))"
```

und wird als `--features <Liste>` übergeben.

**5 — Einreichung** (nur wenn Schritt 3 ein C festgelegt hat und die
Zielepitope gescort sind, Abschnitt 9.2 von `CLUSTER_STATUS.md`):

```bash
$PY $W/scripts/make_submission.py \
    --coverage $W/results/d1_coverage.csv \
    --scores   $W/results/scores_target_seedmax.csv \
    --id-col   <laut Kaggle> --score-col <laut Kaggle> \
    --out      $W/results/submission.csv
```

### Wenn die echten tcrdist3-Radien dazukommen sollen

Erst klären (Rücksprache-Regel), dann als Job:

```bash
$SRUN -t 00:20:00 $W/.venv/bin/pip install "pandas>=2" "tcrdist3>=0.3"
$SRUN -t 01:00:00 $PY $W/scripts/tcrdist_features.py \
    --records $P/immrep26_nettcrfold.csv \
    --thresholds 60,90,120,150,200 \
    --out $W/data/tcrdist_features.csv
```

und dann `--tcrdist-features $W/data/tcrdist_features.csv` an Schritt 2
anhängen. Johannes rechnet `tcrdist3` auf seiner Spur — seine Datei
einzulesen ist der kürzere Weg, sofern die Record-IDs dieselben sind
(`--tcrdist-features` prüft den Join und bricht bei null Treffern ab).

---

Zwei Fragen, beide offen, beide jetzt rechenbar:

1. Traegt ein anderer tcrdist-Radius als 120 mehr?
2. Traegt die Chemie der beteiligten Aminosaeuren etwas?

Der Code steht, die Tests laufen (118), **die Zahlen fehlen** — hier liegen
keine Daten, und `tcrdist3` ist nicht installiert. Die Befehle unten
erzeugen sie auf `<cluster>`.

---

## 1. Der Radius wird nicht ausgewaehlt

### Warum nicht

Die naheliegende Form des Experiments — acht Radien rechnen, den besten
berichten — ist genau die Zeile, die Abschnitt 9 von `FEATUREWAHL.md` schon
gemessen hat:

| Strategie | scheinbar | ehrlich | Optimismus |
|---|---|---|---|
| keine Auswahl, alle Features, L2 | 0.862 | **0.861** | +0.001 |
| Deckel auf 3 Features | 0.864 | 0.853 | +0.011 |
| freie gierige Vorwaertsauswahl | 0.871 | **0.842** | +0.029 |

Ein Radiensweep mit Siegerkuer ist die dritte Zeile. Auf fuenf
Kalibrierepitopen hebt er den scheinbaren Wert und senkt den echten, und das
**Sweepergebnis selbst kann das nicht zeigen**, weil es die verzerrte Groesse
ist. Die Empfehlung aus Abschnitt 9 lautet woertlich: nicht auswaehlen,
sondern Spalten hinzufuegen.

### Was stattdessen passiert

`tcrdist_features.py` rechnet jetzt alle Radien in **einem** Lauf und
schreibt je Radius zwei Spalten. Die Distanzmatrix ist der teure Teil und
wird ohnehin nur einmal je Epitop berechnet; jeder weitere Radius ist ein
Schwellenvergleich darauf, also praktisch gratis.

```bash
srun python3 scripts/tcrdist_features.py \
    --records <data>/immrep26_nettcrfold.csv \
    --thresholds 60,90,120,150,200 \
    --out <data>/tcrdist_features.csv
```

Spalten: `td_neighbors_r60`, `td_component_size_r60`, … `td_neighbors_r200`,
dazu das radiusfreie `td_nearest_distance`. Bei Radius 120 kommen die
Altnamen `td_neighbors_120`/`td_component_size_120` wertgleich mit, damit
bestehende Befehle und `results/*.json` weiter aufgehen; in `--features all`
sind sie **nicht** enthalten (zwei identische Spalten waeren exakt
kollinear).

**Behobener Fehler:** `--threshold` war vorher einstellbar, die Spalten
hiessen aber in jedem Fall `*_120`. Ein Sweep mit dem alten Skript schrieb
Dateien, die bei jedem Radius 120 behaupteten — unsichtbar in den Zahlen,
sichtbar erst in falschen Schluessen. `tests/test_tcrdist_radii.py` haelt
die Namensregel jetzt fest.

### Was man am Ergebnis ablesen kann

* **Koeffizienten je Radius** im Vollmodell: welcher Radius Gewicht bekommt,
  ohne dass etwas ausgewaehlt wurde.
* **Konstante Spalten.** Das Skript warnt, wenn ein Radius ueberall 0 oder
  ueberall *n*-1 Nachbarn liefert. Unter der Rangnormalisierung traegt so
  eine Spalte null. Das ist die eigentliche Antwort auf „ist 120 richtig":
  nicht ein besserer Wert, sondern die Spanne, in der ueberhaupt Struktur
  im Graphen steckt.
* **Einzelfeature-AUROC** je Radius im `singles`-Block des Berichts.

### Wenn doch **ein** Radius berichtet werden muss

Fuer die Arbeit kann ein einzelner Wert noetig sein. Dann wird er wie das
C der Regression bestimmt — per **innerer** LOEO auf den vier
Trainingsepitopen, gewertet auf dem fuenften, nie auf dem gehaltenen
Epitop. Der Radius ist dann ein Hyperparameter wie jeder andere, und der
Optimismus bleibt da, wo er hingehoert: in der inneren Schleife.

---

## 2. Aminosaeure-Chemie

### Die Logik

Das hier ist ein **Denoising**-Problem: ein Record ist echt, wenn sein TCR
den echten Bindern *dieses* Epitops gleicht. Daraus folgt eine Erwartung,
die vor dem Rechnen festgehalten sei, damit sie falsifizierbar bleibt:

> Die **absolute** Zusammensetzung einer CDR3 traegt wenig. Die Arbeit
> machen die **Abweichungs**- und **Komplementaritaets**-Felder.

Grund: „mittlere Hydrophobizitaet der CDR3beta = 0.3" ist keine Aussage
darueber, ob dieser Record echt ist — erst der Vergleich mit dem Rest des
Epitops oder mit dem Peptid ist eine.

### Die Felder

Alle labelfrei, je Epitop gerechnet, wie die uebrigen Sequenzfeatures.
Fuenf nachschlagbare Standardskalen: Kyte-Doolittle-Hydropathie,
Nettoladung bei pH 7, Restvolumen (Zamyatnin), Polaritaet (Grantham),
Aromat.

| Gruppe | Felder | Richtung |
|---|---|---|
| Zusammensetzung | `aa_{hyd,chg,vol,pol,arom}_{a,b}`, `aa_{hyd,vol,pol}tip_{a,b}`, `aa_netchg_{a,b}` | Konvention, siehe unten |
| Abweichung | `aa_chemdev_{a,b}` Abstand zum Chemie-Konsens des Epitops; `aa_nn1_chem`, `aa_knn10_chem` Nachbarschaft im Eigenschaftsraum | `lower_better` |
| Komplementaritaet | `aa_comp_charge`, `aa_comp_hyd`, `aa_comp_vol` — CDR3 x Epitop | `lower_better` |

25 neue Spalten.

**Kontaktzone.** `tip()` schneidet die konservierten Enden ab (C-A-S… bzw.
…F) — dasselbe Fenster, das `cdr3_distance` fuer die Lueckensuche benutzt.
Das Peptid wird von der Schleifenmitte beruehrt, nicht von den Enden.

**Chemieraum statt BLOSUM.** `aa_nn1_chem` benutzt dieselbe Geometrie und
dieselben Sequenzen wie `nn1_tcr`, nur `COST_CHEM` statt BLOSUM62: der
euklidische Abstand z-standardisierter Eigenschaftsvektoren, linear auf
[0, 4] skaliert, also dieselbe Spanne wie die BLOSUM-Kosten. So isoliert
der Vergleich genau die Kostenmatrix. BLOSUM62 kodiert Chemie bereits
implizit — wenn die beiden Felder gleich ranken, ist das die Antwort auf
Frage 2, und zwar eine negative.

**Komplementaritaet muss eine Wechselwirkung sein.** Eine reine
Epitopeigenschaft („Ladung des Peptids") ist innerhalb eines Epitops
konstant und unter der Rangnormalisierung (M3) wertlos. Deshalb stehen dort
nur Produkte bzw. Betraege von Differenzen: `|q(CDR3a) + q(CDR3b) + q(Epitop)|`
variiert innerhalb des Epitops, und der Betrag ist in der CDR3-Groesse
nicht monoton — die Rangfolge unterscheidet sich also wirklich von der des
reinen CDR3-Werts. `tests/test_aa_features.py` prueft beides.

**Zur Richtung der Zusammensetzungsfelder.** Fuer „mittlere Hydropathie der
CDR3beta" gibt es keine biologische Vorzeichenerwartung. Die Eintraege
stehen per Konvention auf `higher_better`. Das ist unschaedlich: die
Rangnormalisierung ist monoton und die L2-Regression lernt das Vorzeichen
im Koeffizienten. Betroffen ist nur der Einzelfeature-Bericht, und dort ist
ein AUROC < 0.5 genau die Aussage „Konvention umgekehrt" — informativ, nicht
falsch. Das unterscheidet diese Felder vom Vorzeichenfehler am 23.10.
(`knn10_tcr`, -0.11 AUROC), wo die Richtung inhaltlich bekannt war.

### Befehl

```bash
srun python3 scripts/seq_features.py \
    --records <data>/immrep26_nettcrfold.csv \
    --col-id name --col-cdr3-a A3 --col-cdr3-b B3 \
    --out <data>/seq_features.csv
```

Laufzeit etwa doppelt so lang wie vorher: zwei weitere O(n²)-Laeufe je
Epitop fuer die Chemienachbarschaft.

---

## 3. Das Vollmodell

```bash
srun python3 scripts/loeo_model.py \
    --scores <data>/af3_scores.csv \
    --records <data>/immrep26_nettcrfold.csv \
    --seq-features <data>/seq_features.csv \
    --tcrdist-features <data>/tcrdist_features.csv \
    --af3-confidence <data>/af3_confidence.csv \
    --features all --norm auroc \
    --out results/loeo_$(date +%Y%m%d)_radien_chemie.json
```

**Die Featurezahl steigt von 45 auf etwa 100** (25 Chemie, 8 zusaetzliche
Radien, der Rest wie bisher). Daraus folgt eine Pflicht, keine Option:

> **C neu per innerer LOEO bestimmen.** Das Optimum wandert mit der
> Dimension zu staerkerer Regularisierung. C = 0.1/0.3 wurde fuer 45
> Features gewaehlt und ist fuer 100 nicht mehr begruendet.

### Die Ablation, die die Frage beantwortet

Fuer „traegt die Chemie etwas" ist der Vergleich derselbe, mit dem in
Abschnitt 9 der Beitrag der AF3-Features gemessen wurde (+0.031, p = 0.135,
besser in 4 von 5 Epitopen): Vollmodell **mit** gegen Vollmodell **ohne**
den `aa_*`-Block, dieselbe LOEO, dieselbe Metrik, per Epitop verglichen.
Dasselbe fuer die zusaetzlichen Radien gegen nur `*_r120`.

### Wie das Ergebnis zu lesen ist

Die Nachweisgrenze dieses Aufbaus ist **0.03 Macro-AUROC** — festgehalten in
`make_figures.py` und von `loeo_model.py` bei jedem Lauf mitgedruckt
(„effektives n = 5 Epitope, SE grob 0.05-0.10"). Daraus:

* **Delta unter 0.03:** kein Befund. Nicht als Verbesserung berichten, auch
  nicht als „leichte Verbesserung". Der ehrliche Satz ist der aus
  Abschnitt 9: der Gewinn liegt unter der Nachweisgrenze, der Wert der
  Aenderung ist, dass die Zahl belastbar bleibt.
* **Delta ueber 0.03, in 4 von 5 Epitopen gleichsinnig:** ein Befund, der in
  die Arbeit gehoert.
* **Delta ueber 0.03 in genau einem Epitop:** sehr wahrscheinlich dieses
  Epitop, nicht das Feature. Der `per`-Block des Berichts zeigt das.

Beide Experimente duerfen ohne Befund ausgehen. Ein negatives Ergebnis ist
hier eines: „Chemie traegt ueber BLOSUM62 hinaus nichts" ist eine Aussage
ueber die Kostenmatrix und gehoert in die Arbeit, und „jeder Radius
zwischen 60 und 200 traegt gleich viel" ist eine Aussage ueber die
Robustheit des Verfahrens.

---

## 4. Was sich im Code geaendert hat

| Datei | Aenderung |
|---|---|
| `scripts/tcrdist_features.py` | `--thresholds` (mehrere Radien in einem Lauf), Spaltennamen tragen den Radius, `DIRECTION` exportiert, Warnung bei konstanten Spalten, pandas erst in `main()` |
| `scripts/seq_features.py` | 25 Chemiefeatures, `COST_CHEM`, `tip()`, `cdr3_distance(..., cost=)` |
| `scripts/loeo_model.py` | tcrdist-Richtungen aus dem erzeugenden Skript statt abgeschrieben; Abbruch bzw. Weglassen bei angeforderten, aber in keiner Quelldatei vorhandenen Features; Altnamen aus den Familien ausgenommen |
| `tests/test_tcrdist_radii.py` | neu, 17 Tests |
| `tests/test_aa_features.py` | neu, 27 Tests |
| `tests/test_feature_direction.py` | die neuen Richtungen ausgeschrieben |

Zwei stille Fehlerquellen sind dabei zugegangen, beide der Klasse K8:

1. `loeo_model._load_direction` faengt jeden Importfehler still ab. Mit
   `import pandas` auf Modulebene waeren auf einer numpy-only-Umgebung —
   `<cluster>`, Testsuite — **alle** tcrdist-Features lautlos aus der Registry
   gefallen. pandas wird jetzt erst in `main()` importiert, ein Test prueft
   das.
2. Ein angefordertes Feature ohne Quellspalte lief ueber `raw_values()` in
   lauter `nan` und wurde von `nan_policy="worst"` zu einer **konstanten
   Nullspalte** — Beitrag exakt null, ohne Meldung. Das traf vor allem eine
   veraltete `seq_features.csv`. Jetzt: Abbruch bei namentlicher
   Anforderung, Weglassen mit Meldung im Familienmodus.
