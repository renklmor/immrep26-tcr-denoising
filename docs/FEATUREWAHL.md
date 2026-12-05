# Featurewahl — Begründung, Befunde und Negativbefunde

Stand 23.10.2026. Grundlage für den Methoden- und Ergebnisteil der Arbeit.
**Alle Zahlen sind Macro-AUROC**, voller ROC-AUC je Epitop, `ambiguous`
verworfen — die Wettbewerbsmetrik (`ENTSCHEIDUNGEN.md`, K9). LOEO über die fünf
Kalibrierungsepitope, 1 782 gelabelte Records, `asym=min`, `seed=max`.

Figuren: `docs/figures/`, erzeugt mit
`python3 scripts/make_figures.py --docs docs --outdir docs/figures`.
Zahlen: `docs/ergebnisse_*.csv`. Beides ist die Quelle für die Arbeit —
keine Zahl aus dem Fliesstext übernehmen, ohne sie dort zu finden.

---

## 1. Was gewählt wurde

Drei Features, mehr erlaubt E10 nicht. Jedes steht für eine andere
Informationsquelle:

| Platz | Feature | Quelle | AUROC allein |
|---|---|---|---|
| Sequenz | `knn10_tcr` (R4) bzw. `nndist` (R2) | eigene Distanz aus `test.csv` / Organisatoren | 0.811 / 0.825 |
| Struktur | `ipsae_d0dom_alpha` | AF3-Metriktabelle | 0.808 |
| Repertoire | `freq_vpair` | V-Gene aus `test.csv` | 0.805 |

Verrechnung: je Feature Prozentränge **innerhalb des Epitops**, Richtung auf
„gross = eher validierend" gedreht, Fehlwerte auf den Epitop-Median, dann das
**ungewichtete Mittel** der drei Ränge. Keine gelernten Gewichte.

**Ergebnis: 0.864.** Die belastbare Erwartung ist **0.853** — siehe Abschnitt 5.

---

## 2. Warum diese drei — Abbildung 1 und 2

![Einzelfeatures](figures/abb1_featureranking.png)

**Abbildung 1** zeigt jedes Einzelfeature mit Macro-AUROC (Punkt) und dem
Wert im schwächsten Epitop (Ring). Drei Dinge sind daran abzulesen:

1. **Die besten Einzelfeatures liegen alle zwischen 0.78 und 0.83** — über
   drei völlig verschiedene Informationsquellen hinweg. Kein Feature
   dominiert.
2. **Die Boden-Ringe streuen viel stärker als die Punkte.** `freq_vpair` hat
   den höchsten Boden (0.724) bei fast dem niedrigsten Mittel. Nach E17
   (Auswahl über den Boden) ist das der Grund, warum es im Modell steht.
3. **Die Leakage-Sonden liegen am Zufall** (`vdjdb_score` 0.485,
   Record-Häufigkeit 0.499). Das IMMREP23-Leck existiert hier nicht.

![Ablation](figures/abb2_ablation_r4.png)

**Abbildung 2** ist die Ablation: Was verliert R4, wenn ein Teil entfällt?
Der **Strukturteil trägt am meisten (−0.026)**, obwohl er allein das
schwächste der drei ist. Das ist das zentrale Argument für die AF3-Spur: Sie
bringt ein, was die beiden Sequenzgrössen nicht wissen.

Umgekehrt kostet das Weglassen der Sequenzdistanz nur 0.007 und **hebt den
Boden sogar** (0.767 → 0.779). Eine Zweiervariante aus Struktur und V-Gen-
Häufigkeit ist deshalb ein ernsthafter dritter Kandidat.

---

## 3. Wo die Modelle stark und schwach sind — Abbildung 3

![Modell mal Epitop](figures/abb3_modell_epitop.png)

GLCTLVAML ist durchgehend die Schwachstelle. Entscheidend ist aber das
Muster der **Teilmodelle in den unteren beiden Zeilen**: Das AF3-Teilmodell
ist bei GLC stark (0.785) und bei TTD schwach (0.687), das Sequenzteilmodell
genau umgekehrt (0.705 / 0.835). Die Kombination erbt jeweils die bessere
Seite.

**Das ist der Mechanismus, auf dem die ganze Arbeit beruht**, und er ist
hier direkt ablesbar — nicht erst aus einer Korrelationstabelle.

Ergänzend [gemessen]: Im obersten Zehntel der Rangliste — dem Bereich, auf
den es ankommt — überlappen Struktur und V-Gen-Häufigkeit bei TTD in nur
**4 %** der Records (Jaccard 0.04). Im Rumpf der Verteilung korrelieren sie
mit ρ = 0.27–0.79. Redundant in der Mitte, komplementär oben.

---

## 4. Die V-Gen-Häufigkeit und ihr Gültigkeitsbereich — Abbildung 4

![V-Gen-Regime](figures/abb4_vgen_regime.png)

`freq_vpair` ist der Anteil der Records desselben Epitops mit identischem
`TRAV|TRBV`-Paar. **Labelfrei**, nur aus `test.csv`.

Isoliert getestet über fünf verschiedene Basismodelle (jeweils dieselbe
Intervention, sonst identisch): **+0.0084 im Mittel**, 18 von 25 Vergleichen
positiv. Auf Epitop-Ebene p = 0.162. In **5 von 5** geschachtelten
Durchläufen ausgewählt — das wiegt schwerer als der p-Wert.

**Der Gültigkeitsbereich ist der eigentliche Befund.** Das Feature hilft, wo
die V-Gene streuen, und schadet leicht, wo ein Paar dominiert. Alle drei
Zielepitope liegen im günstigen Bereich (Anteil 0.054–0.095).

**Lesart [vermutet]:** Wo ein V-Paar dominiert, enthält die grosse Gruppe
echte *und* falsche Einträge, das Feature trennt dort nicht. Wo die Paare
streuen, ist Gruppenzugehörigkeit ein Signal. Das ist eine nachträgliche
Deutung von **fünf Punkten** (ρ = −0.60, n = 5, p ≈ 0.28) und in der Arbeit
als solche zu kennzeichnen.

**Zirkularität geprüft und ausgeschlossen** (harte Regel 4, E18):
ρ zu `vdjdb_score` −0.04, zu Mehrfachrecords +0.02; Varianzanteil zwischen
Laborplatten 0.024–0.039 und damit **niedriger als bei `nndist`**
(0.019–0.058). Die grössten V-Paar-Gruppen verteilen sich über zwei bis vier
Platten. Die Positivrate steigt **monoton** über vier Gruppengrössen
(17 % → 35 % → 65 % → 88 %) — ein Studienartefakt wäre eine Stufe, kein
Gradient.

**Offen:** Die Studienprovenienz ist nicht prüfbar, weil `data_origin` in
`TCRvdb_10_2026.csv` konstant `vdjdb` ist. Der harte Test wäre ein Join auf
`reference.id` aus den VDJdb-Releases. **[offen]**

---

## 5. Was nachgewiesen ist und was nicht — Abbildung 5

![Effektgrössen](figures/abb5_effektgroessen.png)

**Die wichtigste Figur der Arbeit, und sie zeigt vor allem Nullbefunde.**

Nur ein Effekt liegt ausserhalb der Nachweisgrenze von 0.03: das
**Verbinden** der Struktur- mit der Sequenzspur (+0.053 gegen AF3 allein,
p = 0.074). Alles andere — die Featurewahl, der Modelltyp, die Architektur —
liegt im grauen Band.

Drei Dinge, die daraus für die Formulierung folgen:

- **Nicht schreiben:** „unser Modell schlägt die Baseline". Der Vorsprung
  gegen `nndist` allein beträgt +0.029 bei p = 0.29.
- **Multiplizität nennen:** rund zwölf gepaarte Tests gerechnet, kleinstes
  p = 0.022, Bonferroni-korrigiert 0.26. **Nach Korrektur bleibt nichts
  signifikant.**
- **Auswahl-Optimismus beziffern:** Featurewahl *und* Vorzeichen nur auf vier
  Epitopen bestimmt und auf dem fünften gewertet ergibt **0.853** statt
  0.864. Die Differenz von 0.011 ist der Preis der Suche.

Was die Zahlen *trotzdem* stützt: In **allen zehn** Leave-two-epitopes-out-
Teilmengen gewinnt R2 oder R4, nie der ältere Stand. Und ein
Permutationstest (300 Durchläufe, Labels je Epitop gemischt) ergibt
0.500 ± 0.016 bei einem Maximum von 0.545 — die Pipeline erzeugt kein Signal
aus Nichts.

---

## 6. Was geprüft und verworfen wurde

Vollständig, damit die Arbeit die Negativbefunde berichten kann statt sie
wegzulassen.

| Verworfen | Ergebnis | Grund |
|---|---|---|
| **Featuresuche auf der AF3-Seite** | 20 Features 0.808, bestes Einzelfeature 0.808 (p = 0.92) | **Vollständig ausgereizt.** Deckt sich mit Messemaker et al., Figure S4B |
| Blinde AF3-Konsense (alle 19 / nur ipsae / handverlesen) | 0.855 / 0.857 / 0.856 | Ununterscheidbar — entkräftet den Verdacht gezielter Featuresuche |
| **Gradient Boosting**, alle Features | 0.827 | Verliert klar. Zu wenig Daten, keine Extrapolation auf neue Epitope |
| **Random Forest**, alle Features | 0.851 | Kein Gewinn gegenüber drei Features |
| **Logistische Regression auf allen 39 Features** | 0.859 | Schlechter als drei Features |
| **Zweistufiges Stacking** (AF3-Teilmodell + Sequenzteilmodell) | 0.862, Boden 0.775 | Gegen flach: −0.0022, p = 0.67. **Statistisch dasselbe**, Boden minimal besser. Als Organisationsform sinnvoll, nicht als Leistungsgewinn |
| **AF3 über Sequenznachbarn geglättet** | 0.837 | Schadet deutlich |
| `pae_iface_*` (unsere 8-Å-Definition) | 0.786 | Schlechter als die Publikationsdefinition und bräuchte 12.7 GB Koordinatendateien |
| `knn3/knn5/nn1`, `cnt24`, `cnt_tcr_r120` | 0.73–0.80 | Redundant zur gewählten Distanz, ρ = 0.82–0.94 |
| `freq_trav`, `freq_trbv`, `freq_traj`, `freq_trbj` | 0.61–0.75 | Schwächer als das V-Paar und redundant dazu |
| `seed_pae_spread`, `n_iface_*`, `share_*`, `lendev_*` | 0.56–0.67 | Zu schwach |
| **Pool, Platte, Well-Index** | Platte stark (χ² = 75.9) | **E18: nie Prädiktoren.** Überträgt nicht und widerspräche der Forschungsfrage |
| `vdjdb_score`, Record-Häufigkeit, `data_origin` | 0.485 / 0.499 / konstant | Leakage-Sonden, keine Prädiktoren. Zwei sind strukturell leer |
| **Rangmittel statt logistischer Regression** | +0.0009, p = 0.75 | **Zurückgenommener Befund.** Bei festem Featuresatz kein Unterschied; der scheinbare Gewinn war eine Konfundierung mit dem Featuresatz |

---

## 7. Vier zurückgenommene Zwischenbefunde

Dokumentiert, damit sie nicht über ältere Notizen in die Arbeit zurückkehren.
Ausführlich in `ENTSCHEIDUNGEN.md`, K12.

1. **„Rangmittel schlägt logistische Regression"** — Konfundierung. Bei
   festem Featuresatz p = 0.75.
2. **Bootstrap über Records** als Signifikanzmass — falsche Ebene. Die
   Einheit ist das Epitop, n = 5.
3. **Der Vorbehalt zu `freq_vpair`** („trägt auf den privaten Epitopen
   schlechter") — genau invertiert, siehe Abschnitt 4.
4. **Die Güte der eigenen AF3-Featureauswahl** — blinde Auswahl ist
   genauso gut.

---

## 8. Reproduktion

```bash
python3 -m unittest discover -s tests          # 68 Tests
python3 scripts/make_figures.py --docs docs --outdir docs/figures
```

Die Skripte für `knn10_tcr` und `freq_vpair` liegen noch im lokalen Arbeitsverzeichnis und
sind nach `scripts/` zu portieren (`VORGEHEN.md`, M0b) — zusammen mit einem
Unit-Test für die **Vorzeichenrichtung je Feature**. Ein falsches Vorzeichen
kostete in der Prüfung 0.11 AUROC, ohne Fehlermeldung.

---

## 9. Nachtrag 23.10.: Rahmen gelockert — und was die Lockerung ergibt

Moritz hat die selbst gesetzten Regeln aufgehoben. Es gelten nur noch zwei
Vorgaben: **strukturbasierte Vorhersage bleibt der Kern**, und auf dem Cluster
wird nichts ohne Rücksprache gestartet oder ausserhalb des eigenen Ordners
geändert. Der Drei-Feature-Deckel, die Auswahlregeln und `nndist` entfallen.

![Suchstrategie](figures/abb6_suchstrategie.png)

**Der Befund geht gegen die Erwartung.** Mehr Freiheit hebt den *scheinbaren*
Wert und senkt den *echten*:

| Strategie | scheinbar | ehrlich | Optimismus |
|---|---|---|---|
| Keine Auswahl, alle 45 Features, L2 | 0.862 | **0.861** | **+0.001** |
| Deckel auf 3 Features | 0.864 | 0.853 | +0.011 |
| Freie gierige Vorwärtsauswahl | 0.871 | 0.842 | +0.029 |

„Ehrlich" heisst: Featurewahl, Vorzeichen und Regularisierungsstärke nur auf
vier Epitopen bestimmt, auf dem fünften gewertet.

**Die beste Nutzung der Freiheit ist, nicht auszuwählen.** Alle 45 Features
in eine L2-regularisierte Regression, Stärke per innerer LOEO bestimmt
(gewählt wurde C = 0.1 bzw. 0.3) — das ist das einzige Verfahren ohne
nennenswerten Auswahl-Optimismus, weil es nichts auswählt. Es liefert
**0.861** und schlägt damit sowohl den alten Dreier (0.853) als auch die
freie Suche (0.842).

Die freie Vorwärtsauswahl ist zudem **instabil**: Je nach gehaltenem Epitop
wählt sie vier bis acht völlig verschiedene Features. Diese Instabilität ist
das Symptom, der Optimismus von +0.029 die Folge.

**Die Struktur trägt weiterhin** [gemessen]: Im regularisierten Vollmodell
liegt der Beitrag der AF3-Features bei **+0.031** gegenüber einem Modell aus
Sequenz und Repertoire allein (p = 0.135, besser in 4 von 5 Epitopen).
Vorgabe 1 ist erfüllt.

**`nndist` wird nicht vermisst.** Alle Zahlen dieses Abschnitts kommen ohne
die Grösse der Organisatoren aus; die Sequenzseite stützt sich auf unsere
eigene Distanz. Sobald Johannes' `tcrdist3`-Features vorliegen, kommen sie
als weitere Spalten hinzu — ohne neue Suche und ohne neuen Optimismus, weil
das Verfahren nicht auswählt.

### Empfehlung

**Regularisiertes Vollmodell statt handverlesener Dreier.** Erwartungswert
**0.861**. Der Gewinn gegenüber dem alten Stand beträgt +0.008 und liegt
unter der Nachweisgrenze — der eigentliche Vorteil ist, dass die Zahl
belastbar ist und beim Hinzufügen neuer Features belastbar bleibt.

---

## 10. Nachtrag 23.10. (abends): alles ins Repo portiert

Die Messungen der Abschnitte 1–9 liefen in Wegwerfskripten. Sie sind jetzt
reproduzierbar, und dabei kamen zwei Fehler ans Licht.

### Neue Skripte

| Skript | Liefert | Laufzeit |
|---|---|---|
| `scripts/seq_features.py` | 26 Sequenz- und Repertoirefeatures, u. a. `knn10_tcr` und `freq_vpair` | 33 s für 2 636 Records |
| `scripts/af3_confidence.py` | 15 AF3-Konfidenzen **pro Kette und Kettenpaar**, aus der 14.7-MB-Metriktabelle | Sekunden |

Beide sind labelfrei, nehmen Pfade als Argumente und melden leere oder
konstante Spalten. `af3_confidence.py` braucht **keine Koordinatendateien** —
die 12.7 GB `confidences.json` sind für das Endmodell gegenstandslos.

### Zwei Fehler, dieselbe Klasse

1. **`cdr_metric_mean_chain` wurde mit `float()` gelesen, ist aber ein Dict.**
   Ergebnis: in **jeder** bisher erzeugten Score-Datei leer. Behoben —
   `af3_score.py` liefert jetzt `cdr_metric_alpha`/`_beta` über `pick_pair`.
2. **`ast.literal_eval` scheitert an barem `nan`** und liefert dann gar
   nichts. In `af3_confidence.py` wird `nan` vor dem Parsen zu `None`.

Beides ist dieselbe Falle wie `pick_pair` in K8: **ein stilles `nan` statt
einer Fehlermeldung.** Deshalb gibt es jetzt einen Wächter in
`loeo_model.py`, der vollständig leere Featurespalten laut meldet. Er
schlägt auf unserer Score-Datei sofort an und nennt sechs Altspalten.

### Neue Tests (74 insgesamt)

- `tests/test_feature_direction.py` hält die **Richtung jedes Features**
  fest. Anlass: ein falsches Vorzeichen kostete 0.11 AUROC ohne
  Fehlermeldung. Die Richtung steht jetzt genau einmal — im erzeugenden
  Skript — und `loeo_model.py` importiert sie, statt sie abzuschreiben.
- Der Test auf den Drei-Feature-Deckel ist **umgedreht**: er hält jetzt
  fest, dass mehr als drei Features erlaubt sind.

### Modell über die Repo-Pipeline

```bash
python3 scripts/loeo_model.py --scores <scores>.csv --records <records>.csv \
    --seq-features <data>/seq_features.csv \
    --af3-confidence <data>/af3_confidence.csv \
    --features all --norm auroc --l2 10 \
    --out results/loeo_20261023_all_features.json
```

**66 Features, Macro-AUROC 0.860, Boden 0.773** — deckungsgleich mit der
Rechnung im Arbeitsverzeichnis aus Abschnitt 9. `--features all` nimmt alles, was die
gelieferten Quellen hergeben, und meldet, was mangels Datei fehlt. **`nndist`
ist in keiner Familie mehr enthalten.**

### Was die zusätzlichen AF3-Konfidenzen bringen

Nichts — und das ist der Befund. Einzeln sind sie ordentlich
(`chain_iptm_pep` 0.812 ist das beste AF3-Einzelfeature überhaupt), im Modell
ändern sie **0.861 → 0.860**. Das ist die fünfte unabhängige Bestätigung,
dass die AF3-Konfidenzmasse austauschbar sind: **39 AF3-Features tragen
zusammen nicht mehr als eines.**

---

## 11. Nachtrag 23.10. (Mittag): echtes tcrdist3, und drei neue Strukturen

### tcrdist3 ist jetzt gerechnet — von uns, nicht von Johannes

`scripts/tcrdist_features.py` (Johannes' Skript) lief auf dem Cluster in
einem **eigenen venv in unserem Projektordner**: Python 3.11, `numpy<2`,
`pandas 2.0.3`, `pyarrow 14.0.2`. Die Pins sind nötig, weil die aktuellen
numpy-Wheels CPU-Erweiterungen (x86-64-v2) voraussetzen, die der Login-Knoten
nicht hat. Laufzeit für alle 2 636 Records: **10 Sekunden**, kein Slurm-Job.

| Feature | allein (Macro-AUROC) |
|---|---|
| **`td_nearest_distance`** (echtes tcrdist3) | **0.812** |
| `knn10_tcr` (unsere BLOSUM-Näherung) | 0.811 |
| `td_neighbors_120` | 0.796 |
| `td_component_size_120` | 0.766 |

**Das ist der Befund: echtes tcrdist3 und unsere Näherung sind
ununterscheidbar** (0.812 gegen 0.811). Die Näherung gewichtet nur die beiden
CDR3-Schleifen und bestraft V-Gen-Wechsel pauschal; tcrdist3 wiegt zusätzlich
CDR1, CDR2 und CDR2.5 positionsabhängig. Für diese Aufgabe macht das keinen
Unterschied.

Im Vollmodell: **69 Features, Macro 0.8606** gegen 0.8599 ohne die drei
tcrdist3-Features. Also wieder nichts — dasselbe Muster wie bei den
AF3-Konfidenzen.

**Was damit erledigt ist:** die offene Aufgabe „echtes tcrdist3 gegen
`nndist` prüfen". `td_nearest_distance` (0.812) bleibt unter `nndist`
(0.825), aber `nndist` nutzen wir seit dem Rahmenwechsel nicht mehr — und
der Unterschied liegt ohnehin im Rauschen.

### Drei nachgefaltete Komplexe, noch nicht erreichbar

Die `PROVENANCE.md` der Betreuung vom 20.10. dokumentiert drei zusätzlich gefaltete
Komplexe — **exakt drei der vier Records, für die wir den Sequenz-Fallback
gebaut haben**:

```
<record-id:LLWNGPMAV>   <record-id:LLWNGPMAV>   <record-id:LLWNGPMAV>
```

Gefaltet mit identischen Einstellungen (3 Seeds × 1 Diffusion,
`unpaired_onquery`, dieselbe V100-Klasse), die Homogenität bleibt gewahrt.
Damit stiege die Abdeckung der privaten Epitope von 599/602 auf **602/602**;
übrig bliebe nur `<record-id:LLWNGPMAV>`, und das ist ein Datenproblem
(CDR3α und CDR3β zeichengleich), kein Strukturproblem.

**Noch nicht nutzbar:** die zehn am 20.10. kopierten Einträge tragen die
Gruppe `<gruppe-fremd>`, wir sind nur in `<gruppe>`. Der
Ort stimmt, die Gruppe nicht — vom Cluster aus ist das für die Betreuung nicht
sichtbar, weil sie in beiden Gruppen ist.

### Vorbereitet, damit der Umstieg nichts kostet

`scripts/sync_cluster_data.sh` holt die nötigen Dateien (nur lesend, keine
Änderung auf dem Cluster) und meldet pro Datei, ob sie gesperrt ist und an
welcher Gruppe es liegt. Die Pipeline selbst ist **zahlenunabhängig**:

- kein Skript enthält eine hartkodierte Recordzahl (geprüft),
- alle Joins laufen über `record_id`, nie über Zeilenposition,
- `make_submission.py` behandelt fehlende Strukturen über `--missing`.

Nach dem `chgrp` der Betreuung sind es drei lokale Aufrufe — `af3_confidence.py`,
`seq_features.py`, `loeo_model.py` — und nichts weiter.

---

## 12. Nachtrag 23.10. (Nachmittag): Datenstand aktualisiert — volle Abdeckung

Die Betreuung hat die Gruppenrechte korrigiert. Der Datenstand ist nachgezogen,
und damit fällt der grösste verbliebene Vorbehalt weg.

### Alle 2 636 Testrecords sind jetzt vollständig gescort

| | vorher | jetzt |
|---|---|---|
| Testrecords mit AF3, Sequenz **und** tcrdist3 | 2 632 | **2 636 / 2 636** |
| davon privat (CIN, LLW, LTD) | 598 | **602 / 602** |
| Records für den Sequenz-Fallback (E14) | 4 | **0** |

Die drei nachgefalteten Komplexe sind da. Der vierte Fall,
`<record-id:LLWNGPMAV>` mit zeichengleichem CDR3α und CDR3β, **löst sich
ebenfalls** — denn die neue Datenquelle braucht gar keine Kettenzuordnung
mehr (siehe unten). **Der Sequenz-Fallback wird nicht mehr gebraucht.**

### `allresults_merged_expanded.csv` ersetzt die Handarbeit

die erweiterte Metriktabelle der Betreuung (92 Spalten, 7 935 Zeilen = 2 645 × 3
Seeds) löst die Kettenpaare **namentlich** auf: `TRA_pep_ipsae_d0dom`,
`TRB_pep_pae_min`, `pep_iptm` und so fort, beide Richtungen getrennt.

`af3_confidence.py` hat dafür einen neuen, **bevorzugten** Modus
`--expanded`. Was damit entfällt:

- das Auflösen positioneller Matrizen über die alphabetische Chain-ID,
- die Annahme über die MHC-Kette (`--mhc-chain`),
- die Abhängigkeit von `chain_map` und damit von einem vorherigen
  `af3_score.py`-Lauf,
- die Selbstprüfung über `chain_ptm` — sie ist überflüssig, wenn die Ketten
  benannt sind.

Damit ist auch die ganze Fehlerklasse weg, die uns dreimal getroffen hat
(stilles `nan` aus Positions- oder Dict-Verwechslung). Der alte Weg bleibt
als Rückfall für ältere Archive erhalten.

**27 Features für alle 2 645 Records, null Fehlwerte, keine
Koordinatendateien, kein Clusterjob.**

### Am Modell ändert sich nichts

| | Features | Macro | Boden |
|---|---|---|---|
| vor dem Update | 69 | 0.8606 | 0.771 |
| **nach dem Update** | **81** | **0.8614** | 0.773 |

+0.0008. Das reiht sich in die Serie ein: weder die AF3-Konfidenzen noch
echtes tcrdist3 noch der aktualisierte Datenstand bewegen das Modell.
**Was zählt, ist weiterhin allein die Kombination der beiden Spuren.**

Der Gewinn liegt anderswo: **volle Abdeckung ohne Notlösung.** Vorher hätten
vier private Records einen Ersatzrang über reine Ähnlichkeit bekommen und
das im `submission details`-Feld offengelegt werden müssen. Das entfällt.

---

## 13. Gesamtanalyse 23.10. — welches Modell gewinnt

Vollständige Neuauswertung auf dem aktualisierten Datenstand (2 645 Records,
53 Features: 27 AF3-Konfidenzen, 23 Sequenz/Repertoire, 3 tcrdist3).
`nndist` läuft nur noch als Vergleichswert mit und steht in keinem Modell.

### Ergebnis

![Suchstrategie](figures/abb6_suchstrategie.png)

> **Zum Boden 0.787 — nicht mit 0.790 weiter unten verwechseln.** Die
> η-Tabelle in Abschnitt 18 nennt für dasselbe Stacking **0.790**. Beides ist
> richtig: hier sind es **23** Sequenz-/Repertoirefeatures (Stand 23.10.),
> dort **25** (zwei kamen danach dazu), AF3 und tcrdist3 unverändert. Das
> Macro ist in beiden 0.8645, der Boden 0.787 gegen 0.790 — beides
> GLCTLVAML. **[gemessen 30.10.]** reproduziert der 25er-Satz exakt 0.7897.

| Modell | scheinbar | **ehrlich** | Boden |
|---|---|---|---|
| **Stacking: AF3-Teilmodell + Sequenz-Teilmodell** | 0.864 | **0.864** | **0.787** |
| LR auf allen Features, keine Auswahl | 0.862 | 0.861 | 0.765 |
| Dreier-Rangmittel, Features gewählt | 0.865 | **0.841** | 0.766 |
| Gradient Boosting, alle Features | 0.844 | — | 0.765 |
| Random Forest, alle Features | 0.837 | — | 0.750 |
| nur Sequenz + tcrdist3 | 0.832 | — | 0.703 |
| `nndist` allein (Referenz, ungenutzt) | 0.825 | — | 0.690 |
| nur AF3 | 0.809 | — | 0.678 |

**Gewinner ist das Stacking** — bestes Macro **und** bester Boden, und es
verliert beim ehrlichen Nachrechnen **nichts** (0.864 → 0.864), weil es
nichts auswählt: zwei feste Familienmodelle, mit einer festen Regel
verbunden.

Das Dreier-Rangmittel sieht unnested am besten aus (0.865) und fällt
geschachtelt auf **0.841** — ein Auswahl-Optimismus von **+0.024**. Welche
drei Features gewählt werden, schwankt dabei stark über die Folds; nur
`freq_vpair` wird in 4 von 5 Fällen gezogen.

### Effektgrössen

![Effektgrössen](figures/abb5_effektgroessen.png)

| Vergleich | Δ | p | Epitope |
|---|---|---|---|
| Stacking − Dreier-Rangmittel | +0.022 | 0.072 | 4/5 |
| **Strukturbeitrag** (mit gegen ohne AF3) | **+0.029** | 0.151 | 4/5 |
| LR alle − Dreier-Rangmittel | +0.019 | 0.153 | 4/5 |
| Stacking − LR alle | +0.003 | 0.605 | 3/5 |

Nichts davon ist formal signifikant — bei n = 5 Epitopen war das nicht zu
erwarten. Das Muster ist aber über alle Auswertungen seit dem 22.10. stabil:
**Auswahl schadet, Kombination hilft, und der Strukturbeitrag liegt
verlässlich bei +0.03.**

### Warum Stacking und nicht die flache Regression

Beide sind im Mittel ununterscheidbar (+0.003, p = 0.61). Drei Gründe geben
den Ausschlag, keiner davon ist ein Punktwert:

1. **Der Boden ist deutlich besser** (0.787 gegen 0.765). Bei einem
   Macro-Mittel über drei private Epitope zählt das schwächste am meisten,
   und GLCTLVAML ist durchgehend unser schwächstes.
2. **Es passt auf die Arbeitsteilung.** Johannes besitzt das
   Sequenz-Teilmodell, wir das AF3-Teilmodell; verbunden wird mit einer
   festen Regel. Keine gemeinsame Anpassung nötig.
3. **Es ist unempfindlich gegen neue Features.** Kommt etwas dazu, landet es
   in seiner Familie; die Kombinationsregel bleibt parameterfrei.

### Einzelfeatures

![Einzelfeatures](figures/abb1_featureranking.png)

| | bestes Feature | allein |
|---|---|---|
| Sequenz | `td_nearest_distance` (tcrdist3) | 0.812 |
| AF3 | `chain_iptm_pep` | 0.811 |
| Repertoire | `freq_vpair` | 0.805 |
| *Referenz, ungenutzt* | *`nndist`* | *0.825* |

Die drei Familien liegen innerhalb von 0.007 — und `nndist` liegt über
allen. Dass wir es nicht nutzen, kostet also messbar etwas; der Grund bleibt,
dass seine Referenzmenge unbekannt ist und nachweislich Rezeptoren ausserhalb
des Testsets enthält (Abschnitt 11 und `ENTSCHEIDUNGEN.md`, K13-Notiz).

### Verworfen, mit Zahlen

| Verworfen | Ergebnis | Grund |
|---|---|---|
| Bäume (GBM, RF) | 0.844 / 0.837 | Verlieren klar; keine Extrapolation auf neue Epitope |
| Featureauswahl jeder Art | −0.024 ehrlich | Auswahl-Optimismus grösser als jeder Gewinn |
| `nndist` als Feature | 0.825 allein | Referenzmenge unbekannt, Rezeptoren ausserhalb des Testsets |
| Koordinatenbasierte Features (`pae_iface_*`) | 0.808 | Gleichwertig zu den Tabellenwerten, brauchen aber 12.7 GB |

### Empfehlung

**Stacking einreichen.** Erwartungswert **0.864**, Boden 0.787, keine
Auswahl und damit kein Optimismus. Zweite Einreichung als Absicherung: LR auf
allen Features (0.861) — sie unterscheidet sich nur in der Frage, ob die
Familientrennung hilft.

---

## 14. Die Einreichung

`scripts/predict_stacking.py` erzeugt das Einreichungsmodell, `make_submission.py`
die Kaggle-Datei:

```bash
python3 scripts/predict_stacking.py \
    --records <clusterdata>/immrep26_nettcrfold.csv \
    --af3-confidence <data>/af3_confidence.csv \
    --seq-features   <data>/seq_features.csv \
    --tcrdist-features <data>/tcrdist_features.csv \
    --out <data>/stacking_scores.csv

python3 scripts/make_submission.py \
    --coverage <data>/coverage_test.csv \
    --scores   <data>/stacking_scores.csv \
    --score-column stacking --direction higher_better \
    --id-col tcr_id --score-col prediction \
    --out <data>/submission_stacking.csv
```

**Geprüft:** 2 636 Zeilen, Spalten `tcr_id, prediction`, IDs mengengleich mit
`test.csv` und in derselben Reihenfolge, keine Fehlwerte, Wertebereich
0.000–1.000.

Trainiert wurde auf den **1 782 gelabelten Records der fünf
Kalibrierungsepitope**; die drei zurückgehaltenen Epitope sind im Skript
zusätzlich hart ausgeschlossen, damit ein stiller Fehler dort nicht möglich
ist. Vorhergesagt wird für alle 2 636 Records — **ohne Ersatzregel**, weil
die Abdeckung vollständig ist.

Die Ausgabe enthält neben `stacking` auch die beiden Teilwerte `p_af3` und
`p_seq`. Damit lässt sich für jeden Record nachvollziehen, welche Spur ihn
nach oben bringt — Material für die Ablationsdarstellung in der Arbeit.

**Eine Eigenschaft, die zu nennen ist:** das Rangmittel zweier Rangreihen
erzeugt Bindungen — 1 958 verschiedene Werte auf 2 636 Records. Das ist
kein Fehler und in unseren Messungen bereits enthalten (AUROC wertet
Bindungen mit 0.5). Künstlich aufzulösen wäre willkürlich.

### Eingereicht am 23.10. — Public Score 0.870

| | |
|---|---|
| Datei | `submission_stacking.csv`, 2 636 Zeilen |
| Public Score | **0.870** (D4 mit `minpae_paper` allein: 0.807) |
| Leaderboard | **Platz 13 von 42**, Median 0.849 |
| unsere LOEO-Schätzung | 0.864 |

**Der Public Score ist kein unabhängiger Beleg.** Er läuft auf den fünf
Epitopen, deren Labels wir zum Trainieren benutzt haben — es ist eine
Trainingsmenge. Dass er mit 0.870 nur 0.006 über der LOEO-Schätzung liegt,
spricht gegen starke Überanpassung, mehr nicht. Der Sprung von 0.807 auf
0.870 ist deshalb **nicht** als Verbesserung zu lesen: D4 war ein reiner
Strukturscore ohne jedes Training, unser Stacking ist auf genau diese Labels
angepasst.

**Was der Upload gelehrt hat.** Die ersten beiden Versuche wurden mit
„ID column tcr_id not found" abgelehnt — hochgeladen worden war
`stacking_scores.csv`, die Zwischendatei mit fünf Spalten, statt
`submission_stacking.csv`. Ein Bedienfehler, kein Formatfehler. Die
Dateinamen waren zu ähnlich; die Zwischendatei heisst deshalb künftig besser
eindeutig anders.

Bei der Fehlersuche fiel trotzdem ein echter Mangel auf: `csv.writer`
schreibt CRLF, die Beispieldatei der Organisatoren nutzt LF.
`make_submission.py` schreibt jetzt LF. Das war nicht die Ursache, aber es
war falsch.

---

## 15. Nachtrag 26.10. — Streuung über die drei Seeds: Negativbefund

Die Idee: `max` über die Seeds (E8) wirft weg, **wie stark** die drei Posen
auseinanderliegen. Eine instabile Pose könnte ein eigenes Signal sein —
unabhängig davon, wie gut die beste Pose ist.

Gerechnet: pro Record und pro AF3-Metrik zusätzlich zur max-Aggregation
**std** (ddof = 1), **range** (max − min) und **Variationskoeffizient**
std/|mean| über die drei Seeds. Das sind 78 verwertbare Streuungsspalten zu
den 27 Basisfeatures. LOEO über die fünf Kalibrierungsepitope, 1 782
gelabelte Records, Macro-AUROC, LR mit C = 0.1 wie im AF3-Teilmodell.
Skript: `scripts/seed_streuung.py`, Zahlen in `docs/ergebnisse_streuung.csv`.

![Seed-Streuung](figures/abb7_seedstreuung.png)

### Ergebnis — nichts ausserhalb des Rauschens

| Modell | Macro | Boden | Δ Macro | besser |
|---|---|---|---|---|
| **AF3-Teilmodell (Referenz, 27)** | **0.8095** | **0.680** | — | — |
| + alle Streuung (78), ohne Auswahl | 0.8076 | 0.688 | −0.002 | 2/5 |
| + nur `__std` (26) | 0.8099 | 0.689 | +0.000 | 2/5 |
| + nur `__range` (25) | 0.8094 | 0.689 | −0.000 | — |
| + nur `__cv` (27) | 0.8088 | 0.688 | −0.001 | — |
| nur Streuung, ohne Basis | 0.7871 | 0.692 | −0.022 | — |
| **geschachtelt** (Auswahl nur auf 4 Epitopen) | **0.8105** | 0.686 | **+0.001** | 3/5 |

Gepaart über die Epitope: geschachtelt **+0.0010, SE 0.0034, p = 0.78**.
Die Nachweisgrenze liegt bei 0.03 — das ist eine **Nullmessung**, und zwar
eine deutlichere als die meisten vorigen. Der Boden steigt in jeder Variante
um +0.006 bis +0.012, getragen allein von TTDPSFLGRY; auch das liegt
weit unter der Grenze.

**[entschieden] Die Streuungsfeatures kommen nicht ins Modell.** E10
(maximal 3 Features je Teilmodell) und Gate 4 bleiben unberührt.

### Was trotzdem bemerkenswert ist

Die Streuung trägt ein **konsistent gerichtetes** Signal: roh gegen das Label
gerankt liegt der AUROC in **allen fünf** Epitopen unter 0.5 (0.19 bis 0.36),
also **viel Streuung über die Seeds = eher nicht validierend**. Als
Einzelfeature erreicht `minpae_x__range` damit Macro 0.733 — besser als jede
triviale Baseline.

Das ist inhaltlich plausibel (eine echte Bindung konvergiert über Seeds,
eine erzwungene nicht) und als Beobachtung in der Arbeit brauchbar.
**Verwertbar ist es trotzdem nicht:** es ist redundant zur Basis. Die
Information steckt bereits in der besten Pose selbst, und `max` verliert
dadurch nichts. Das reiht sich in Figure S4B ein — die AF3-Konfidenzen
messen alle dasselbe, und das gilt offenbar auch für ihre Streuung.

### Längenproxy-Prüfung: der Verdacht trägt nicht

Spearman gegen `total_len`, alle 2 645 Records:

| | \|ρ\| Median | \|ρ\| Max |
|---|---|---|
| Streuungsspalten, gepoolt | **0.221** | 0.331 (`minpae_x__range`) |
| innerhalb der Epitope | — | 0.447 |
| *Basisfeatures zum Vergleich* | *0.345* | *0.416* |

Die Streuung korreliert mit der Komplexlänge — aber **schwächer als die
Basisfeatures**, die wir seit dem 20.10. verwenden. Sie als Längenproxy zu
verwerfen wäre also inkonsistent; der Grund für die Ablehnung ist allein,
dass sie nichts beiträgt. **Nebenbefund, der in die Arbeit gehört:** die
AF3-Konfidenzen selbst sind längenabhängig (ρ bis 0.42). Weil pro Epitop
rangnormalisiert und pro Epitop gewertet wird und die Längen innerhalb eines
Epitops kaum streuen (398–422 Reste gesamt), ist das für die Metrik folgenlos.

### Herkunft der Zahlen

Gerechnet auf `allresults_merged_expanded.csv` (Ketten namentlich aufgelöst,
Abschnitt 12), nicht auf den positionellen Matrizen von
`collected_af3metrics.csv`. Beide Dateien stammen aus demselben Lauf: über
die fünf gemeinsamen Spalten (`af_confidence`, `iptm`, `ptm`, `mean_plddt`,
`plddt_cdrpep`) und alle 7 935 Zeilen gibt es **0 Abweichungen**. Die Prüfung
läuft bei jedem Aufruf mit.

---

## 16. Nachtrag 26.10. — Eintragsplausibilität: Negativbefund mit Lehrstück

Die Aufgabe lautet „ist dieser Datenbankeintrag echt?". Ein Teil der falschen
Einträge sollte sich deshalb **schon an der Sequenz selbst** zeigen — als
Rezeptor, den ein menschliches Repertoire so kaum hervorbringt, oder als
Annotationsfehler. Das wäre ein Feature ohne Labor und ohne Struktur.

Gerechnet mit **OLGA** (Sethna et al. 2019), Default-Modelle `human_T_alpha`
und `human_T_beta`, auf allen 2 636 Testrecords. Skript:
`scripts/plausibility_features.py`, Zahlen in
`docs/ergebnisse_plausibilitaet*.csv`.

**Alle Häufigkeiten stammen aus dem Generierungsmodell, nie aus dem
Datensatz.** Datensatzhäufigkeit wäre zirkulär: sie wird mitbestimmt von
genau den Studien, deren Einträge wir prüfen sollen.

![Plausibilität](figures/abb8_plausibilitaet.png)

### Der Validierungsfall besteht

`<record-id:LLWNGPMAV>` — der Record mit zeichengleichem CDR3α und CDR3β
(beide `<CDR3>`), bei dem die Kettenzuordnung des Scorers scheiterte:

| | |
|---|---|
| P_gen der α-Sequenz unter dem **α**-Modell | **0** (unmöglich) |
| dieselbe Sequenz unter dem **β**-Modell | 1.24 · 10⁻⁷ |
| Kettenverwechslungs-Score `llr_a` | **+23.1** |
| Rang unter allen 2 636 Records | **2** |

Die Vermutung aus `ENTSCHEIDUNGEN.md`, K6 — ein β-Eintrag als α annotiert — ist damit
**[gemessen] statt [vermutet]**.

Auf Rang 1 steht ein Fall, den wir **nicht kannten**:
`<record-id:NLVPMVATV>` mit CDR3α = `<CDR3>`, ebenfalls ein
β-Motiv, `llr_a` = +23.1. Das ist der einzige neue Einzelbefund dieses
Versuchs.

### Als Ranker: wertlos

LOEO über die fünf Kalibrierungsepitope, 1 782 gelabelte Records, Richtung je
Feature **vorab** festgelegt:

| Feature | Macro-AUROC allein |
|---|---|
| `pgen_min_log` | 0.594 |
| `llr_b`, `pgen_b_log` | 0.583 |
| `vj_plaus_b` | 0.545 |
| `pgen_a_log` | 0.533 |
| `llr_a`, `llr_max`, `lendev_a`, `vj_plaus_a` | **0.45–0.49** (invertiert) |
| *zum Vergleich: `nndist`* | *0.825* |
| *zum Vergleich: Sequenz-Teilmodell* | *0.832* |

Als Ergänzung des Sequenz-Teilmodells: **0.8323 → 0.8324, d = +0.0000,
p = 0.98.** Nichts, und zwar exakt nichts.

**Kein Häufigkeitsproxy** — die Korrelation zu den A3-Baselines liegt
durchgehend unter |0.09| (Record-Häufigkeit, `vdjdb_score`). Zu `nndist`
korreliert `pgen` mittelstark (ρ = −0.41 bis −0.44), was plausibel ist:
seltene Rezeptoren liegen auch weiter von ihren Nachbarn entfernt.

**Nebenbefund zur Richtung:** vier der zehn Features liegen **unter** 0.5,
die Vorabannahme „plausibel = eher validierend" trifft für sie also nicht zu.
Auffällig ist die Kettenasymmetrie: alle β-Features zeigen in die
angenommene Richtung, drei von vier α-Features invertiert. Umgedreht lägen
sie bei 0.52–0.55 — ebenfalls am Zufall. Das Vorzeichen wurde **nicht**
nachträglich gedreht.

### Das Lehrstück: eine Anreicherung, die sich in Luft auflöst

AUROC über alle Records ist die falsche Linse für einen Detektor **seltener**
Defekte. Die richtige Frage ist: sind die markierten Records für
nicht-validierend angereichert? Erste Antwort, und sie sah stark aus:

| Markierung | n | Positivrate | Basis | p |
|---|---|---|---|---|
| `llr_a > 0` | 26 | 0.192 | 0.511 | **0.001** |
| `pgen_a` am Boden | 29 | 0.241 | 0.511 | **0.004** |

Eine 2.7-fache Anreicherung für nicht-validierende Einträge, p = 0.001.
**Das wäre ein Befund für die Arbeit gewesen — und er ist falsch.**

Beim Nachprüfen, woran die P_gen-Nullen hängen, zeigte sich: **alle 27
Records mit `TRAJ58` haben P_gen = 0.** Nicht fast alle — alle. Der Grund
steht im Modell selbst: **`TRAJ58*01` hat im OLGA-Default-Modell eine leere
Keimbahnsequenz**, bei einer Nutzungswahrscheinlichkeit von P(J) = 0.019.
Über dieses Gen kann das Modell kein CDR3 erzeugen. Die Null bedeutet
„Modell kennt den Weg nicht", nicht „Rezeptor ist unplausibel".

Betroffen sind im α-Modell 11 J-Gene, im β-Modell keines. **Nur das J-Gen
zählt** [gemessen]: ein leeres J-Gen erzwingt P_gen = 0 in **28 von 28**
Fällen, ein leeres V-Gen nur in 10 von 342 (Grundrate 2.1 %) — weil die
Aminosäure-P_gen über alle V-Gene marginalisiert und der N-Terminus von
vielen V-Genen erzeugt werden kann, das C-terminale Motiv dagegen oft nur
von einem J.

Nach Ausschluss der betroffenen Records:

| Markierung | n | Positivrate | Basis | p | Bonferroni (4) |
|---|---|---|---|---|---|
| `llr_a > 0` | 12 | 0.333 | 0.514 | 0.254 | 1.00 |
| `pgen_a` am Boden | 15 | 0.400 | 0.514 | 0.442 | 1.00 |
| `pgen_b` unterstes Prozent | 18 | 0.222 | 0.514 | 0.016 | 0.065 |
| `vj_plaus_a` am Boden | 103 | 0.427 | 0.514 | 0.084 | 0.335 |

**Die beiden signifikanten Befunde sind verschwunden.** Übrig bleibt
`pgen_b` im untersten Prozent, das die Bonferroni-Korrektur nicht übersteht,
und dessen Richtung über die Epitope nicht konsistent ist (bei NLVPMVATV
zeigt es umgekehrt: 0.50 gegen 0.28).

`covered_a` steht als Gültigkeitsmarke in der Featuredatei. Es ist **kein
Prädiktor** und gehört in kein Modell — es sagt nur, ob `pgen_*` für diesen
Record überhaupt interpretierbar ist.

### Was von TRAJ58 bleibt

Die Anreicherung war real, nur nicht als Plausibilitätsbefund: unter den
gelabelten Records sind **13 von 14 TRAJ58-Einträgen nicht-validierend**
(Positivrate 0.071 gegen 0.514, p = 0.0008). Das ist eine Aussage über **ein
J-Gen**, bei n = 14, und mit einer naheliegenden alternativen Erklärung —
`TRAJ58` grenzt sequenzähnlich an seine Nachbarn und ist ein bekannter
Kandidat für Fehlannotation. **[vermutet], nicht weiterverfolgt, nicht im
Modell.** In die Arbeit gehört es als Beobachtung, nicht als Befund.

### Verdikt

**Das Feature-Set kommt nicht ins Modell.** Es rankt nicht, es ergänzt
nichts, und seine einzige scheinbar belastbare Anreicherung war ein
Werkzeugartefakt.

Zwei Dinge sind es trotzdem wert, berichtet zu werden:

1. **Der Validierungsfall und sein unbekannter Zwilling.** Zwei von 2 636
   Records tragen nachweislich eine β-Sequenz in der α-Spalte. Als Anekdote
   zur Datenqualität in VDJdb brauchbar, als Feature nicht — zwei Records
   bewegen keinen AUROC.
2. **Der Fehler selbst.** Er reiht sich in dieselbe Klasse wie die stillen
   `nan` und das falsche Vorzeichen: ein Werkzeug liefert einen Wert, der
   wie ein Messergebnis aussieht, aber eine Eigenschaft des Werkzeugs ist.
   Hier hätte er es fast in die Arbeit geschafft, mit p = 0.001 im Rücken.
   **Die Gegenprobe war nicht „ist p klein genug", sondern „woran hängt das
   eigentlich".**

---

## 17. Vorab-Festlegung 29.10. — Geometrie aus den `model.cif`

**Dieser Abschnitt ist geschrieben, bevor eine einzige Zahl vorlag.** Das ist
der Unterschied zu E17, wo die Auswahlregel nach Sichtung der Ergebnisse
aufgeschrieben wurde — dort steht der ehrliche Status dabei, hier gibt es
ihn nicht zu beichten. Der Lauf hängt am Cluster (VPN), die Auswertung steht
fertig im Repo.

### Warum überhaupt noch etwas aus denselben Dateien

Die AF3-**Konfidenzen** sind als Familie ausgereizt und das ist mehrfach
gemessen: 19 Features so gut wie das beste einzelne (Abschnitt 9), blinde
Konsense ununterscheidbar (0.855 / 0.856 / 0.857), zwölf zusätzliche
Konfidenzen +0.0008. Die Publikation findet dasselbe — *„other AlphaFold3
confidence scores show approximately equal performance"* (Figure S4B)
**[belegt]**.

Alle diese Maße stammen aus demselben Konfidenzkopf desselben Netzes. Die
**Koordinaten** sind die einzige Größe in denselben Dateien, die das nicht
tut. Geometrie ist damit nicht „noch ein Feature", sondern die letzte
unabhängige Achse, die die vorhandenen Strukturen hergeben.

| Größe | woher |
|---|---|
| Kreuzungswinkel TCR über pMHC, Abweichung vom kanonischen Bereich | CDR3-Zentroide gegen die Achse der grubenbildenden MHC-Helices |
| Schweratomkontakte CDR3α/β–Peptid unter 5 Å | Atompaare |
| vergrabene Oberfläche an der TCR-Peptid-Grenzfläche | Shrake-Rupley, Zweikörper, Probe 1.4 Å |
| Eindringtiefe der CDR3-Schleifen in die Furche | Helixrand minus tiefstes CDR3-Atom entlang der Grubennormale |
| Peptid- gegen MHC-getragen | Kontaktverhältnis, ganze Ketten und nur CDR3 |

Seed: **beste Pose nach `minpae_paper`** (E8/E16), also dieselbe Pose, auf
der die Konfidenzfeatures des Einreichungsmodells sitzen.

### Das Entscheidungskriterium, vorab

> **|Spearman| zu `minpae_paper` unter 0.3** → neue Information, das
> Teilmodell lohnt, auch wenn das Feature allein schwach rankt.
> Darüber → Umschreibung der Konfidenz, verworfen.

Dazu der **Jaccard im obersten Zehntel**, weil Korrelation im Rumpf der
Verteilung die falsche Linse ist. K8 hat das an `nndist` ↔ `minpae_paper`
gezeigt: Spearman +0.47 bis +0.60, Jaccard im Top-Dezil aber 0.00 bis 0.38.
Global korreliert, am bewertungsrelevanten Ende disjunkt. Ein Feature mit
|ρ| = 0.4 und Jaccard 0.05 ist deshalb **nicht** automatisch verworfen,
sondern ein Fall für die Diskussion — das Urteil wird dann begründet, nicht
per Schwelle wegdefiniert.

**Die Nachweisgrenze gilt weiter:** n = 5 Epitope, alles unter ≈ 0.03 Macro
ist nicht von Rauschen zu trennen. Gepaarte Tests auf **Epitopebene**, nie
über Records (K12, zurückgenommener Befund 2).

### Richtungen — vorab festgelegt, nicht nachträglich gedreht

Alle **[vermutet]**, keine gemessen. Mehr Kontakt, mehr vergrabene Fläche,
tiefere Schleife, peptidzentrierter als MHC-getragen, näher am kanonischen
Winkel → jeweils *eher validierend*. Die **rohen Winkel stehen absichtlich
nicht** in `DIRECTION`: sie sind nicht monoton, nur ihre Abweichung ist als
Ranker lesbar. Festgehalten in `tests/test_af3_geometry.py`, nach der Lehre
aus K12 (falsches Vorzeichen, 0.11 AUROC, keine Fehlermeldung).

### Zwei Fallstricke, die beim Bauen auffielen

1. **Die Helixachse aus der SVD hat ein beliebiges Vorzeichen.** Ohne
   Festlegung wäre derselbe Komplex je nach Rundung 45° oder 135° — ein
   Feature aus Rauschen, und zwar eines, das niemandem auffällt. Die Achse
   wird deshalb an der Peptidrichtung N→C ausgerichtet, die Normale zeigt
   zum TCR. Erst dadurch ist der Winkel zwischen Records vergleichbar, und
   er unterscheidet dann auch die kanonische von der umgekehrten
   Andockpolarität, statt beide aufeinanderzufalten.
2. **MHC-Nummerierung ist nicht verlässlich.** Die grubenbildenden Residuen
   werden numerierungsfrei bestimmt (Cα innerhalb 12 Å vom Peptid) — das
   sind genau die α1/α2-Helices, unabhängig davon, ob die Kette als α1α2
   oder als ganze Ektodomäne modelliert ist. Die nummerierungsbasierte
   Variante läuft als Gegenprobe mit und entscheidet nichts.

### Prüfung ohne Clusterdaten

`tests/test_af3_geometry.py`, 20 Tests gegen einen von Hand nachrechenbaren
Idealkomplex: SASA gegen analytische Fälle (isoliertes Atom = 4πR²,
Kugelkappe), Kreuzungswinkel = 45°, Rand und Eindringtiefe abgelesen,
Kontakte ausgezählt, Seedwahl, bares `nan`. Der schärfste davon ist die
**Rotations- und Translationsinvarianz**: jede dieser Größen ist geometrisch
und darf nicht davon abhängen, wie der Komplex im Raum liegt — das fängt
praktisch jeden Bezugssystemfehler.

---

## 18. RTR ohne GPU, 29.10. — der Offset ist real, aber er ist kein Rauschen

Die Blockade bei der Betreuung (C2/E13, Kontrollepitop-Lauf, ~10 GPU-h) lässt sich
umgehen: statt denselben TCR gegen ein Kontrollepitop zu rechnen, wird jede
AF3-Konfidenz **innerhalb des Epitops** auf reaktivitätsfreie
TCR-Eigenschaften regressiert und das **Residuum** als Feature genommen.

    metrik ~ CDR3α-Länge + CDR3β-Länge + total_len + TRAV + TRBV

Skript `scripts/rtr_residual.py`, Zahlen in `docs/ergebnisse_rtr*.csv`,
Figur `docs/figures/abb9_rtr.png`. LOEO, 1 782 gelabelte Records, 27
AF3-Konfidenzen, Macro-AUROC. **0 GPU, 0 Cluster.**

![RTR](figures/abb9_rtr.png)

### Der Offset existiert, und er ist groß

**[gemessen]** Die Kovariaten erklären einen erheblichen Teil jeder
Konfidenzmetrik — Median R²:

| Kovariaten | Median R² | Max |
|---|---|---|
| Längen allein | 0.145 | 0.290 |
| V-Gene allein | **0.388** | 0.573 |
| beides | **0.418** | 0.585 |

Rund **40 % der Varianz** einer AF3-Konfidenz innerhalb eines Epitops hängt
an der Identität des Rezeptors, nicht an seiner Passung zum Peptid. Die
Prämisse von C2 ist damit **bestätigt**: ein TCR-spezifischer Offset ist da
und er ist nicht klein.

### Ihn zu entfernen schadet — durchgehend und deutlich

**[gemessen]** Residuum **statt** Rohmetrik, AF3-Teilmodell:

| Kovariaten | roh | Residuen | Δ | besser in |
|---|---|---|---|---|
| Längen | 0.8095 | 0.7432 | **−0.066** ± 0.006 | **0 / 5** |
| V-Gene | 0.8095 | 0.6746 | **−0.135** ± 0.020 | **0 / 5** |
| beides | 0.8095 | 0.6699 | **−0.140** ± 0.019 | **0 / 5** |

Einzeln gerechnet: **0 von 27 Metriken** gewinnen, in keinem Kovariatensatz.
Das ist kein Nullbefund, das ist ein klares Gegenteil — und mit Δ = −0.14
weit über der Nachweisgrenze von 0.03.

### Warum: der Offset trägt das Signal

Die Gegenprobe, die vorab geplant war und ohne die das Ergebnis nicht
lesbar wäre — **die Kovariaten allein als Ranker**:

| Kovariaten allein | Macro | Boden |
|---|---|---|
| Längen | **0.601** | 0.463 |
| V-Gene | 0.514 | 0.390 |
| beides | 0.595 | 0.440 |

CDR3-Längen allein ranken mit **0.601**. Das deckt sich mit K12, wo
`freq_vpair` allein 0.805 erreichte: **TCR-Eigenschaften sind in dieser
Aufgabe prädiktiv.** Wer auf sie residualisiert, entfernt deshalb nicht
Störgröße, sondern Signal.

**Das ist die inhaltliche Pointe, und sie ist spezifisch für ein
Denoising-Problem.** Bei der Frage „bindet dieser TCR?" wäre ein
rezeptorabhängiger Faltungs-Offset eine Störgröße. Bei der Frage „ist dieser
Datenbankeintrag echt?" ist er es nicht: falsche Einträge sind
überzufällig Rezeptoren mit ungewöhnlichen Längen und seltenen V-Genen —
genau die, die AF3 auch schlechter modelliert. Konfidenz und Plausibilität
laufen hier parallel, und die Residualisierung trennt sie auseinander.

### Der eine positive Effekt — und zwei Kontrollen, die ihn nicht erklären

Behält man die Rohmetrik **und** nimmt das Residuum zusätzlich dazu:

| Modell | Macro | Boden | Δ gegen roh | besser in |
|---|---|---|---|---|
| roh (27) | 0.8095 | 0.680 | — | — |
| roh + Residuen, V-Gene (54) | **0.8235** | 0.682 | **+0.0140** ± 0.0107 | **4 / 5** |
| roh + 27 Rauschspalten | 0.8079 | 0.676 | −0.0016 | 2 / 5 |
| roh + V-Gene direkt (90 One-Hots) | 0.8055 | 0.669 | −0.0041 | 1 / 5 |

Die beiden Kontrollen schließen die naheliegenden Erklärungen aus: es ist
**nicht** Modellkapazität (Rauschspalten bringen nichts) und **nicht** der
bekannte V-Gen-Effekt aus K12 (V-Gene direkt bringen nichts). Der Kontrast
zwischen Metrik und ihrem Residuum trägt also etwas Eigenes.

**Trotzdem kein Befund:** +0.014 ± 0.011 liegt unter der Nachweisgrenze
0.03, bei n = 5. In der Arbeit als „nicht nachweisbar, Richtung konsistent
in 4 von 5 Epitopen" formulieren, nicht als Verbesserung.

### Was das für C2 heißt

**C2 verliert seine Begründung, aber nicht formal.** Was hier gemessen wurde,
ist ein **Stellvertreter**: V-Gen und Länge sind eine grobe Beschreibung von
„welcher Rezeptor", nicht der echte RTR-Offset, den ein Kontrollepitop-Lauf
pro TCR misst. Ein echter Kontrollepitop-Lauf könnte eine feinere Größe
liefern.

Zu erwarten ist davon aber wenig, und das aus drei unabhängigen Richtungen:

1. **[gemessen, hier]** Der grob geschätzte Offset trägt Signal statt
   Störung; ihn zu entfernen kostet bis zu 0.14.
2. **[belegt]** Die Publikation zeigt in Figures S4C/S4D ausdrücklich
   *„lack of performance in ranking TCRs that do not have validating
   reactivity"* — RTR trennt validierend von nicht-validierend nicht (K8).
3. Die 0.83–0.90 bei LTDEMIAQY stammen aus **Aufgabe 2** (kognates Epitop
   zuordnen), wo beide Klassen validierende TCRs sind — eine andere Frage.

**Empfehlung: C2 streichen statt weiter auf die Betreuung zu warten.** Die
offene Frage 1 (Container und Run-Skript) verliert damit ihren einzigen
Anlass. Das ist eine inhaltliche Entscheidung mit Messung im Rücken, kein
Aufgeben an einer Blockade — und so gehört sie in die Arbeit.

### Ein Vorbehalt, der mitgeschrieben gehört

Die Residualisierung läuft innerhalb des Epitops über **alle** Records, auch
die des gehaltenen Epitops. Sie nutzt dabei **keine Labels**, nur
Sequenzeigenschaften — dieselbe transduktive Lage wie die
Rangnormalisierung je Epitop, die wir ohnehin fahren (M3). Zur Testzeit ist
das zulässig, weil die Testsequenzen vorliegen. Ein induktives Verfahren ist
es nicht, und so ist es zu beschreiben.

---

## 19. Minimax über Epitope, 29.10. — die Erwartung war falsch, in beide Richtungen

Beide Teilmodelle werden bisher auf **mittlere** Log-Loss gefittet. Ein
schwaches Epitop geht darin unter: es stellt ein Fünftel der Records und
wird nicht anders behandelt als die anderen vier. Naheliegende Idee: die
Trainingsepitope iterativ **invers zu ihrer aktuellen LOEO-AUROC** gewichten
(multiplikatives Hedge-Update, drei Runden), sodass das schwächste das
Fitting dominiert.

    w_j  ←  w_j · exp(η · (Mittel(auc) − auc_j))

Skript `scripts/minimax_stacking.py`, Zahlen `docs/ergebnisse_minimax*.csv`,
Figur `docs/figures/abb10_minimax.png`.

![Minimax](figures/abb10_minimax.png)

### Vorweg: die Metrik belohnt den Boden nicht direkt

Die Wettbewerbsmetrik ist das **Macro über drei private Epitope**, also ein
Mittelwert, nicht ein Minimum. Ein höherer Boden ist deshalb kein direkter
Gewinn, sondern eine **Absicherung** gegen den Fall, dass eines der drei
schwach ausfällt — das Argument von E17. Stichhaltig, aber ein
Varianzargument. Beides wird unten berichtet.

### Das Ergebnis: Mittelwert *und* Boden fallen, monoton

**[gemessen]** LOEO, 1 782 gelabelte Records, 27 AF3- und 28
Sequenzfeatures, Kombination wie im Einreichungsmodell (Rangmittel):

| η | Macro | Boden | GIL | YLQ | TTD | NLV | GLC |
|---|---|---|---|---|---|---|---|
| **0 (heute)** | **0.8645** | **0.790** | 0.897 | 0.930 | 0.805 | 0.901 | **0.790** |
| 2 | 0.8632 | 0.784 | 0.897 | 0.930 | 0.807 | 0.898 | 0.784 |
| 4 | 0.8623 | 0.782 | 0.896 | 0.928 | 0.807 | 0.898 | 0.782 |
| 8 | 0.8576 | 0.776 | 0.892 | 0.927 | 0.795 | 0.898 | 0.776 |
| 16 | 0.8542 | 0.776 | 0.886 | 0.927 | 0.784 | 0.898 | 0.776 |
| **geschachtelt** | **0.8575** | **0.776** | 0.897 | 0.930 | 0.784 | 0.901 | 0.776 |

**Die Erwartung war „Mittelwert gleich oder minimal schlechter, Boden
höher". Gemessen ist: beides schlechter, und zwar monoton in η.** Geschachtelt
gegen heute: Δ = **−0.0070** ± 0.0044, **besser in 0 von 5** Epitopen. Der
Boden fällt von 0.790 auf 0.776.

Das Delta liegt unter der Nachweisgrenze 0.03 — es ist also kein „Minimax
schadet deutlich", sondern **„Minimax bringt nichts, und die Richtung ist
konsistent negativ".** Die Monotonie über fünf η-Werte und 0/5 Epitope
macht das belastbarer als der Punktschätzer allein.

### Warum — der Mechanismus ist ablesbar

Panel (c) zeigt es: das **AF3-Teilmodell hebt immer TTDPSFLGRY** (Gewicht
3.66 gegen 0.14–0.24 der übrigen), das **Sequenz-Teilmodell immer
GLCTLVAML** (3.71). Das sind jeweils ihre eigenen schwächsten Epitope.

| ausgelassen | stärkstes Trainingsgewicht (AF3) |
|---|---|
| GILGFVFTL | TTDPSFLGRY 3.62 |
| GLCTLVAML | TTDPSFLGRY 3.80 |
| NLVPMVATV | TTDPSFLGRY 3.61 |
| YLQPRTFLL | TTDPSFLGRY 3.61 |
| TTDPSFLGRY | GLCTLVAML 2.12 |

**Das ist der Fehlschluss im Ansatz.** Das Verfahren spezialisiert das
Modell auf das schwächste Epitop *der Trainingsmenge*. Das hilft nur, wenn
das gehaltene Epitop diesem ähnelt. Tut es nicht — und das ist kein
Zufallsbefund, sondern dieselbe Erkenntnis wie bei der Analogie-Zuordnung,
die am 20.10. gestrichen wurde: **Epitope übertragen nicht aufeinander.**
Ein Epitop ist schwer aus eigenen Gründen, nicht aus einem Grund, den das
Modell durch mehr Aufmerksamkeit lernen könnte.

Dazu kommt: GLC ist der Boden, aber wenn GLC gehalten wird, kann das
Verfahren GLC gar nicht höher gewichten — es sieht nur die anderen vier.
**Den Boden zu heben ist mit einem Verfahren, das den Boden nur im Training
kennt, strukturell nicht möglich.**

### Die Hyperparameterwahl hat es verschlimmert

Das innen gewählte η war für TTD und GLC jeweils **16** — der inneren LOEO
auf vier Epitopen nach der beste Wert, außen der schlechteste. Der
Auswahl-Optimismus im Boden beträgt **+0.0140**: das beste feste η sieht
0.790 wert aus, geschachtelt sind es 0.776.

Hier ist das bemerkenswert, weil es ein **negatives** Optimum war: die
Auswahl hat nicht nur nichts gewonnen, sie hat aktiv das schlechtere η
gewählt. Bei n = 4 inneren Epitopen ist der innere Boden ein einzelner
Wert, also maximal verrauscht. Dasselbe Muster wie in Abschnitt 9
(freie Vorwärtsauswahl, +0.029 Optimismus), nur schärfer.

### Verdikt

**Verworfen. Das Stacking bleibt auf mittlerer Log-Loss.** Der Befund ist
für die Arbeit brauchbar, weil er eine plausible und naheliegende Idee mit
einem klaren Mechanismus widerlegt — und weil er die E17-Begründung
präzisiert: den Boden heben ist ein legitimes *Auswahlkriterium zwischen
fertigen Modellen*, aber kein brauchbares *Fitting-Ziel*. Die beiden Dinge
sahen sich ähnlich genug, dass der Versuch nötig war.

---

## 20. Epitopabhängiges Mischungsverhältnis, 29.10. — am Deckel gescheitert

Das Einreichungsmodell mittelt die Ränge beider Teilmodelle **fest zur
Hälfte**. Frage: gäbe es pro Epitop ein besseres Gewicht *w*, und ließe es
sich aus labelfreien Epitop-Eigenschaften vorhersagen?

Skript `scripts/mixweight_epitope.py`, Zahlen `docs/ergebnisse_mixweight*.csv`,
Figur `docs/figures/abb11_mixweight.png`.

![Mischungsgewicht](figures/abb11_mixweight.png)

**Vorab festgelegt, weil n = 5:** maximal **ein** Prädiktor und eine
monotone Ein-Parameter-Form *w*(z) = σ(a·z) mit standardisiertem z. Die Form
enthält das feste Mittel als Spezialfall (a = 0 → *w* = 0.5) — das Nullmodell
ist also kein anderes Modell, sondern ein Punkt im selben Parameterraum.
Gewertet geschachtelt über die **ganze** Kette, Prädiktorwahl eingeschlossen.
**Hürde: +0.02 Macro, sonst verwerfen.**

### Der Deckel entscheidet, bevor irgendetwas vorhergesagt wird

**[gemessen]** Rückblickend optimales *w* je Epitop, also mit perfektem
Wissen:

| Epitop | *w\** | AUROC bei *w\** | bei *w* = 0.5 | Gewinn |
|---|---|---|---|---|
| GILGFVFTL | 0.43 | 0.8966 | 0.8966 | +0.0000 |
| YLQPRTFLL | 0.31 | 0.9336 | 0.9302 | +0.0034 |
| TTDPSFLGRY | 0.09 | 0.8396 | 0.8053 | +0.0343 |
| NLVPMVATV | 0.52 | 0.9008 | 0.9008 | +0.0000 |
| GLCTLVAML | 0.82 | 0.8065 | 0.7897 | +0.0168 |
| **Macro** | | **0.8762** | **0.8645** | **+0.0117** |

**Das Orakel liegt bei +0.0117 — unter der Hürde von 0.02.** Damit ist das
Experiment entschieden, *bevor* ein einziger Prädiktor geprüft wurde: selbst
mit perfekter Vorhersage von *w* ist hier nicht genug zu holen. Panel (a)
zeigt warum: die AUROC-Kurven über *w* sind **flach um das Optimum**, bei GIL
und NLV liegt *w\** praktisch auf 0.5.

Das ist die nützlichste Form eines Negativbefunds — eine **Obergrenze**, die
unabhängig von jeder Methode gilt. In der Arbeit so formulieren: nicht „wir
haben keinen Prädiktor gefunden", sondern „es gibt nichts zu finden, was die
Hürde nähme".

### Die Vorhersage schadet dann auch, wie zu erwarten

| | Macro |
|---|---|
| festes Mittel *w* = 0.5 | **0.8645** |
| geschachtelt vorhergesagt | **0.8437** |
| Orakel (Obergrenze) | 0.8762 |

Δ = **−0.0208** ± 0.0096, **besser in 0 von 5** Epitopen. Die Hürde ist nicht
genommen, und zwar mit dem falschen Vorzeichen.

### Warum — zwei Lehrstücke über n = 5

**Erstens: der „stärkste Prädiktor" ist ein einzelner binärer Split.**
Spearman gegen *w\**:

| Merkmal | ρ | p |
|---|---|---|
| `pep_len` | −0.707 | 0.182 |
| `hla_a0201` | +0.707 | 0.182 |
| `dist_mean`, `minpae_mean` | −0.700 | 0.188 |
| `shannon_vpair` | −0.400 | 0.505 |
| *`nndist_mean` (nur Vergleich)* | *−0.200* | *0.747* |

Panel (c) macht es sichtbar: **`pep_len` hat nur zwei Werte**, 9 und 10.
TTDPSFLGRY ist das einzige 10-mer — und zufällig auch das einzige
Nicht-A\*02:01-Epitop. Beide Spitzenprädiktoren sind also **dieselbe**
Aussage: „TTD oder nicht". Ein ρ von 0.707 bei n = 5 ist hier keine
Monotonie, sondern eine Gruppenzugehörigkeit mit vier gegen einen.

**Zweitens: die Prädiktorwahl war in jedem Fold eine andere.**

| ausgelassen | gewählter Prädiktor | *w* vorhergesagt | *w\** |
|---|---|---|---|
| GILGFVFTL | `minpae_mean` | 0.99 | 0.43 |
| YLQPRTFLL | `pep_len` | 0.63 | 0.31 |
| TTDPSFLGRY | `n_records` | 0.52 | 0.09 |
| NLVPMVATV | `shannon_vpair` | 0.15 | 0.52 |
| GLCTLVAML | `minpae_sd` | 0.50 | 0.82 |

**Fünf Folds, fünf verschiedene Prädiktoren, und keine einzige Vorhersage
nahe am wahren *w\**.** Bei GIL wird 0.99 vorhergesagt, wo 0.43 richtig
wäre. Das ist kein Modell, das knapp scheitert — es ist Rauschen mit
Vorzeichen. Dieselbe Instabilität wie beim Minimax (Abschnitt 19), wo das
innen gewählte η außen das schlechteste war.

### Verdikt

**Verworfen. Das feste Mittel *w* = 0.5 bleibt.** Der Befund ist für die
Arbeit wertvoller als ein knapper Gewinn es wäre, weil er zwei Dinge
quantifiziert: den **Deckel** (+0.0117, methodenunabhängig) und die
**Instabilität der Auswahl bei fünf Epitopen** (fünf Folds, fünf
Prädiktoren). Zusammen mit Abschnitt 9 (+0.029 Optimismus) und Abschnitt 19
(η-Wahl greift ins Negative) ergibt das ein durchgehendes Muster, das in
die Diskussion gehört: **bei n = 5 ist jede datengetriebene Auswahl auf
Epitopebene teurer als der Verzicht darauf.**

Nebenbefund zu `nndist`: als Epitop-Beschreibung ist es der **schwächste**
Kandidat von allen (ρ = −0.200). Es lief ohnehin nur als Vergleich mit,
nicht als zulässiger Prädiktor — die Referenzmenge der Organisatoren ist
unbekannt (offene Frage 2), und eine Größe, die das Mischungsverhältnis
steuert, dürfte keine Labelinformation tragen.

---

## 21. Diagnostik am fertigen Modell, 29.10. — ein Befund, der in die Arbeit gehört

Kein Verbesserungsversuch, sondern vier nie gestellte Fragen an das
bestehende Stacking. Skript `scripts/diagnostik.py`, Zahlen
`docs/ergebnisse_diagnostik_*.csv`, Figur `docs/figures/abb12_diagnostik.png`.

![Diagnostik](figures/abb12_diagnostik.png)

### Die AF3-Spur überträgt besser als die Sequenzspur

**[gemessen]** Für jedes Feature die Einzel-AUROC in jedem der fünf Epitope,
dann Mittel und Spannweite. Das ist die belastbare Form der Transferfrage:
eine Verteilungsverschiebung der Rohwerte sagt wenig, weil die
Rangnormierung je Epitop sie einebnet — was zählt, ist die **Richtung**.

| | mittlere AUROC | Median-Spanne über Epitope | Features mit min < 0.5 |
|---|---|---|---|
| **AF3** (27) | **0.786** | **0.181** | **0** |
| **Sequenz** (28) | 0.725 | 0.241 | **2** |

Die Sequenzfeatures sind im Mittel schwächer **und** schwanken stärker, und
zwei von ihnen kippen in mindestens einem Epitop unter den Zufall. Kein
einziges AF3-Feature tut das. Die fünf instabilsten Features sind alle
Nachbarschaftsgrößen (`knn10_b`, `knn5_b`, `knn5_tcr`, `knn3_b`, `knn3_tcr`),
Spannweite 0.27–0.29.

Die Verschiebung zu den drei privaten Epitopen zeigt dasselbe, unabhängig
gemessen: Median-KS-Abstand **AF3 0.089, Sequenz 0.252**, Maximum 0.225 gegen
0.417. Am stärksten verschoben sind die V-Gen-Häufigkeiten (`freq_trbv` 0.417)
und wieder die Nachbarschaftsgrößen.

**Das ist das stärkste Argument für den Strukturkern, das wir haben** — und
es ist ein gemessenes, kein programmatisches. Auf den Kalibrierungsepitopen
ist der Sequenzpfad *besser* (0.833 gegen 0.810). Für drei **neue** Epitope
ist er die unsicherere Hälfte. Die Struktur ist nicht die stärkere Spur, sie
ist die **verlässlichere** — und deshalb gehört sie in ein Modell, das auf
ungesehene Epitope übertragen muss.

### `ambiguous` verwerfen ist richtig, jetzt auch unter der Wettbewerbsmetrik

| Variante | Macro | Boden | Δ | besser in |
|---|---|---|---|---|
| **verwerfen (E9)** | **0.8643** | **0.789** | — | — |
| negativ, Gewicht 0.25 | 0.8639 | 0.789 | −0.0003 | 2/5 |
| negativ, Gewicht 0.5 | 0.8629 | 0.786 | −0.0014 | 0/5 |
| als negativ | 0.8620 | 0.784 | −0.0023 | 0/5 |

Monoton: je mehr Gewicht die 252 `ambiguous` bekommen, desto schlechter.
**E15 ist damit erledigt** — die Doppelkonvention war seit K6 nur noch eine
Robustheitsprobe, und sie ist bestanden. Die 14 % zusätzlichen
Trainingsdaten sind nicht nutzbar, und das passt zur Semantik: „nicht
nachgewiesen" ist eben nicht „nachgewiesen nicht".

### Uneinigkeit der Teilmodelle sagt den Fehler voraus

**[gemessen]** ρ(|Rang<sub>AF3</sub> − Rang<sub>Seq</sub>|, Fehler) =
**+0.339**, p = 3·10⁻⁴⁹. Je Epitop, Records nach Uneinigkeit halbiert:

| Epitop | einige Hälfte | uneinige Hälfte | Differenz |
|---|---|---|---|
| NLVPMVATV | 0.946 | 0.819 | **+0.127** |
| GLCTLVAML | 0.843 | 0.736 | **+0.107** |
| GILGFVFTL | 0.926 | 0.836 | +0.091 |
| TTDPSFLGRY | 0.848 | 0.763 | +0.084 |
| YLQPRTFLL | 0.937 | 0.926 | +0.011 |

In **5 von 5** Epitopen, und der Effekt ist groß. Verwertbar ist er nicht —
Uneinigkeit sagt, *dass* es unsicher ist, nicht *wohin*, und AUROC kennt kein
Enthalten. Aber er belegt die Entwurfsentscheidung: die beiden Teilmodelle
sehen wirklich Verschiedenes, sonst gäbe es diese Spreizung nicht.

Für die Arbeit ist das die Antwort auf „wo scheitert das Modell": **an den
Records, bei denen Struktur und Sequenz gegeneinander zeigen** — und
YLQPRTFLL, das einzige Epitop ohne nennenswerte Spreizung, ist auch das mit
der höchsten AUROC.

### Das Rangmittel ist optimal

Sieben parameterfreie Kombinationsregeln:

| Regel | Macro | Boden |
|---|---|---|
| **Rangmittel (heute)** | **0.8643** | 0.789 |
| Mittel der Logits | 0.8642 | **0.790** |
| geometrisches Mittel | 0.8602 | 0.786 |
| harmonisches Mittel | 0.8546 | 0.778 |
| Maximum (optimistisch) | 0.8506 | 0.772 |
| extremerer Rang gewinnt | 0.8501 | 0.786 |
| Minimum (pessimistisch) | 0.8435 | 0.773 |

Das Logit-Mittel ist nicht unterscheidbar (−0.0001), alles andere verliert.
Die geschachtelte **Regelwahl** erreicht 0.8637 — wieder unter dem festen
Rangmittel. Zum vierten Mal dasselbe Muster.

### Was das für die Einreichung heißt

**Nichts ändert sich am Modell.** Der Gewinn ist ein Argument, kein
AUROC-Punkt: die Begründung des Strukturkerns steht jetzt auf einer Messung
(Stabilität und Verschiebung) statt auf der Projektvorgabe. Für das
`submission details`-Feld und die Diskussion ist das wertvoller als +0.001.
