# Versuchshistorie — was ausprobiert wurde, was trug und was nicht

Stand 26.10.2026. Dieses Dokument ist der **chronologische Überblick**: was
wir in welcher Reihenfolge versucht haben, was dabei herauskam und warum wir
es behalten oder verworfen haben. Es ersetzt keine der anderen Dateien,
sondern verbindet sie:

| Datei | Rolle |
|---|---|
| `docs/FEATUREWAHL.md` | die Begründungen und Zahlen im Detail |
| `KAGGLE_IMMREP26.md` | der tatsächliche Wettbewerb (Regeln, Testset, Metrik) |
| `CLUSTER_STATUS.md` | Cluster-Bestandsaufnahme mit Befehlen zum Nachrechnen |
| `VORGEHEN.md` | der Plan und der aktuelle Stand |
| **dieses Dokument** | **die Historie: Versuch → Ergebnis → Verdikt** |

**Alle Zahlen sind Macro-AUROC**, voller ROC-AUC je Epitop, `ambiguous`
verworfen, LOEO über die fünf Kalibrierungsepitope (1 782 gelabelte Records).
Wo ältere Zahlen in einer anderen Metrik stehen, ist das vermerkt — sie sind
**nicht** vergleichbar.

**Die Nachweisgrenze liegt bei 0.03.** Bei effektiv n = 5 Epitopen und einem
Standardfehler von 0.05–0.10 ist alles darunter nicht von Rauschen zu
trennen. Diese Zahl ist der Massstab für jedes Verdikt unten.

---

## 1. Das kürzeste mögliche Fazit

Von allem, was wir in elf Tagen gemessen haben, liegt **genau ein Effekt**
ausserhalb der Nachweisgrenze: **Struktur und Sequenz zu verbinden**
(+0.053 gegen AF3 allein). Alles andere — welche AF3-Metrik, welcher
Modelltyp, welche Architektur, wie viele Features, welche Seed-Aggregation,
welche Interface-Definition — ist eine Nullmessung.

Das ist kein Scheitern, sondern das Ergebnis. Es deckt sich mit Messemaker
et al., Figure S4B (*„other AlphaFold3 confidence scores show approximately
equal performance"*) und wir haben es seither **fünfmal unabhängig**
reproduziert.

---

## 2. Zeitstrahl

### Phase 0 — Bestandsaufnahme, 15.10.

| Versucht | Ergebnis | Verdikt |
|---|---|---|
| Clusterzugang, Datenlage sichten | 2 642 Records, 2 067 mit Struktur gezählt | **Zählung war falsch**, siehe 18.10. |
| MSA-Abdeckung prüfen | 4 449 / 4 449 MSAs vorhanden, 0 fehlend | ✅ hielt stand |
| `ambiguous`-Anteil auszählen | 252 / 2 034 = 12.4 % | ✅ hielt stand |
| Literaturabgleich zu den Konfigurationsfragen | E1–E12 entschieden | teils später umgeworfen |

Festlegungen aus diesem Tag, die bis heute gelten: **3 Seeds** (E1),
**4 Ketten ohne B2M** (E2), `ambiguous` verwerfen (E9), Rangnormalisierung
je Epitop, keine direkte pAUC-Optimierung.

Festlegungen, die noch am selben Abend umgedreht wurden: **E7** (ipSAE statt
Interface-PAE als Nullhypothese), **E8** (`max` statt `mean` über die Seeds),
**harte Regel 4** (VDJdb-trainierte Prädiktoren von verboten auf
prüfpflichtig).

### Phase 1 — die erste Pipeline, 18.10.

| Versucht | Ergebnis | Verdikt |
|---|---|---|
| Scorer `af3_score.py` aus `confidences.json` + `model.cif` | lief, 2 642 Records | ✅ korrekt, aber später überflüssig |
| Kettenzuordnung über Sequenzgleichheit statt Position | verifiziert: A = MHCα, C = Peptid, D = TCRα, E = TCRβ | ✅ hielt stand |
| Gate 1 gegen Häufigkeit und Studie | „bestanden, +0.131, 5/5" | ❌ **wertlos**, lief gegen zwei konstante Spalten |

**Der Tag korrigierte den grössten Irrtum der Planung:** die 575 fehlenden
Strukturen existierten nie. 2 642 / 2 642 waren vollständig, die 2 067 waren
eine Fehlzählung. Damit entfielen 9.6 geplante GPU-Stunden und ein ganzes
Gate — und die daraus abgeleitete „Längenverzerrung" der Stichprobe war
ebenfalls gegenstandslos.

### Phase 2 — das Testset wird bekannt, 20.10.

| Versucht | Ergebnis | Verdikt |
|---|---|---|
| Testset gegen den Cluster-Pool joinen | **2 633 / 2 636** exakt über `tcr_id` | ✅ besser als erhofft |
| Sequenzen zeichenweise prüfen (`check_testset.py`) | 0 Abweichungen in CDR3α/β, Epitop, HLA | ✅ V-Domänen-Trimmung ausgeschlossen |
| Interface-PAE (8 Å) gegen `ipSAE_d0dom` | 0.6371 gegen 0.6392 (pAUC McClish) | ❌ **die teure Metrik ist die schlechtere** |
| min-PAE nach Publikationsdefinition nachbauen | bestes Strukturfeature, 0 GPU | ✅ behalten |

Zwei Planungsannahmen fielen: das Testset ist **2 636 Records über alle acht
Epitope**, nicht ~330 über drei. Und der Public Leaderboard ist
**mengengleich mit unseren Trainingslabels** — er misst, wie gut wir unsere
eigenen Labels reproduzieren, und taugt nur als Formatprüfung.

**Die teuerste Lehre des Projekts fiel an diesem Tag.** Wir haben 12.7 GB
`confidences.json` plus `model.cif` gelesen, um die 8-Å-Interface-PAE zu
berechnen — eine Metrik, die unsere eigene Entscheidung E7 bereits verworfen
hatte. Alles, was das Endmodell braucht, stand in einer 14.7-MB-CSV. Daraus
die Regel: **vor jedem Clusterjob begründen, warum er nicht lokal läuft.**

### Phase 3 — die Metrik war falsch angenommen, 20.10. abends

Die Einreichung einer reinen Strukturvorhersage (D4) bekam Public Score
**0.807**. Nachgerechnet:

| Kandidat | Wert | passt |
|---|---|---|
| **Macro-AUROC, `ambiguous` verworfen** | **0.8079** | ✅ |
| Macro-AUROC, `ambiguous` = negativ | 0.7615 | nein |
| gepoolter AUROC | 0.7781 | nein |
| Macro-pAUC bis FPR 0.1, McClish | 0.6447 | nein |

**Die Metrik ist voller Macro-AUROC, nicht AUC₀.₁.** Damit wurde jede Zahl
vor diesem Zeitpunkt unvergleichbar, `neg_weight` verlor seine Begründung
(zurück auf 1.0), und die gesamte Normierungsdiskussion (K5) war
gegenstandslos.

Der Nebeneffekt war der beste Befund der Woche: mit der richtigen Metrik
gemessen erreicht **unsere 4-Ketten-Pipeline 0.808**, die
5-Ketten-Publikation berichtet **0.74**. Die vermeintliche Lücke war
vollständig die Metrik, nie die Pipeline — und E2 (kein B2M) damit
nachträglich entlastet.

### Phase 4 — Modellsuche, 22.–23.10.

| Versucht | Macro | Boden | Verdikt |
|---|---|---|---|
| `nndist` allein (Organisatoren) | 0.825 | 0.690 | Referenz |
| AF3 allein, bestes Einzelmass | 0.808 | 0.672 | — |
| eigene Sequenzdistanz `knn10_tcr` allein | 0.811 | 0.680 | ✅ ersetzt `nndist` |
| **V-Gen-Häufigkeit `freq_vpair` allein** | 0.805 | **0.724** | ✅ **neues Feature** |
| Dreierkombination (R2 / R4) | 0.864 | 0.767 | ✅ bester Stand dieser Phase |
| *geschachtelt gewertet* | *0.853* | — | der ehrliche Wert |
| Gradient Boosting, alle Features | 0.827 | 0.740 | ❌ |
| Random Forest, alle Features | 0.851 | 0.763 | ❌ |
| AF3 über Sequenznachbarn geglättet | 0.837 | 0.707 | ❌ |

`freq_vpair` ist der einzige echte Featuregewinn des Projekts: labelfrei, nur
aus `test.csv`, in **5 von 5** geschachtelten Durchläufen gewählt. Die
Zirkularitätsprüfung ist bestanden (ρ zu `vdjdb_score` −0.04, Plattenvarianz
niedriger als bei `nndist`, Positivrate steigt monoton über die
Gruppengrösse statt in einer Stufe).

**Zwei Prüfungen, die die Pipeline selbst absicherten:** ein Permutationstest
(300 Durchläufe, Labels je Epitop gemischt) ergibt 0.500 ± 0.016 bei Maximum
0.545 — die Pipeline erzeugt kein Signal aus Nichts. Und in **allen zehn**
Leave-two-epitopes-out-Teilmengen gewinnt die neue Kombination.

### Phase 5 — Rahmenwechsel und die Gegenintuition, 23.10.

Die selbst gesetzten Regeln (Drei-Feature-Deckel, Auswahlregeln, `nndist`)
wurden aufgehoben. Es blieb: Struktur bleibt der Kern, auf dem Cluster nichts
ohne Rücksprache. Die naheliegende Erwartung war, dass mehr Freiheit mehr
Leistung bringt.

| Strategie | scheinbar | **ehrlich** | Optimismus |
|---|---|---|---|
| **Keine Auswahl, alle Features, L2** | 0.862 | **0.861** | **+0.001** |
| Deckel auf 3 Features | 0.864 | 0.853 | +0.011 |
| Freie gierige Vorwärtsauswahl | 0.871 | 0.842 | +0.029 |

**Die beste Nutzung der Freiheit war, nicht auszuwählen.** Je freier die
Suche, desto besser sieht sie aus und desto schlechter ist sie. Die freie
Auswahl ist zusätzlich instabil: je nach gehaltenem Epitop wählt sie vier bis
acht völlig verschiedene Features.

### Phase 6 — alles ins Repo, und zwei stille Fehler, 23.10.

Die Messungen der Phasen 4 und 5 liefen in Wegwerfskripten. Beim Portieren
nach `scripts/` kamen zwei Fehler derselben Klasse ans Licht — beide
lieferten **stilles `nan` statt einer Fehlermeldung**:

1. `cdr_metric_mean_chain` wurde mit `float()` gelesen, ist aber ein Dict →
   die Spalte war in **jeder** bisher erzeugten Score-Datei leer.
2. `ast.literal_eval` scheitert an barem `nan` und liefert dann gar nichts.

Gegenmassnahme: ein Wächter in `loeo_model.py`, der vollständig leere
Featurespalten laut meldet, und `tests/test_feature_direction.py`, der die
**Richtung jedes Features** festhält — Anlass war ein falsches Vorzeichen,
das 0.11 AUROC kostete, ohne dass etwas aufgefallen wäre.

### Phase 7 — echtes tcrdist3 und voller Datenstand, 23.10.

| Versucht | Ergebnis | Verdikt |
|---|---|---|
| echtes tcrdist3 statt unserer BLOSUM-Näherung | 0.812 gegen 0.811 | ❌ **ununterscheidbar** |
| drei tcrdist3-Features ins Vollmodell | 0.8606 gegen 0.8599 | ❌ nichts |
| `allresults_merged_expanded.csv` statt Positionsmatrizen | 27 Features, 0 Fehlwerte | ✅ **ganze Fehlerklasse entfällt** |
| Datenstand auf 2 645 Records | Abdeckung 2 636 / 2 636, privat 602 / 602 | ✅ Sequenz-Fallback entfällt |
| 12 zusätzliche AF3-Konfidenzen | 0.8606 → 0.8614 | ❌ nichts |

Dass echtes tcrdist3 und unsere grobe Näherung gleich gut sind, ist einer der
berichtenswerten Negativbefunde: tcrdist3 gewichtet CDR1, CDR2 und CDR2.5
positionsabhängig, unsere Näherung nur die beiden CDR3-Schleifen plus eine
pauschale V-Gen-Strafe. Für diese Aufgabe macht das keinen Unterschied.

### Phase 8 — die Einreichung, 23.10.

| Modell | scheinbar | **ehrlich** | Boden |
|---|---|---|---|
| **Stacking (AF3-Teilmodell + Sequenz-Teilmodell)** | 0.864 | **0.864** | **0.787** |
| LR auf allen Features, keine Auswahl | 0.862 | 0.861 | 0.765 |
| Dreier-Rangmittel, Features gewählt | 0.865 | 0.841 | 0.766 |

Gewählt wurde das Stacking: bestes Macro **und** bester Boden, und es
verliert geschachtelt **nichts**, weil es nichts auswählt. Gegen die flache
Regression ist es statistisch dasselbe (+0.003, p = 0.61) — den Ausschlag
gaben der Boden, die Arbeitsteilung mit Johannes und die
Unempfindlichkeit gegen neue Features.

**Eingereicht: Public Score 0.870, Platz 13 von 42** (Median 0.849), bei
einer LOEO-Schätzung von 0.864. Der Public Score ist **kein unabhängiger
Beleg** — er läuft auf den Epitopen, deren Labels wir zum Trainieren benutzt
haben. Dass er nur 0.006 über der Schätzung liegt, spricht gegen starke
Überanpassung, mehr nicht.

### Phase 9 — Seed-Streuung, 26.10.

Letzte offene Idee auf der AF3-Seite: `max` über die Seeds wirft weg, **wie
stark** die drei Posen auseinanderliegen. 78 Streuungsspalten (std, range,
Variationskoeffizient) ans AF3-Teilmodell angehängt.

| Modell | Macro | Boden |
|---|---|---|
| AF3-Teilmodell (Referenz, 27) | 0.8095 | 0.680 |
| + alle Streuung (78) | 0.8076 | 0.688 |
| + nur `std` (26) | 0.8099 | 0.689 |
| geschachtelt (Auswahl nur auf 4 Epitopen) | 0.8105 | 0.686 |

**+0.0010, SE 0.0034, p = 0.78.** Nullmessung. Bemerkenswert bleibt die
Richtung: in **allen fünf** Epitopen liegt der rohe AUROC unter 0.5
(0.19–0.36), viel Streuung heisst also *eher nicht validierend*, und
`minpae_x__range` allein erreicht 0.733. Plausibel, aber redundant — die
Information steckt bereits in der besten Pose.

Die Längenproxy-Prüfung fiel gegen den Verdacht aus: die Streuung korreliert
mit der Komplexlänge (|ρ| Median 0.221), aber **schwächer als die
Basisfeatures** (0.345), die wir längst verwenden.

### Phase 10 — Eintragsplausibilitaet, 26.10.

Letzte Idee ohne Labor und ohne Struktur: verraet die Sequenz selbst einen
falschen Eintrag? Generierungswahrscheinlichkeit (OLGA), Kanonizitaet,
Kettenverwechslung und V-J-Plausibilitaet.

| Versucht | Ergebnis | Verdikt |
|---|---|---|
| Validierungsfall `<record-id:LLWNGPMAV>` | P_gen(alpha) = 0, `llr_a` = +23.1, **Rang 2 / 2 636** | ✅ erkannt, plus ein **unbekannter zweiter Fall** |
| jedes Feature einzeln als Ranker | 0.45–0.59 | ❌ am Zufall |
| als Ergaenzung des Sequenz-Teilmodells | 0.8323 → 0.8324, p = 0.98 | ❌ exakt nichts |
| Anreicherung der markierten Records | 0.192 gegen 0.511, **p = 0.001** | ❌ **Artefakt**, siehe unten |

**Der wichtigste Teil ist der zurueckgenommene Befund.** Die Anreicherung kam
daher, dass `TRAJ58*01` im OLGA-Default-Modell eine **leere
Keimbahnsequenz** hat — alle 27 TRAJ58-Records bekommen P_gen = 0, und zwar
als Werkzeugeigenschaft, nicht als Aussage ueber den Rezeptor. Nach
Ausschluss: p = 0.254. Einzelheiten in `docs/FEATUREWAHL.md`, Abschnitt 16.

---

## 3. Was funktioniert hat

Vollständig, in der Reihenfolge der Wirkung:

| Was | Gewinn | Status |
|---|---|---|
| **Struktur- und Sequenzspur verbinden** | **+0.053** gegen AF3 allein, p = 0.074 | der einzige Effekt über der Nachweisgrenze |
| **Nicht auswählen** (L2 auf allem statt Featuresuche) | +0.019 ehrlich gegen die freie Suche | spart den Auswahl-Optimismus, statt Leistung zu gewinnen |
| **`freq_vpair`** (V-Gen-Häufigkeit, labelfrei) | +0.0084 im Mittel, 5/5 gewählt | einziger echter Featuregewinn |
| **Eigene Sequenzdistanz statt `nndist`** | gleichwertig (0.811 / 0.825) | beseitigt ein Risiko, kostet nichts Messbares |
| **Auswahl über den Boden statt über das Mittel** (E17) | Boden 0.690 → 0.787 | Regelentscheidung, nicht gemessener Gewinn |
| **Die 14.7-MB-Tabelle statt 12.7 GB Koordinaten** | identische Leistung, 0 Cluster | Aufwandsgewinn |

---

## 4. Was nicht funktioniert hat

| Verworfen | Ergebnis | Grund |
|---|---|---|
| **Featuresuche auf der AF3-Seite** | 20 Features 0.808 = bestes Einzelfeature 0.808 (p = 0.92) | vollständig ausgereizt |
| **Blinde AF3-Konsense** (alle 19 / nur ipsae / handverlesen) | 0.855 / 0.857 / 0.856 | ununterscheidbar |
| **12 zusätzliche AF3-Konfidenzen** | 0.8606 → 0.8614 | nichts |
| **Seed-Streuung** (std, range, CV) | +0.001, p = 0.78 | redundant zur besten Pose |
| **Eintragsplausibilitaet** (OLGA-P_gen, Kanonizitaet, Kettenverwechslung) | +0.0000, p = 0.98 | rankt nicht; die eine Anreicherung war ein Modellartefakt |
| **Interface-PAE, 8-Å-Definition** | 0.786–0.808 | gleichwertig, braucht aber 12.7 GB |
| **Echtes tcrdist3 statt der Näherung** | 0.812 gegen 0.811 | ununterscheidbar |
| **Gradient Boosting / Random Forest** | 0.844 / 0.837 | verlieren klar, keine Extrapolation auf neue Epitope |
| **Freie Vorwärtsauswahl** | 0.871 scheinbar, **0.842 ehrlich** | Auswahl-Optimismus +0.029, instabil |
| **AF3 über Sequenznachbarn geglättet** | 0.837 | schadet deutlich |
| `knn3/knn5/nn1`, `cnt24`, `cnt_tcr_r120` | 0.73–0.80 | redundant, ρ = 0.82–0.94 |
| `freq_trav/trbv/traj/trbj` einzeln | 0.61–0.75 | schwächer als das V-Paar und redundant |
| `seed_pae_spread`, `n_iface_*`, `share_*`, `lendev_*` | 0.56–0.67 | zu schwach |
| **Pool, Platte, Well-Index** | Platte stark (χ² = 75.9) | **E18: nie Prädiktoren.** Übertragen nicht und widersprächen der Forschungsfrage |
| `vdjdb_score`, Record-Häufigkeit, `data_origin` | 0.485 / 0.499 / konstant | Leakage-Sonden; zwei davon strukturell leer |
| **Spezifitätsnormalisierung (C2/E13)** | nie gerechnet | die Publikation zeigt in S4C/S4D ausdrücklich **keine** Leistung auf unserer Aufgabe |
| **B2M-Ablation (Gate 3)** | gestrichen | vorregistrierte Schwelle, die die Statistik konstruktionsbedingt nicht erreichen konnte |

---

## 5. Zurückgenommene Befunde

Dokumentiert, damit sie nicht über ältere Notizen zurückkehren.

| Zwischenbefund | Warum er fiel |
|---|---|
| „575 Strukturen fehlen" | Fehlzählung; 2 642 / 2 642 waren vollständig |
| „Die Metrik ist AUC₀.₁" | Public Score 0.807 passt nur auf vollen Macro-AUROC |
| „Gate 1 bestanden, +0.131, 5/5" | lief gegen zwei konstante Spalten |
| „Rangmittel schlägt logistische Regression" | Konfundierung mit dem Featuresatz; bei festem Satz p = 0.75 |
| Bootstrap über Records als Signifikanzmass | falsche Ebene — die Einheit ist das Epitop, n = 5 |
| „`freq_vpair` trägt auf den privaten Epitopen schlechter" | genau invertiert; alle drei liegen im günstigen Bereich |
| „Unsere AF3-Featureauswahl war gelungen" | blinde Auswahl ist genauso gut |
| „608 ist das Testset" | 2 636 über acht Epitope; 9 Records entfernt, 3 hinzugekommen |
| „Unsere Interface-Definition wirft Signal weg" | die Lücke war die Metrik, nicht die Definition |
| „Unplausible Eintraege sind fuer nicht-validierend angereichert, p = 0.001" | `TRAJ58` hat im OLGA-Modell eine leere Keimbahnsequenz; nach Ausschluss p = 0.254 |

---

## 6. Eigene Fehler und was sie gekostet haben

Der Teil, der in der Arbeit am meisten wert ist, weil er wiederholbar ist.

| Fehler | Kosten | Gegenmassnahme |
|---|---|---|
| **Stilles `nan` statt Fehlermeldung** (dreimal: `pick_pair`, `cdr_metric_mean_chain`, `literal_eval`) | eine Spalte war in *jeder* Score-Datei leer, unbemerkt | Wächter für leere Spalten in `loeo_model.py` |
| **Falsche Vorzeichenrichtung eines Features** | −0.11 AUROC, ohne Fehlermeldung | `tests/test_feature_direction.py`, Richtung steht genau einmal |
| **12.7 GB gelesen für eine verworfene Metrik** | ein Clusterjob, der nie nötig war | Regel: vor jedem Job begründen, warum er nicht lokal läuft |
| **8 Kerne angefordert für ein single-threaded Skript** | Job passte nicht ins Backfill und wartete | mit 1 Kern sofort gestartet, in 10 min durch |
| **Vorregistrierte Schwelle auf einer Statistik, die sie nicht erreichen kann** (Gate 3) | ein geplantes Gate, 3.3 GPU-h | gestrichen, Begründung dokumentiert |
| **Zwischendatei statt Einreichungsdatei hochgeladen** | zwei abgelehnte Uploads | Dateinamen eindeutig halten |
| **CRLF statt LF in der Einreichung** | war nicht die Ursache, aber falsch | `make_submission.py` schreibt LF |
| **Werkzeugartefakt als Befund gelesen** (OLGA, leere Keimbahn) | haette es mit p = 0.001 fast in die Arbeit geschafft | `covered_*` als Gueltigkeitsmarke; Gegenprobe ist „woran haengt das", nicht „ist p klein" |

---

## 7. Das Muster, das sich durchzieht

Fünfmal unabhängig gemessen, immer dasselbe Ergebnis:

1. 20 AF3-Features = 1 AF3-Feature (p = 0.92)
2. Blinde gegen handverlesene AF3-Auswahl: 0.855 / 0.856
3. 12 zusätzliche AF3-Konfidenzen: +0.0008
4. Echtes tcrdist3 gegen grobe Näherung: +0.001
5. Seed-Streuung, 78 Spalten: +0.001

**Innerhalb einer Informationsquelle ist nichts mehr zu holen. Gewinn kommt
nur aus dem Verbinden verschiedener Quellen.** Das deckt sich mit der
Publikation (Figure S4B) und ist die inhaltliche Aussage der Arbeit — nicht
der Leaderboard-Platz.

Dazu die zweite, methodische Aussage: **Suchen kostet mehr, als es bringt.**
Der Auswahl-Optimismus (+0.011 bis +0.029) ist in dieser Aufgabe
grösser als jeder Gewinn, den eine Auswahl erzielen könnte.

**Formulierungsregel für die Arbeit:** „die Kombination erreicht den höchsten
Punktwert, der Vorsprung ist bei n = 5 nicht nachweisbar" — nicht „schlägt
die Baseline". Rund zwölf gepaarte Tests gerechnet, kleinstes p = 0.022,
Bonferroni-korrigiert 0.26. **Nach Korrektur bleibt kein signifikanter
Befund.**

---

## 7a. Drei Ideen vom 30.10. — geprüft, bevor gerechnet wurde

Festgehalten, damit keine davon ein zweites Mal aufgerollt wird.

### Kontaktchemie der Grenzfläche — umgesetzt

**Nicht** dasselbe wie die `aa_*`-Spalten aus `seq_features.py`: die mitteln
über die ganze CDR3-Schleife und kennen keine Koordinaten. Gefragt war,
welche Aminosäuren sich **wirklich berühren**, und das braucht die
`model.cif`. Fünf Features in `af3_geometry.py` ergänzt (`cc_hyd`,
`cc_charge`, `n_saltbridge`, `saltbridge_frac`, `frac_apolar_contacts`),
Richtungen vorab festgelegt, 14 Unit-Tests. Marginalkosten praktisch null,
weil die Distanzmatrix für `n_contacts_*` ohnehin gerechnet wird.

Abgrenzung, die in die Arbeit gehört: `ENTSCHEIDUNGEN.md` schliesst TCR-spezifische
Kontaktenergien aus, weil die bei IMMREP25 die AF3-Scores signifikant
verschlechtert haben. Hier wird **gezählt und gemittelt**, keine gelernte
Energiefunktion aufaddiert.

### Virale gegen tumorassoziierte Epitope — nicht umsetzbar

**[gemessen] 30.10., `test.csv`.** Alle acht Epitope sind
pathogen-abgeleitet: Influenza, SARS-CoV-2 (zwei), CMV, EBV, HCV, YFV.
**Kein einziges Tumorantigen.** Eine Spalte „viral" wäre konstant — derselbe
Fall wie `data_origin`, das für **2 636 von 2 636** Zeilen `vdjdb` lautet und
die Studien-Baseline aus A3 unausführbar macht. Dazu nur zwei HLA-Typen,
A2 für sechs und A1 für zwei Epitope.

Zwei verwertbare Reste:

- **Als Grenze der Aussage.** Unser Negative-Sampling-Befund gilt für virale
  Epitope mit funktionellen Screens. Bei Tumorantigenen sind Negative anders
  konstruiert und die Prävalenz anders. Gehört in die Limitationen.
- **Akut gegen persistent** (Influenza/YFV gegen CMV/EBV) wäre inhaltlich
  interessanter als viral/Krebs, ist aber bei n = 8 mit `freq_vpair` und der
  Clusterstruktur konfundiert. Als Erklärung für die Streuung zwischen
  Epitopen diskutabel, als Feature nicht. Unabhängig vom aufgehobenen E18
  bleibt das Argument: eine Arbeit über Negative Sampling als Confounder,
  die selbst einen Kohorteneffekt ausnutzt, widerlegt ihre eigene These.

### PMID-Zählung je Record — als Feature erledigt, als Prüfung offen

Die Mehrfach-Publikationsbestätigung ist laut VDJdb-2026-Paper mit OR 28.8
der stärkste bekannte Prädiktor und bei uns trotzdem unbrauchbar: Abdeckung
**0 % / 0 % / 2.1 %** auf den drei Zielepitopen, und die
Mehrfachrecord-Baseline liegt bei **0.502**, also exakt Zufall — es gibt in
diesem Pool praktisch keine Dubletten.

`vdjdb_score` zeigt dasselbe von der anderen Seite, **[gemessen] 30.10.**:

| Epitop | `vdjdb_score` |
|---|---|
| LLWNGPMAV, LTDEMIAQY, TTDPSFLGRY | **durchweg 0** |
| GILGFVFTL, YLQPRTFLL, CINGVCWTV, GLCTLVAML, NLVPMVATV | gemischt |

Auf zwei der drei privaten Epitope ist die Spalte informationsfrei; als
Ranker 0.5022.

**Was die Idee trotzdem einlöst:** der Join auf `reference.id` aus den
VDJdb-Releases ist der einzige Weg, die **Studien-Baseline aus A3**
überhaupt zu rechnen — und ohne die darf kein Gate als „gegen die
Studien-Baseline bestanden" gelten. Derselbe Dump liefert die
Antigenannotation, die die LTDEMIAQY-Zuordnung klärt. 0 GPU, lokal.

Zwei Warnungen dazu. **Harte Regel 4:** die Zirkularität ist hier besonders
scharf, weil die Publikationszahl von genau den Studien mitverursacht ist,
deren Einträge wir anzweifeln sollen — und Studienprovenienz rankt innerhalb
eines Epitops ohnehin nicht, weil jedes Epitop von einer Studie dominiert
wird (LTD 98 %, LLW 80 %). **Harte Regel 8:** ein automatisierter Join ist
ein Feature und erlaubt; einzelne PMIDs nachlesen und daraus entscheiden, ob
ein Record echt ist, ist Handlabeling und verboten. Die Grenze liegt
zwischen „Spalte joinen" und „Paper lesen".

Zu **IggyTop** ist nichts zu sagen — dessen Zweck ist offene Frage 10 an
der Betreuung und unbeantwortet. Ob dort PMIDs stehen, wissen wir nicht.

---

## 8. Was offen bleibt

| Offen | Stand |
|---|---|
| Gegen welche Referenzmenge rechnen die Organisatoren `nndist`? | blockiert nichts mehr, weil wir `nndist` nicht nutzen; für die Arbeit interessant |
| Studienprovenienz als Leakage-Prüfung | nicht prüfbar, `data_origin` ist konstant; harter Test wäre ein Join auf `reference.id` aus den VDJdb-Releases |
| Ist die Differenz 608 → 602 die a-spezifische Entfernung? | 9 entfernt, 3 hinzugekommen; Lesart passt, ist aber **[vermutet]** |
| Negative-Sampling-Experiment (F3) | der eigenständige Beitrag der Arbeit, noch nicht gerechnet |
| Private Leaderboard | entscheidet sich nach dem 02.11.; unsere Erwartung ist **0.853–0.864** |

---

## 9. Reproduktion

```bash
python3 -m unittest discover -s tests
python3 scripts/make_figures.py --docs docs --outdir docs/figures
python3 scripts/seed_streuung.py --expanded <clusterdata>/allresults_merged_expanded.csv \
    --metrics <clusterdata>/collected_af3metrics.csv \
    --records <clusterdata>/immrep26_nettcrfold.csv \
    --out docs/ergebnisse_streuung.csv
```

Alle Zahlen dieses Dokuments stehen in `docs/ergebnisse_*.csv` oder in
`docs/FEATUREWAHL.md`. Keine davon in die Arbeit übernehmen, ohne sie dort
zu finden.

---

## 10. Reproduktionsprüfung 30.10.2026 — die Einreichung ist bitgenau nachrechenbar

**[gemessen]** Die ganze Kette von den Cluster-Rohdaten bis zur
eingereichten Datei einmal neu gerechnet und gegen die Artefakte vom 23.10.
verglichen, Record für Record:

| Schritt | Ergebnis |
|---|---|
| `af3_confidence.py` aus `allresults_merged_expanded.csv` | 2 645 Records, **0 Spalten mit Abweichung** |
| `seq_features.py` (Johannes' Umbau vom 29.10.) | 2 636 Records, alle **25 alten Spalten bitgleich**, 34 neue dazu |
| `predict_stacking.py`, Featuresatz der Einreichung | `stacking`, `p_af3`, `p_seq` — **max \|Δ\| = 0** |
| `make_submission.py` → Einreichungsdatei | 2 636 IDs, **max \|Δ\| = 0**, 0 Records über 1e-6 |
| `minimax_stacking.py`, η = 0 | Macro **0.8645**, Boden **0.7897** — wie dokumentiert |

**Zwei Dinge, die das wert waren:**

1. **Johannes' Umbau von `seq_features.py` hat keine bestehende Zahl
   verändert.** Das war nicht selbstverständlich — er hat die
   Nachbarschaftsrechnung angefasst, um das Chemieraster zu ergänzen. Alle
   25 Altspalten kommen bitgleich wieder heraus.
2. **Die Einreichung hängt an keinem verlorenen Zwischenstand.** Sie lässt
   sich aus `allresults_merged_expanded.csv`, `test.csv` und
   `immrep26_nettcrfold.csv` vollständig neu erzeugen.

### Dabei gefunden: eine Namensfalle, die drei Records betraf

`sync_cluster_data.sh` lädt `allresults_merged.csv` (2 645 Records, aktuell)
herunter und benennt sie **lokal** in `collected_af3metrics.csv` um, damit
alte Aufrufe gültig bleiben. Auf dem Cluster heisst so aber die
**Originaltabelle vom 9. Oktober mit 2 642 Records**. Derselbe Dateiname
bedeutet lokal die neue und auf dem Cluster die alte Tabelle.

`jobs/geometry.sbatch` zeigte auf die Clusterdatei und wählte deshalb für
genau drei Records den Seed nach einer anderen Regel — `seed-1` statt des
nach `minpae_paper` besten. Es sind die drei am 20.10. nachgefalteten
Komplexe, **alle LLWNGPMAV** (die drei Record-IDs stehen nicht in der
öffentlichen Fassung).
Unangenehm, weil LLWNGPMAV ein privates Epitop ist und das mit der
stärksten AF3-Spur.

Behoben: der Job liest jetzt `allresults_merged.csv` direkt, und
`af3_geometry.py` markiert einen Rückfall als `seed_fallback=1` und meldet
ihn namentlich, statt still auszuweichen. Gegenprobe im Log:
`Seedwahl aus ...: 2645 Records` und 0 Records mit `seed_fallback=1`.

**Die Einreichung ist davon nicht betroffen** — sie nutzt keine Geometrie.

---

## 11. Geometrie und Kontaktchemie, 30.10.2026 — neue Information, aber keine nützliche

**[gemessen]** `scripts/af3_geometry.py` auf dem Cluster (2 644 / 2 645
Records, 28 min), ausgewertet mit `geometry_report.py`.
Zahlen: `docs/ergebnisse_geometrie{,_korrelation,_einzeln}.csv`. Die Figur
dazu steht nicht in der öffentlichen Fassung — eines ihrer Panels zeigt
einen Punkt je Record samt Label.

Die Frage war nicht „rankt Geometrie gut?", sondern **„sagt sie etwas, das
die Konfidenz nicht sagt?"** — Kriterium vor dem Lauf festgelegt:
|Spearman| zu `minpae_paper` unter 0.3, plus Jaccard im obersten Zehntel.

### Das Kriterium ist bestanden

**20 von 26 Features liegen unter |ρ| = 0.3**, Median |ρ| = 0.190, Maximum
0.394 (`pep_burial_frac`). Der Jaccard im obersten Zehntel liegt im Median
bei **0.072** gegen etwa 0.05 bei Zufall — am bewertungsrelevanten Ende sind
die beiden Spuren also fast disjunkt. Geometrie ist **keine Umschreibung der
Konfidenz.**

### Und trägt trotzdem nichts

| Modell | Macro | Boden |
|---|---|---|
| `minpae_paper` allein (Referenz) | **0.8079** | 0.697 |
| Geometrie allein, alle 26 | 0.7186 | 0.611 |
| **Geometrie allein, nur \|ρ\| < 0.3** | **0.6202** | 0.448 |
| `minpae_paper` + Geometrie | 0.8138 | 0.688 |
| AF3-Teilmodell (27 Features) | 0.8095 | 0.680 |
| AF3-Teilmodell + Geometrie | 0.8195 | 0.683 |

Oben auf die Konfidenz: **+0.0059, SE 0.0166, besser in 2 von 5 Epitopen,
Wilcoxon p = 1.000.** Gegen das volle AF3-Teilmodell +0.0100, SE 0.0071,
4 von 5 — immer noch ein Drittel der Nachweisgrenze von 0.03.

**Der eigentliche Befund steckt in der Spannung zwischen den beiden
Abschnitten:** die Features, die am besten ranken, sind genau die, die am
stärksten mit der Konfidenz korrelieren — `n_contacts_tcr_pep` (0.7221,
ρ = −0.362) und `pep_burial_frac` (0.7197, ρ = −0.394). Die Teilmenge, die
das Unabhängigkeitskriterium besteht, rankt mit **0.6202** und fällt bei
GILGFVFTL auf **0.448**, also unter Zufall. Was neu ist, ist schwach; was
stark ist, ist nicht neu.

Das ist dieselbe Aussage wie Figure S4B der Publikation und wie unser
eigener Befund aus `FEATUREWAHL.md` Abschnitt 9, nur von der anderen Seite:
**an der AF3-Ausgabe ist über die Konfidenz hinaus nichts zu holen** — auch
nicht aus den Koordinaten, die bisher ungenutzt waren.

### Die Kontaktchemie im Einzelnen — der Negativbefund zu Idee 1

| Feature | Macro-AUROC allein | \|ρ\| zur Konfidenz |
|---|---|---|
| `cc_charge` | 0.5897 | 0.043 |
| `n_saltbridge` | 0.5886 | 0.028 |
| `saltbridge_frac` | 0.5561 | 0.093 |
| `cc_hyd` | **0.4978** | 0.201 |
| `frac_apolar_contacts` | **0.4148** | 0.204 |

Alle fünf sind maximal unabhängig von der Konfidenz — `n_saltbridge` mit
ρ = 0.028 ist das unabhängigste Feature des ganzen Satzes. Und keines
trennt: der beste liegt bei 0.590, zwei liegen **unter Zufall**.

**Zwei Richtungen waren falsch vorregistriert**, und das wird hier so
berichtet statt gedreht: `frac_apolar_contacts` erreicht 0.4148, gedreht
wären es 0.5852, und `cc_hyd` 0.4978 gegen 0.5022. Das Vorzeichen nach
Sichtung zu drehen und 0.585 zu berichten wäre genau die Freiheit, gegen die
die Vorregistrierung schützt. **Als Befund gilt 0.4148.** Inhaltlich heisst
es: eine apolarere CDR3-Peptid-Grenzfläche geht eher mit
*nicht*-validierenden Einträgen einher — plausibel als unspezifische
hydrophobe Packung, aber bei n = 5 Epitopen nicht belastbar und **[vermutet]**.

Dasselbe gilt für `pen_atoms_a` (0.4702) und `pen_atoms_b` (0.4845).

### Verdikt

Die Geometriespur ist **gerechnet, dokumentiert und verworfen**. Sie geht
nicht in die Einreichung. Was bleibt, ist für die Arbeit brauchbar: ein
vorab festgelegtes Kriterium, das eine ganze Featurefamilie aus derselben
Datenquelle begründet ausschliesst — und zwar nicht, weil sie redundant
wäre, sondern weil ihr unabhängiger Teil kein Signal trägt. Das ist eine
schärfere Aussage als „weitere Konfidenzmasse helfen nicht".

Kosten: 0 GPU, drei CPU-Läufe à 28 min. Der Rechenweg ist in
`jobs/geometry.sbatch` festgehalten, einschliesslich der zwei Fehler, die
dabei gefunden wurden (Namensfalle und Seed-Gleichstand, Abschnitt 10).

---

## 12. IggyTop, 30.10.2026 — sah zehn Minuten lang gut aus, überträgt nicht

**[gemessen]**, `scripts/iggytop_coverage.py` und `scripts/iggytop_quellen.py`,
Release **gepinnt auf `data-2026.09.28.152145`**.

IggyTop ist eine harmonisierte Datenbank von TCR-Epitop-Paarungen aus neun
Quellen: VDJdb, IEDB, TRAIT, CEDAR, BATCAVE, ITRAP, McPAS-TCR, TCR3d,
NeoTCR. Damit ist die Frage „wie viele Datenbanken bestätigen diese Bindung"
erstmals rechenbar — die VDJdb-interne Variante war an 0 % / 0 % / 2.1 %
Abdeckung gescheitert. **Die Kopie der Betreuung brauchen wir nicht**, die Releases
sind öffentlich; zwei weitere Projektverzeichnisse (`<PROJEKT-FREMD>`) sind
für uns ohnehin gesperrt.

### Die Abdeckung ist hervorragend

| | public (2 034) | privat (602) |
|---|---|---|
| gepaart in IggyTop gefunden | 100.0 % | 99.8 % |
| davon **ausserhalb** von VDJdb | 96.1 % | **99.8 %** |
| mehr als eine PMID | 31.2 % | 21.3 % |

Das vorab gesetzte Abbruchkriterium (unter 10 % → verwerfen) ist also um
den Faktor zehn übertroffen.

### Und das Feature rankt — auf den Kalibrierungsepitopen

| Feature | Macro | Boden | GIL | GLC | NLV | TTD | YLQ |
|---|---|---|---|---|---|---|---|
| **`n_quellen_ausser_vdjdb`** | **0.678** | 0.598 | 0.672 | 0.598 | 0.737 | 0.609 | 0.774 |
| `n_pmids` | 0.566 | 0.466 | 0.653 | 0.573 | 0.551 | 0.585 | 0.466 |
| `n_quellen_paar` | 0.557 | 0.481 | 0.481 | 0.484 | 0.552 | 0.585 | 0.680 |

0.678 ist deutlich über Zufall und nicht weit unter unseren
Strukturfeatures. **Die Leakage-Prüfung nach harter Regel 4 ist bestanden:**
keine einzelne Quelle trägt das Signal, die beste allein ist CEDAR mit
0.541, die übrigen liegen zwischen 0.482 und 0.522. Die 0.678 entstehen erst
aus der Anzahl — ein Ensemble schwacher Indizien. Und es ist nicht bloss
Publikationshäufigkeit, sonst läge `n_pmids` gleichauf statt bei 0.566.

### Es überträgt trotzdem nicht — und der Grund ist strukturell

**Auf den drei privaten Epitopen ist das Feature praktisch konstant:**

| Epitop | n | Mittel | **SD** | häufigster Wert |
|---|---|---|---|---|
| **LTDEMIAQY** | 130 | 2.02 | **0.15** | 98 % tragen 2 |
| **LLWNGPMAV** | 229 | 3.15 | **0.36** | 85 % tragen 3 |
| **CINGVCWTV** | 243 | 1.32 | 0.77 | 85 % tragen 1 |
| GILGFVFTL | 670 | 4.41 | 1.22 | breit |
| NLVPMVATV | 366 | 2.71 | 1.72 | breit |
| GLCTLVAML | 192 | 3.97 | 1.33 | breit |

Ein Feature mit SD 0.15 kann 130 Records nicht ranken. Deshalb wurde die
Kombination mit dem Einreichungsmodell **gar nicht erst gerechnet**: was auf
den Zielepitopen konstant ist, kann dort nichts beitragen, unabhängig davon,
wie viel es auf den Kalibrierungsepitopen bringt.

**Die Erklärung ist dieselbe wie bei der Studienprovenienz, nur mit anderer
Datenquelle.** Die Records eines Epitops wurden als Charge kuratiert — alle
LLW-Einträge stammen aus denselben ein bis zwei Studien und tauchen deshalb
in derselben Menge von Datenbanken auf. Das Feature misst **welche
Datenbanken dieses Epitop abdecken**, nicht ob dieser TCR echt ist. Es ist
eine Eigenschaft des Epitops, die sich als Record-Feature tarnt.

Dass es auf GIL, NLV und GLC trotzdem rankt, heisst nur, dass dort zufällig
Streuung innerhalb des Epitops existiert. Dieselbe Falle hatten wir bei
`data_origin` (konstant) und bei der Studien-Baseline (LTD 98 %, LLW 80 %
von einer Studie) — hier ist sie mit einer unabhängigen Quelle bestätigt.

### Verdikt

**Nicht in der Einreichung.** Für die Arbeit ist es der bisher sauberste
Beleg für ein Muster, das sonst nur behauptet wird: ein Feature kann auf
Kalibrierungsdaten messbar tragen und auf den Zielepitopen
konstruktionsbedingt wertlos sein — und zwar nicht wegen Overfitting,
sondern weil die Kuratierung epitopweise erfolgt ist. Das gehört direkt zur
Forschungsfrage über Negative Sampling als Confounder.

Kosten: 0 GPU, ein 17-MB-Download, etwa 40 Minuten.

---

## 13. Debrief-Nachbau, 26.11.2026 — der Hebel war die Referenzmenge

Sechs Verfahren aus dem Debrief-Meeting der 11 Teams nachgebaut. Die
vollständige Auswertung steht nicht in der öffentlichen Fassung, weil sie
private Kennzahlen fremder Teams enthält; hier nur, was in dieses Dokument
gehört und ohne diese Zahlen auskommt.

**Was getragen hat.** Die Nachbarschaftsdichte eines Records, gerechnet gegen
das **volle VDJdb-Repertoire seines Epitops** statt gegen die Testrecords.
Pro Epitop sind das 254 bis 23 829 gepaarte Klone statt 130 bis 670 — Faktor
1 bis 104. Ein einzelnes labelfreies Feature daraus (`lso_dens5`) erreicht
Macro 0.8605 bei Boden 0.7927, also so viel wie das gesamte
55-Feature-Einreichungsmodell, ohne jede Strukturvorhersage. In den
bestehenden Sequenzblock eingespeist: **0.8643 / 0.789 → 0.8774 / 0.8097,
5 von 5 Epitopen besser, p = 0.0625.**

Das ist der erste Kandidat dieses Projekts, der Macro **und** Boden
gleichzeitig hebt. K12 (`freq_vpair`), die Geometrie, die Kontaktchemie und
IggyTop haben alle den Boden gekostet.

**Was nicht getragen hat**, jeweils sauber nachgebaut und in der Fusion
wirkungslos oder schädlich: OLGA-kalibrierte tcrdist3-Dichte (allein 0.836),
SCEPTR im Testset (0.840), TEMPO-artiges Profilmodell (0.810), externe
Evidenz aus dem VDJdb-Dump (0.767), biologische Einheit Studie/Donor
(+0.003 Macro, Boden −0.032), Seed-Mittel statt Seed-Maximum (0.859 gegen
0.864). Der Debrief-Befund „Z-Score-Mittelung schlägt Rang-Mittelung um
+0.009" reproduziert sich bei uns nicht: 0.8642 gegen 0.8643.

### Zwei Lehrstücke, und beide sind alte Bekannte

**Erstens, dasselbe Muster wie in Abschnitt 7.** Die erste Durchmusterung —
fünf Fusionsvarianten über die Pfade A, B, D, F und Gewichtungen, ohne die
erweiterte Referenzmenge — ergab unkorrigiert einen Bestwert von 0.8708 und
**geschachtelt 0.8634**, also *unter* dem Bestand. Ohne geschachtelte
Wertung hätten wir +0.0065 berichtet, die keine sind. Mit der
Repertoire-Dichte liegt die geschachtelte Wertung bei 0.8743, also echt
über dem Bestand.

**Zweitens, der Fehler lag in der Frage, nicht in der Ausführung** — wie bei
K7, wo 12.7 GB gelesen wurden für eine Metrik, die E7 schon verworfen hatte.
Sechs Wochen Arbeit an Metriken, Seeds, Interface-Definitionen, Geometrie und
Kontaktchemie fanden alle innerhalb von 2 636 Records statt. Dass die
Referenzmenge des Nachbarschaftsmasses selbst der Engpass sein könnte, hat
niemand gefragt. Der Debrief hat die Antwort nicht als Methode genannt,
sondern beiläufig als Tabelle der verfügbaren TCRs je Epitop.

### Was dabei unabhängig bestätigt wurde

- **Die Alpha-Kette ist diskriminativer als die Beta-Kette** — der zentrale
  Befund des Debriefs, bei uns mit zwei unabhängigen Verfahren reproduziert:
  TEMPO-Profil 0.790 gegen 0.739, OLGA-Kontrast 0.806 gegen 0.748. Die
  Erklärung über Doppel-Alpha-Expression bleibt eine Hypothese.
- **Die Leave-one-reference-out-Kontrolle entscheidet nichts gegen uns.**
  Nachbarn aus der eigenen Publikation auszuschliessen kostet 0.003 Macro und
  **gewinnt 0.031 Boden**. Die Dichte ist kein Studienartefakt.
- **Die Zielmarken des Debriefs sind privat, unsere Zahlen public.** Auf der
  vergleichbaren Skala lagen wir mit 0.870 nie schlechter als das Feld und
  landeten im oberen Mittelfeld. Die Zahlen der anderen Teams stammen aus
  einem geschlossenen Debrief und stehen deshalb nicht in der öffentlichen
  Fassung.

Kosten: 0 GPU, ein 162-MB-Download, etwa drei Stunden.
