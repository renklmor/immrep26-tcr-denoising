# Kaggle IMMREP26 — Regeln, Daten, und was sie am Plan ändern

Stand 20.10.2026. Quellen: Wettbewerbsregeln und Dataset Description auf
Kaggle (`kaggle.com/competitions/immrep26`), plus eigene Prüfung von
`tcrdist_predictions.csv` im Projektordner.

Bei Widerspruch zu `ENTSCHEIDUNGEN.md` oder dem Strategiepapier gilt diese Datei —
sie ist die erste Quelle, die den tatsächlichen Wettbewerb beschreibt und
nicht unsere Annahmen darüber.

---

## 1. Das Testset

**2 636 TCRs über acht Epitope**, nicht über drei. Das ist die grösste
Abweichung von unserer Planung: wir haben mit einem Testset von ~450–630
Records gerechnet, das nur die drei zurückgehaltenen Epitope enthält.
Stattdessen enthält es alle acht und teilt sie in zwei Leaderboards.

| Leaderboard | Epitop | HLA | Records |
|---|---|---|---|
| **public** | GILGFVFTL | A\*02:01 | 670 |
| **public** | YLQPRTFLL | A\*02:01 | 419 |
| **public** | TTDPSFLGRY | A\*01:01 | 387 |
| **public** | NLVPMVATV | A\*02:01 | 366 |
| **public** | GLCTLVAML | A\*02:01 | 192 |
| | | **Summe public** | **2 034** |
| **private** | CINGVCWTV | A\*02:01 | 243 |
| **private** | LLWNGPMAV | A\*02:01 | 229 |
| **private** | LTDEMIAQY | A\*01:01 | 130 |
| | | **Summe private** | **602** |

Die Organisatoren schreiben zum Public-Teil ausdrücklich: *"These labels are
in the public domain, and can be obtained through the publication."*

Die Zahlen sind an `tcrdist_predictions.csv` verifiziert und stimmen exakt
mit der Dataset Description überein.

## 2. Dateien und Format

| Datei | Inhalt | im Projektordner? |
|---|---|---|
| `test.csv` | 2 636 TCRs, 21 Spalten | **ja, 20.10.** |
| `tcrdist_predictions.csv` | Beispiel-Einreichung, 2 636 Zeilen | ja, 20.10. |

Fundort: `<daten>/` und auf dem Cluster unter
`<ARBEIT>/data/`. **Nicht im Repo** — `.gitignore` schliesst `*.csv`
aus (harte Regel 6), und das ist so gewollt.

`tcrdist_predictions.csv` hat die Spalten `tcr_id, epitope_aa, hla_long,
nndist, prediction`. Die Baseline der Organisatoren ist also tcrdist-Distanz
zum nächsten Nachbarn, als `prediction = -nndist` (negiert, weil kleine
Distanz = wahrscheinlicher positiv). Das ist genau unsere geplante
B-Variante als Sekundärsignal — sie ist damit als Baseline gesetzt und
taugt nicht mehr als Differenzierungsmerkmal.

**Spalten in `test.csv`** (laut Dataset Description):

- `tcr_id` — eindeutig, eine Zeile je TCR. ~~**Zeilenreihenfolge und
  `tcr_id` müssen in der Einreichung erhalten bleiben.**~~ —
  **korrigiert 20.10., siehe unten.**
- `clonotype_aa_screened` — das gepaarte αβ-Klonotyp genau wie synthetisiert
  und gescreent, Format `TRAV*allel_CDR3α_TRAJ*allel|TRBV*allel_CDR3β_TRBJ*allel`
- `cdr3_alpha_aa`, `cdr3_beta_aa`
- `TRAV_vdjdb`, `TRAJ_vdjdb`, `TRBV_vdjdb`, `TRBJ_vdjdb`, `TRBD_vdjdb`
- `TRAV_IMGT`, `TRAJ_IMGT`, `TRBV_IMGT`, `TRBD_IMGT`, `TRBJ_IMGT`
- `epitope_aa`, `hla_short`, `hla_long`
- `data_origin` — `vdjdb` für alle Zeilen
- `vdjdb_score` — der originale VDJdb-Confidence-Score (0–3)
- `full_seq_alpha_aa`, `full_seq_beta_aa` — die vollen V-Domänen-Sequenzen

**Einreichungsformat:** nur `tcr_id, prediction`. Unbeschränkte numerische
Werte, höher = wahrscheinlicher validierend, **nur die Reihenfolge zählt** —
gemeint ist die Rangfolge der Werte, nicht die der Zeilen.

### Die Zeilenreihenfolge muss *nicht* erhalten bleiben

**[gemessen] 20.10.2026**, nachdem `test.csv` vorlag. Die beiden Dateien
enthalten **dieselbe Menge** von 2 636 `tcr_id`, aber in **verschiedener
Reihenfolge**:

| Datei | Ordnung |
|---|---|
| `test.csv` | **2 034 public, dann 602 private** — exakt an Zeile 2 034 getrennt, kein public-Record danach. Innerhalb beider Hälften sind die Epitope **verschachtelt** (1 952 zusammenhängende Blöcke), und auch nicht nach Pool/Platte/Well sortiert |
| `tcrdist_predictions.csv` | alphabetisch nach Epitop, **acht zusammenhängende Blöcke** |

**Die Beispiel-Einreichung der Organisatoren hält die Reihenfolge von
`test.csv` also selbst nicht ein.** Damit kann „Zeilenreihenfolge erhalten"
nicht gemeint sein; Kaggle joint über die ID-Spalte. Für `make_submission.py`
heisst das: über `tcr_id` joinen und auf Vollständigkeit prüfen, nicht auf
Position. **Vor der ersten echten Einreichung mit einer Trivialvorhersage
verifizieren** (D4) — das ist genau der Zweck von D4.

Ein Nebenbefund, der dazugehört: die Zeilennummer in `test.csv` verrät den
Leaderboard-Split perfekt (Zeile < 2 034 → public). Neue Information ist das
nicht, weil das Epitop ihn ohnehin verrät, aber es bestätigt, dass die
Gruppierung Absicht ist.

## 3. Wie die Labels entstanden sind

TCRs wurden mit der T-RAP-Plattform assembliert und in einem gepoolten
genetischen Reaktivitätsscreen bewertet (Moravec et al., Nat. Biotech. 2024):
TCR-Pool in TCR-null CD8+ Jurkat-Zellen, Bibliothekszusammensetzung per
UMI-basiertem ONT-Full-Length-Sequencing bestätigt, Kokultur mit Zielzellen
die Epitop plus HLA exprimieren, Isolierung aktivierter T-Zellen, Zählung
sequenzperfekter TCRs.

Orthogonale Absicherung der Labels:

| Vergleich | Konkordanz |
|---|---|
| Gepoolter Funktionsscreen vs. gepoolter pMHC-Bindungsscreen (YLQ, GLC) | 93 % |
| Gepooltes Screening vs. arrayed Einzelkokultur (77 TCRs, CD69) | 96.1 % |
| CD69 auf Jurkat vs. CD137 auf primären CD8+ (49 TCRs) | 100 % |
| Falsch-Negativ-Rate des gepoolten Screens (arrayed als Ground Truth) | 3.9 % |
| Falsch-Positive | keine |

Drei Dinge daraus:

1. **`ambiguous` wird bei jeder Performance-Berechnung ignoriert.** Damit ist
   D3 aus `VORGEHEN.md` beantwortet — wir müssen die Klasse nicht modellieren,
   nur aus Training und Auswertung heraushalten.
2. **A-spezifisch angereicherte TCRs wurden entfernt** — TCRs, die in jedem
   Screen angereichert waren, möglicherweise alloreaktiv. Das steht nicht im
   Paper. **Präzisiert 30.10.:** es ist **kein** einfacher Abzug vom
   Clusterstand. [gemessen] sind **9 Records entfernt und 3 hinzugekommen**,
   die Clustermenge war also keine Obermenge des Testsets. Die 9 verteilen
   sich auf CIN 1, LLW 5, LTD 3 und sind alle ungelabelt, was zur Lesart
   „a-spezifisch entfernt" passt, sie aber nicht belegt — Status
   **[vermutet]**, bei der Betreuung zu bestätigen (offene Frage 3).
3. Alle Records eines Pools wurden **unter identischen Bedingungen** bewertet.
   Das ist die gute Nachricht für die Label-Qualität — und die Grundlage für
   den Batch-Befund in Abschnitt 5.

## 4. Regeln — was für uns zählt

**Wettbewerbsspezifisch:**

- **Jedes Trainingsdataset ist erlaubt.**
- **"Test dataset hacks" sind ausdrücklich erwünscht:** *"We encourage you to
  use whatever hacks you see fit."* Die Organisatoren haben bewusst **nicht**
  de-biased, weil der Grossteil der Daten in VDJdb öffentlich ist und Teile
  des Testsets in Messemaker & Kwee et al. 2026 publiziert sind.
- Für Methoden, die ins Manuskript kommen, wird **Offenlegung der
  verwendeten Trainingsdaten verlangt.**
- **E-Mail-Adresse ist optional — ohne sie fällt man aus der Publikation.**
  Wir wollen in die Publikation, also E-Mail angeben. Sie wird nicht geteilt.
- **Teamname soll Modell oder Forschungsgruppe benennen.** Mehrere Teamnamen
  für mehrere Modelle sind explizit erwünscht. Das `submission details`-Feld
  soll so ausführlich wie möglich gefüllt werden.
- Die Organisatoren gruppieren Einreichungen zu "Methoden" und behalten sich
  vor, zwei unabhängige Einreichungen als dieselbe Methode zu werten.

**Aus den Kaggle Foundational Rules** (haben bei Konflikt Vorrang):

- Ein Kaggle-Account pro Person, mindestens 18 Jahre. Team: jedes Mitglied
  mit eigenem Account, vorher individuell registrieren.
- **Kein privates Code- oder Datensharing ausserhalb des Teams.** Öffentliches
  Teilen nur im Kaggle-Forum oder in Kaggle-Notebooks, und dann unter einer
  OSI-Lizenz, die kommerzielle Nutzung nicht einschränkt.
- Open-Source-Code im Modell muss OSI-lizenziert sein, ohne Einschränkung
  kommerzieller Nutzung.
- **Regel 4b: keine Einreichung auf Basis von Handlabeling oder menschlicher
  Vorhersage der Test-Records.**
- Die **Private Leaderboard** entscheidet. Bei Gleichstand gewinnt die früher
  eingereichte Einreichung.

### Die Spannung zwischen "hacks erlaubt" und Regel 4b

Beides gilt gleichzeitig, und die Foundational Rules haben Vorrang. Unsere
Lesart, die wir mit der Betreuung abgleichen sollten:

- Die publizierten Public-Labels **als Trainingsdaten** zu verwenden ist
  gedeckt — "any dataset for model training", und die Organisatoren verweisen
  selbst auf die Publikation als Quelle.
- Sie **als Vorhersage für den Public-Teil einzureichen** wäre kein
  Handlabeling im Sinne von 4b, aber sinnlos: der Public Score entscheidet
  nichts, und es verfälscht unsere eigene Rückmeldung.
- Strukturelle Artefakte des Testsets auszunutzen (Abschnitt 5) ist
  ausdrücklich erlaubt — aber **in der Arbeit und im `submission details`-Feld
  offenzulegen**, so wie IMMREP25 Clustering getrennt bewertet hat.

## 5. Eigene Artefaktprüfung (D2, erster Durchgang)

Durchgeführt auf `tcrdist_predictions.csv`, also ohne `test.csv`.

**Keine Duplikate.** 2 636 eindeutige `tcr_id`, keine Dubletten.

**Dateireihenfolge ist alphabetisch nach Epitop**, in acht zusammenhängenden
Blöcken. Kein Informationsgehalt, aber die Reihenfolge ist in der Einreichung
zu erhalten.

**`tcr_id` ist strukturiert:** `pool_platte_well_wellindex_epitop`, zum
Beispiel `<record-id:CINGVCWTV>`. 192 Wells je Platte (A1–H24), `wellindex`
0–191 redundant zum Well. **Das ist Metadaten über das Screening-Layout, die
wir sonst nicht hätten.**

### Befund 1 — alle drei privaten Epitope liegen in Pool 2

| Pool | Epitope | Records |
|---|---|---|
| 1 | GILGFVFTL 670, YLQPRTFLL 419, TTDPSFLGRY 387, NLVPMVATV 171 | 1 647 |
| 2 | CINGVCWTV 243, LLWNGPMAV 229, GLCTLVAML 192, NLVPMVATV 195, LTDEMIAQY 130 | 989 |

Das wirft die geplante Analogon-Zuordnung an einer Stelle um. Wir wollten
LTDEMIAQY auf TTDPSFLGRY kalibrieren — gleiche HLA, gleiches Virus, gleiche
Grösse. Aber TTD liegt in Pool 1 und LTD in Pool 2. Die einzigen
Public-Epitope in Pool 2 sind GLCTLVAML (192) und der NLV-Teil (195).

Wenn es einen Pool-Effekt gibt, ist jede Kalibrierung auf Pool-1-Epitopen
für die privaten Epitope konfundiert — und zwar systematisch, nicht als
Rauschen.

### Ergebnis 5a — der Pool-Effekt ist real, aber eine Lageverschiebung

**[gemessen] 20.10.2026**, NLVPMVATV, `ambiguous` ausgeschlossen, Scores aus
dem Lauf vom 18.10. (Seed-Aggregation `max`, wörtliche Asymmetriefassung).
Pool 1 = Platte `1_9`, Pool 2 = Platten `2_10`/`2_11`.

**(a) Validierender Anteil**

| | pos | neg | n | Anteil | 95 % |
|---|---|---|---|---|---|
| Pool 1 | 52 | 101 | 153 | **0.340** | 0.268–0.417 |
| Pool 2 | 39 | 125 | 164 | **0.238** | 0.178–0.307 |

Risikodifferenz **+0.102** [95 % +0.003 … +0.202], Odds Ratio 1.65,
Fisher exakt **p = 0.048**, Cohens h = +0.226.

**Die Teststärke reicht nicht.** Bei n = 153/164 ist mit 80 % Power und
α = .05 erst |h| ≥ 0.315 nachweisbar, also um p = 0.24 herum eine Differenz
von rund 0.145. Beobachtet sind 0.102. Der Test ist formal signifikant, liegt
aber am Rand, und das Konfidenzintervall schliesst die Null nur knapp aus.
**Ehrliche Lesart: ein Unterschied in der Grössenordnung 10 Prozentpunkte ist
plausibel, aber nicht belegt.**

**(b)/(c) Score- und Distanzverteilungen** — hier ist der Befund eindeutig:

| Grösse | Median Pool 1 | Median Pool 2 | HL-Shift | Cliffs d | p (MWU) |
|---|---|---|---|---|---|
| `pae_iface_alpha` | 4.523 | 5.507 | −1.250 | −0.223 | 0.0004 |
| `pae_iface_beta` | 3.505 | 5.367 | −1.314 | −0.256 | 0.0001 |
| `pae_iface_tcr` | 4.625 | 6.212 | −1.383 | −0.231 | 0.0002 |
| `ipsae_d0dom_alpha` | 0.645 | 0.493 | +0.093 | +0.209 | 0.0005 |
| `ipsae_d0dom_beta` | 0.716 | 0.507 | +0.105 | +0.243 | 0.0001 |
| `cdr3_plddt` | 86.34 | 83.18 | +2.641 | +0.187 | 0.0021 |
| `nndist` (tcrdist) | 198.28 | 212.60 | −14.605 | −0.244 | 0.0001 |

Nachweisgrenze bei n = 171/195: |d| ≥ 0.170. Alle sieben Grössen liegen
darüber, und **alle zeigen in dieselbe Richtung**: Pool 2 hat schlechtere
Strukturkonfidenz *und* entferntere nächste Nachbarn *und* weniger
Validierende.

**(d) Die entscheidende Kontrollfrage — diskriminiert der Score gleich gut?**

| Grösse | AUC₀.₁ Pool 1 | AUC₀.₁ Pool 2 | Δ |
|---|---|---|---|
| `pae_iface_alpha` | 0.684 | 0.696 | −0.012 |
| `pae_iface_beta` | 0.767 | 0.707 | +0.059 |
| `pae_iface_tcr` | 0.705 | 0.701 | +0.003 |
| `ipsae_d0dom_alpha` | 0.754 | 0.718 | +0.036 |
| `ipsae_d0dom_beta` | 0.776 | 0.720 | +0.055 |
| `cdr3_plddt` | 0.722 | 0.723 | −0.001 |

**Ja, gleich gut.** Alle Differenzen liegen zwischen −0.01 und +0.06, also im
Rauschen bei diesen n.

#### Antwort auf die Frage: ist LTD ↔ TTD konfundiert?

**Für das Ranking nein, für jede absolute Schwelle ja.**

Der Pool-Effekt ist eine **Lageverschiebung ohne Diskriminierungsverlust**.
AUC₀.₁ ist eine reine Rangmetrik *innerhalb* eines Epitops, und Pool ist bei
sieben der acht Epitope vollständig in das Epitop genestet — eine
epitop-interne monotone Verschiebung ist für die Metrik also wirkungslos.
Die Rangnormalisierung pro Epitop (M3) entfernt sie zusätzlich und
nachweislich. **Pool-1-Epitope taugen damit zur Kalibrierung eines
Rangmodells, und die Zuordnung LTD ↔ TTD bleibt brauchbar.**

Wo es *doch* beisst, und das ist festzuhalten:

1. **Ein gemeinsamer Intercept über Epitope ist fehlkalibriert.** Ein auf
   Pool-1-Epitopen trainiertes Modell, das absolute Wahrscheinlichkeiten
   ausgibt, liegt auf Pool 2 systematisch daneben. Für die Einreichung
   irrelevant („only the order matters"), für jede Aussage über
   P(validiert) nicht.
2. **Die Prävalenz unterscheidet sich mit**, und das Class Weighting aus E10
   hängt daran. In der LOEO mitbeobachten.
3. **Der Effekt ist nicht als Batch-Artefakt identifiziert.** Dass Struktur,
   Distanz *und* Label gemeinsam schlechter werden, ist auch mit „in Pool 2
   wurden andere, schlechter charakterisierte TCRs synthetisiert" vereinbar.
   Mit **einem** Epitop über zwei Pools ist Batch nicht von Auswahl zu
   trennen. **[offen]**, und mit n = 1 Epitop nicht lösbar.

### Ergebnis 5b — der Well-Index trägt kein nutzbares Signal, die Platte sehr wohl

**[gemessen]** je Public-Epitop, `ambiguous` ausgeschlossen. AUC₀.₁ in allen
drei Normierungen; Zufall liegt bei McClish 0.5, `frac` 0.05, `raw` 0.005.

| Epitop | n | `wellindex` (McClish) | `-wellindex` | Cliffs d | p (MWU) |
|---|---|---|---|---|---|
| GILGFVFTL | 575 | 0.4956 | 0.5140 | +0.015 | 0.77 |
| YLQPRTFLL | 382 | 0.5029 | 0.5055 | −0.121 | 0.044 |
| TTDPSFLGRY | 342 | 0.5093 | 0.5169 | −0.053 | 0.40 |
| NLVPMVATV | 317 | 0.4822 | **0.5384** | −0.205 | 0.0044 |
| GLCTLVAML | 166 | **0.5434** | 0.5314 | −0.014 | 0.89 |

**Antwort: nein.** Der beste Wert ist 0.538 (NLV, `-wellindex`), also
0.038 über dem Zufall — und **das Vorzeichen wechselt zwischen den
Epitopen** (GLC positiv, NLV/YLQ/TTD negativ). Ein Feature, dessen Richtung
nicht stabil ist, überträgt nicht auf drei ungesehene Epitope. **Das ist
nicht das IMMREP23-Analogon**, und es kommt nicht ins Modell — auch nicht
als eigene Ablationszeile, weil es nichts zu abladieren gibt.

**Die Platte ist eine andere Sache.** Innerhalb eines Epitops unterscheidet
sich der validierende Anteil zwischen Platten massiv:

| Epitop | Platten (n, pos-Anteil) | χ² | p |
|---|---|---|---|
| GILGFVFTL | `1_1` 161/0.466 · `1_2` 153/0.556 · `1_3` 131/**0.824** · `1_4` 130/**0.869** | 75.90 | < 1e-15 |
| YLQPRTFLL | `1_4` 38/0.158 · `1_5` 159/0.491 · `1_6` 173/0.393 · `1_7` 12/0.500 | 14.80 | 0.0020 |
| TTDPSFLGRY | `1_7` 156/0.462 · `1_8` 170/0.512 · `1_9` 16/0.688 | 3.26 | 0.20 |
| NLVPMVATV | `1_9` 153/0.340 · `2_10` 162/0.241 | 3.30 | 0.069 |
| GLCTLVAML | `2_15` 77/0.688 · `2_16` 89/0.640 | 0.24 | 0.63 |

Bei GILGFVFTL reicht die Positivrate von 0.47 bis 0.87 über vier Platten —
das ist der stärkste Artefaktbefund überhaupt. Innerhalb der Platte
verschwindet das Well-Index-Signal weitgehend (Cliffs d je Platte zwischen
−0.09 und +0.31, ohne gemeinsames Vorzeichen), die Platte selbst trägt also
die Information, nicht die Position darin.

**Nutzbar ist das trotzdem nicht.** Ein Plattenmerkmal bräuchte die
Positivrate der Platte, und die ist für die drei privaten Platten
(`2_13`–`2_17`) genau das, was vorhergesagt werden soll. Was bleibt, ist
eine Konsequenz fürs Versuchsdesign, nicht ein Feature: **die Platte ist ein
Batchfaktor innerhalb des Epitops**, und jede Fehleranalyse, die
Platten mischt, mittelt über echte Prävalenzunterschiede hinweg.

### Ergebnis 5c — die tcrdist-Baseline der Organisatoren, nachgerechnet

**[gemessen]** auf den 2 034 Public-Labels, Vorzeichen wie eingereicht
(`prediction = -nndist`):

| Epitop | n | McClish | frac | raw |
|---|---|---|---|---|
| GILGFVFTL | 575 | 0.6940 | 0.4187 | 0.0419 |
| YLQPRTFLL | 382 | 0.7711 | 0.5652 | 0.0565 |
| TTDPSFLGRY | 342 | 0.7187 | 0.4655 | 0.0465 |
| NLVPMVATV | 317 | 0.6453 | 0.3261 | 0.0326 |
| GLCTLVAML | 166 | 0.6513 | 0.3375 | 0.0338 |
| **Macro** | | **0.6961** | **0.4226** | **0.0423** |

Das ist die Latte, und sie liegt hoch. Konsequenz für Gate 1: siehe
`ENTSCHEIDUNGEN.md`, Abschnitt „Gate 1, Stand 20.10.".

### Befund 2 — NLVPMVATV liegt in beiden Pools, und ist damit ein natürliches Experiment

171 Records in Pool 1, 195 in Pool 2, gleiches Epitop, gleiche HLA,
öffentliche Labels. **Damit ist der Pool-Effekt direkt messbar**, ohne
Annahmen: validierende Anteile und unsere Scores zwischen den beiden
NLV-Teilmengen vergleichen. Das ist der erste Test, den wir rechnen sollten,
sobald die Labels gejoint sind.

### Befund 3 — das Plattenlayout ist nicht randomisiert

| Platte | Belegung |
|---|---|
| 2_10 | NLVPMVATV 186 |
| 2_11 | NLVPMVATV 9 |
| 2_13 | CINGVCWTV 184 |
| 2_14 | CINGVCWTV 59, LLWNGPMAV 129 |
| 2_15 | LLWNGPMAV 100, GLCTLVAML 88 |
| 2_16 | LTDEMIAQY 83, GLCTLVAML 104 |
| 2_17 | LTDEMIAQY 47 |

Epitope wurden fortlaufend in die Platten gefüllt, nicht randomisiert
verteilt. `2_12` fehlt ganz, `2_11` hat nur 9 Records.

Der Well-Index trägt damit zwingend Epitop-Information. Die offene und
interessante Frage ist, ob er **innerhalb** eines Epitops mit dem Label
korreliert — etwa weil die TCRs in der Reihenfolge einer Quellstudie,
einer Spenderkohorte oder einer VDJdb-Sortierung aufgetragen wurden. Das ist
auf den 2 034 Public-Labels direkt prüfbar. Falls ja, ist es das Analogon
zum IMMREP23-Artefakt, und die Regeln erlauben die Nutzung ausdrücklich.

## 6. Was das am Plan ändert

| Planpunkt | Status jetzt |
|---|---|
| **D1** — passt das Testset zu unseren Records? | **Ja, vollständig: 2 636 / 2 636.** Korrigiert 30.10. — hier stand bis dahin „2 642 auf dem Cluster, Differenz 6" und „Join über CDR3-Paare, nicht über `tcr_id` — den gibt es auf dem Cluster nicht". **Beides war falsch.** `tcr_id` existiert zweimal (`name` in `immrep26_nettcrfold.csv`, `tcr_id` in `TCRvdb_10_2026.csv`), der Join ist exakt und über CDR3 gegengeprüft (0 Schlüssel mit abweichender `tcr_id`-Menge). Und die Differenz ist kein Abzug: **9 Records entfernt, 3 hinzugekommen.** Der Cluster-Stand ist seit 23.10. **2 645**, nicht 2 642 |
| **D3** — `ambiguous` im Ground Truth? | **Ja, wird aber ignoriert.** Aus Training und Auswertung heraushalten |
| CINGVCWTV-Grösse, 10X-Filter (Strategie 2.2c) | **Filter griff nicht.** 243 Records, nicht ~84. Die Sorge ist erledigt |
| V-Domänen-Trimmung als Fehlerquelle | **Entfällt, und zwar gemessen.** `full_seq_alpha_aa`/`full_seq_beta_aa` sind **zeichengleich** mit `TRA_aa`/`TRB_aa` auf dem Cluster, für alle 2 633 gemeinsamen Records, 0 Abweichungen — kein Teilstring, sondern identisch. Die Betreuung hat die Strukturen also aus genau den Sequenzen gebaut, die die Organisatoren liefern. Ebenso 0 Abweichungen bei CDR3α, CDR3β, Epitop, HLA und `vdjdb_score` |
| Public Leaderboard als Signal | **Wertlos.** Er läuft auf genau den fünf Epitopen, deren Labels wir haben — die 2 034 Public-Records entsprechen der Zeilenzahl unserer TCRvdb-Label-CSV. Der Public Score misst, wie gut wir abschreiben. Unsere LOEO-CV **ist** faktisch der Public Score |
| "CV gewinnt" (Regel in `ENTSCHEIDUNGEN.md`) | **Trivial wahr statt vorsichtig.** Keine Abwägung mehr nötig |
| Analogon-Zuordnung LTD ↔ TTD | **Zu überprüfen.** Pool-Konfundierung, siehe Befund 1 |
| tcrdist als eigenes Signal | **Ist die Baseline der Organisatoren.** Taugt noch als Komponente, nicht als Differenzierungsmerkmal |
| Metrik AUC₀.₁ | **Noch nicht bestätigt.** "Only the order matters" ist damit konsistent. Auf der Evaluation-Seite nachsehen |

## 7. Offen

Stand 22.10.2026.

**Erledigt**

- [x] **Cluster-Records gegen das Testset joinen** — nicht über CDR3-Paare,
      sondern **exakt über `tcr_id`**: der existiert auf dem Cluster als
      Spalte `name` in `immrep26_nettcrfold.csv` und als `tcr_id` in
      `TCRvdb_10_2026.csv`. 2 633 / 2 636, drei Records ohne Struktur
      (alle LLWNGPMAV), neun Cluster-Records nicht im Testset. Details in
      `ENTSCHEIDUNGEN.md`, K6
- [x] **Pool-Effekt auf NLVPMVATV** — Abschnitt 5a. Reale Lageverschiebung,
      **keine** Diskriminierungsänderung. LTD ↔ TTD bleibt für ein
      Rangmodell brauchbar
- [x] **Well-Index gegen Label** — Abschnitt 5b. Kein nutzbares Signal,
      Vorzeichen instabil. Die **Platte** dagegen trägt stark (GIL: 0.47
      bis 0.87 Positivrate), ist aber für die privaten Epitope nicht
      schätzbar
- [x] tcrdist-Baseline nachgerechnet — Abschnitt 5c, Macro **0.6961**
      (McClish). Sie schlägt unser Strukturmodell

**Noch offen**

- [x] **`test.csv` heruntergeladen** (20.10.) und gegen den Cluster geprüft:
      alle Sequenzspalten zeichengleich, 0 Abweichungen. Dabei zeigte sich,
      dass die Zeilenreihenfolge **nicht** erhalten bleiben muss — siehe
      Abschnitt 2
- [x] **Metrik [gemessen] 20.10., bestätigt 22.10.:** voller ROC-AUC pro
      Epitop, Macro-gemittelt, `ambiguous` verworfen. D4-Einreichung Public
      0.807, nachgerechnet 0.8079, in der LOEO ebenfalls 0.8079. Details
      `ENTSCHEIDUNGEN.md` K9/K10
- [ ] Maximale Einreichungen pro Tag nachsehen
- [ ] E-Mail-Adresse angeben, sonst keine Publikationsaufnahme
- [ ] Teamnamen festlegen, der das Modell oder die Gruppe benennt. Unser
      Team heisst derzeit nur „Moritz Renkl“
- [ ] Lesart von Regel 4b vs. "hacks erlaubt" mit der Betreuung abgleichen
- [x] **Die Betreuung reicht als eigenes Team ein** (Abschnitt 8) — mit ihr
      geklärt 23.10.: kein Teambeitritt nötig, ihre Daten dürfen wir nutzen
- [ ] **Referenzmenge von `nndist`** bei den Organisatoren erfragen. Wenn
      sie die gelabelten Public-TCRs enthält, ist der Wert (AUROC 0.8247)
      auf den Public-Epitopen verzerrt und überträgt nicht auf die privaten

## 8. Leaderboard-Stand 22.10.2026

**[gemessen]** über die Kaggle-API (`leaderboard/download`), 22.10. abends.
Der Leaderboard läuft nur auf den fünf Public-Epitopen, deren Labels
publiziert sind (Abschnitt 1) — **er sagt über die private Wertung nichts
aus.**

| | |
|---|---|
| Teams | 42 |
| Score ≥ 0.99 | 7 Teams — Labels faktisch übernommen |
| Median | 0.835 |
| **wir** („Moritz Renkl“) | **Platz 29, 0.807**, 1 Einreichung (D4, reiner AF3-Score) |
| unser bestes LOEO-Modell | 0.850 — wäre public etwa Platz 15–18 |
| **das Team der Betreuung** | oberes Mittelfeld, 1 Einreichung |

### Die Betreuung ist ein eigenes Team

> **Geklärt 23.10. im Gespräch mit der Betreuung:** Die Regeln sind weniger streng
> als befürchtet. Die Betreuung muss nicht in unser Team, und **wir dürfen ihre
> Daten verwenden** (Strukturen, Metriken, Clusterdaten). Punkt 1 unten ist
> damit erledigt. Punkt 2 (Methodenzählung) bleibt als Hinweis für das
> `submission details`-Feld bestehen.

Das war bisher offene Frage 11 und ist damit beantwortet: **sie ist nicht in
unserem Team, sondern konkurriert selbst.** Daraus folgen zwei Dinge:

1. **Foundational Rule „kein privates Code- oder Datensharing ausserhalb des
   Teams"** gilt für den Austausch mit ihr. Betroffen ist vor allem die
   C2-Bitte um Container und Run-Skript, aber auch das Teilen unserer
   abgeleiteten Scores oder Modelle. Ihre Daten auf dem Cluster haben wir
   **vor** dem Wettbewerb als Betreuungsmaterial erhalten — wie das zu
   bewerten ist, gehört mit ihr geklärt, nicht von uns entschieden.
2. **Die Organisatoren können zwei Einreichungen zu einer Methode
   zusammenfassen.** Reichen sie und wir beide AF3-Scores aus denselben
   NetTCRfold-Strukturen ein, ist das wahrscheinlich. Das spricht dafür,
   dass sich unsere finale Einreichung methodisch erkennbar abgrenzt
   (Kombination mit Sequenzähnlichkeit, eigene Kalibrierung) und das im
   `submission details`-Feld steht.

Abfrage, falls die CLI fehlt:

```bash
curl -sL -H "Authorization: Bearer $(cat ~/.kaggle/access_token)" \
  -o lb.zip https://www.kaggle.com/api/v1/competitions/immrep26/leaderboard/download
```

## 9. Wo die Daten liegen und wie der Zugang eingerichtet ist

Die Dateien liegen **nicht im Repo** — `.gitignore` schliesst `*.csv` aus
(harte Regel 6, so gewollt):

| Ort | Inhalt |
|---|---|
| `<daten>/` | `test.csv`, `tcrdist_predictions.csv` |
| `<ARBEIT>/data/` auf dem Cluster | dieselben beiden |

Der Kaggle-Zugang läuft über einen API-Token in `~/.kaggle/access_token`
(Modus 0600, ausserhalb des Repos). Die CLI steckt in einer eigenen venv,
**nicht** im System-Python. Dateien listen und nachladen:

```bash
kaggle competitions files immrep26
kaggle competitions download -c immrep26 -f test.csv -p <ziel>
```

**Der Token gehört in keine Datei im Repo und in keine Umgebungsvariable,
die geloggt wird.** Nach dem Wettbewerb rotieren (*Settings → API*).
