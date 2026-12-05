# Vorgehen — Stand 26.11.2026

Der aktuelle Plan: **sechs Stufen, vier Gates.** Regeln, Entscheidungen E1–E16
und Befunde stehen in `ENTSCHEIDUNGEN.md`. Für den tatsächlichen Wettbewerb gilt
`KAGGLE_IMMREP26.md` und geht beiden vor. Bei Widerspruch gilt für die
Reihenfolge diese Datei, für die Regeln `ENTSCHEIDUNGEN.md`.

## Nachtrag 26.11.2026 — Debrief-Nachbau

Der Wettbewerb ist seit dem 02.11. zu Ende; ab hier wird nur noch für die
Arbeit gerechnet. Die eingereichte Datei vom 23.10. ist unverändert gesichert
(`<daten>/abgabe_eingefroren_2026-11-25/`, mit
`SHA256SUMS.txt`; `submission_FINAL_bestehend.csv` ist bitgleich mit
`submission_stacking.csv`).

Aus dem Debrief-Meeting der 11 Teams sind **sechs Verfahren nachgebaut**.
Einer trägt: die Nachbarschaftsdichte, gerechnet nicht gegen die 130–670
Testrecords eines Epitops, sondern gegen die 254–23 829 gepaarten Klone
desselben Epitops im VDJdb-Release. **0.8643 / 0.789 → 0.8774 / 0.8097,
5 von 5 Epitopen besser, p = 0.0625** (der kleinstmögliche Wert bei n = 5).
Die übrigen fünf Pfade bringen +0.003 bis +0.005 und senken den Boden; drei
von ihnen sind in der Ablation messbar überflüssig.

Die vollständige Auswertung (`docs/DEBRIEF_NACHBAU.md`) steht nicht in der
öffentlichen Fassung: sie enthält private Kennzahlen fremder Teams aus
einem geschlossenen Debrief.

Neue Skripte: `scripts/repertoire_dichte.py`, `scripts/olga_hintergrund.py`;
`predict_stacking.py` nimmt sie über `--repertoire-features`. 181 Tests.

Diagramm: `IMMREP26_Ablaufdiagramm.pdf` (nicht in der öffentlichen
Fassung) — **muss nachgezogen werden**, siehe
„Was sich am 20.10. geändert hat". Durch den Rahmenwechsel vom 23.10. sind
dort zusätzlich **alle vier Gates gegenstandslos**.

## ⚠ Rahmenwechsel 23.10.2026 — die Projektregeln sind aufgehoben

Ab sofort gelten nur noch **zwei** Vorgaben:

1. **Strukturbasierte Vorhersage bleibt der Kern der Arbeit.**
2. **Cluster:** kein Job ohne Rücksprache, und ausserhalb des eigenen Ordners
   nichts ändern.

Damit entfallen der Drei-Feature-Deckel (E10), die Auswahlregel über den Boden
(E17), das Artefaktverbot (E18), die Einreichungsfestlegung (E19), die Gates
und die übrigen E-Entscheidungen. **`nndist` der Organisatoren wird nicht mehr
genutzt** — stattdessen echtes `tcrdist3` (Johannes) und unsere eigene Distanz.

Weiter verbindlich, weil **nicht unsere Regeln**: die AF3-Output-Terms (kein
Trainieren oder Destillieren von Strukturmodellen), das
TCRvdb-Weiterverbreitungsverbot und die Kaggle-Wettbewerbsregeln.

**Datenstand 23.10.:** Die Betreuung hat drei Komplexe nachgefaltet und die
Gruppenrechte korrigiert. Alle **2 636 / 2 636** Testrecords sind vollständig
gescort, privat **602 / 602** — der Sequenz-Fallback (E14) wird **nicht mehr
gebraucht**. Datenabruf: `scripts/sync_cluster_data.sh`.

**Neues Modell nach dem Rahmenwechsel:** alle 45 Features, L2-regularisierte
Regression, Stärke per innerer LOEO — ehrlich **0.861** gegen 0.853 des alten
Dreiers. Begründung und Figur: `docs/FEATUREWAHL.md`, Abschnitt 9.

## Wo wir stehen (23.10.2026)

| Stufe | Stand |
|---|---|
| **A1** Strukturmetriken extrahieren | ✅ fertig, aber **auf dem Datenstand vom 20.10.**: `scores_all_asym-min_seed-max.csv` hat **2 641** Zeilen, nicht 2 645 — die vier Records des 23.10.-Updates fehlen, und A1 ist nicht nachgerechnet. **Unschädlich**, weil die Pipeline seit dem 23.10. auf `af3_confidence.py` aus `allresults_merged_expanded.csv` läuft: **2 645 Records, 0 Fehlwerte** (`docs/FEATUREWAHL.md`). Wer die alte Datei nutzt, verliert vier Records stillschweigend — [gemessen 30.10.] |
| **A2** ipSAE gegen Interface-PAE | ✅ **fertig** → E7 bestätigt, `ipSAE_d0dom` bleibt |
| **A3** triviale Baselines | 🟡 **zwei von drei nicht berechenbar** — `data_origin` ist konstant |
| **A4** erstes Modell, LOEO | ✅ **fertig.** Bester Stand **0.864** (R4, K12), ehrlich geschätzt **0.853** |
| **GATE 1** | 🟢 **bestanden unter AUROC (22.10., K10)** — +0.025 Macro, Boden +0.067 gegen `nndist`. Unter pAUC₀.₁ war es gefallen; die Metrik war die falsche (K9) |
| **B1** GPU-Minijob | ⬜ ungetestet — nicht nötig, CPU über `sbatch` verifiziert |
| **B3** Arbeitsverzeichnis | ✅ angelegt, venv mit numpy |
| **B4** Kaggle-Account, Regeln, Team | 🟡 Zugang und API stehen, Teamname und E-Mail offen. Die Betreuung ist ein eigenes Team; ihre Daten zu nutzen ist erlaubt (geklärt 23.10.) |
| **C1** Lücken schliessen | ❌ **entfällt** — es gibt keine Lücken |
| **C2** Spezifitätsnormalisierung | 🔴 **blockiert**, aber kleiner geworden — Container und Code fehlen, DBs nicht mehr nötig |
| **D1** Testset gegen den Pool | ✅ **fertig**, 2 633 / 2 636 exakt über `tcr_id` |
| **D2** Artefaktprüfung | ✅ **fertig** — Pool-Effekt und Well-Index gerechnet |
| **D3** `ambiguous` im Ground Truth | ✅ **beantwortet** — existiert, wird ignoriert |
| **F1** Stacking eingereicht | ✅ **23.10.**, Public **0.870**, Platz 13/42. LOEO-Schätzung war 0.864 |
| **D4** Trivialeinreichung | ✅ **fertig 20.10.** — `minpae_paper`, Public Score **0.807**. Hat nebenbei die Metrik aufgedeckt (K9) |
| **GATE 2** | ❌ gegenstandslos |
| **Geometrie** aus den `model.cif` | ✅ **gerechnet 30.10.**, 2 644 / 2 645, 0.70 s/Record. Enthält seit dem 30.10. auch die **Kontaktchemie** (`cc_hyd`, `cc_charge`, `n_saltbridge`, `frac_apolar_contacts`). **Ausgewertet, Ergebnis negativ:** Kriterium bestanden (20 von 26 Features \|ρ\| < 0.3, also neue Information), Beitrag aber +0.006 oben auf die Konfidenz, Wilcoxon p = 1.000. Die unabhängige Teilmenge rankt mit 0.620 und fällt bei GIL unter Zufall. **Nicht in der Einreichung.** `docs/VERSUCHSHISTORIE.md` Abschnitt 11 |
| **Radien und Chemie** (Johannes) | ✅ **gemerged 30.10.**, Ergebnis **negativ**: +0.001 Macro, p = 0.49 gepaart über die Epitope. Boden +0.0065, vollständig GLC. Siehe `docs/RADIUS_UND_CHEMIE.md` |

Zahlen und Belege: `CLUSTER_STATUS.md` und `KAGGLE_IMMREP26.md`. Korrekturen
an den Annahmen: `ENTSCHEIDUNGEN.md`, Abschnitte **K1–K12**.

## Was sich am 20.–22.10. (K8–K10) geändert hat

1. **Die Metrik ist voller Macro-AUROC, nicht AUC₀.₁** (K9). Belegt durch
   die D4-Einreichung: Public Score 0.807, nachgerechnet 0.8079. Am 22.10.
   ein zweites Mal bestätigt — `minpae_paper` ergibt in der LOEO exakt
   **0.8079**. Damit sind alle pAUC-Zahlen in dieser Datei **nicht** die
   Wettbewerbsgrösse; sie bleiben zur Nachvollziehbarkeit stehen.
2. **Gate 1 ist unter AUROC bestanden** (K10). `nndist` 0.8247, `nndist` +
   Struktur 0.8495–0.8501. Das Macro-Delta (+0.025) liegt knapp unter der
   Nachweisgrenze, der **Bodengewinn (+0.067, GLC 0.690 → 0.757)** deutlich
   darüber. Verschlechtert ist nur TTD (0.826 → 0.80).
3. **`loeo_model.py` rechnet AUROC als Default**, `neg_weight` 1.0 (K9
   Punkte 1 und 3). `--norm all` berichtet AUROC und alle pAUC-Varianten.
   66 Unit-Tests.
4. **Die Publikation erklärt das gefallene pAUC-Gate** (K8): tcrdist3 0.80
   gegen AF3 0.74 AUROC — und unsere Pipeline erreicht mit 0.808 auf den
   Public-Epitopen das Niveau der Publikation.
5. **Weiter offen und jetzt der Engpass:** gegen welche Referenzmenge
   `nndist` gerechnet ist. Die Hälfte des Modells hängt daran.
6. **Leaderboard 22.10.: Platz 29 von 42** mit der D4-Einreichung (0.807,
   reiner AF3-Score). Ohne Aussagekraft — sieben Teams haben ≥ 0.99, weil die
   Public-Labels publiziert sind. Unser LOEO-Modell (0.850) läge etwa auf
   Platz 15–18.
7. **Die Betreuung reicht als eigenes Team ein.** **Geklärt 23.10.:** die Regeln sind weniger streng als
   befürchtet — sie muss nicht in unser Team, und wir dürfen ihre Daten
   verwenden. Details: `KAGGLE_IMMREP26.md`, Abschnitt 8.

8. **Ein neues Feature und ein neuer Kandidat (23.10., K12).** Die
   **V-Gen-Häufigkeit** `freq_vpair` (labelfrei, nur aus `test.csv`) hebt
   das Modell auf **0.864**; ehrlich geschätzt, mit geschachtelter
   Featurewahl, **0.853**. Zwei Kandidaten stehen (E19): **R4** ohne
   `nndist`, **R2** mit. Beide ranken fast identisch.
9. **Offene Frage 2 ist entschärft.** R4 braucht die Organisator-Grösse
   `nndist` nicht — die unbekannte Referenzmenge blockiert die Einreichung
   nicht mehr.
10. **Der Vorsprung ist nicht nachweisbar** (+0.029 gegen `nndist` allein,
   p = 0.29, nach Multiplizitätskorrektur nichts signifikant). In der Arbeit
   entsprechend formulieren, siehe K12.

Die LOEO-Berichte zu K10 liegen unter `results/gate1_20261022_auroc_*.json`
(Aggregate, keine Record-Daten). Die K12-Skripte liegen noch im lokalen Arbeitsverzeichnis
und sind vor der Einreichung nach `scripts/` zu portieren.

**Fürs Diagramm:** `Gate 1` wird grün und führt vorwärts nach E, die rote
Rückkante entfällt. D4 ist erledigt.

## Was sich am 20.10. geändert hat

> **Punkt 2 ist durch K9/K10 überholt** — das Gate fiel unter der falschen
> Metrik. Bleibt stehen zur Nachvollziehbarkeit.

1. **Das Testset ist bekannt und ganz anders als geplant: 2 636 TCRs über
   alle acht Epitope**, public 2 034 / private 602 — nicht ~330 über drei.
   Der Public-Leaderboard läuft mengengleich auf den Records, deren Labels
   wir haben, und ist damit **kein unabhängiges Signal**. „CV gewinnt" ist
   trivial wahr. Details: `KAGGLE_IMMREP26.md`, `ENTSCHEIDUNGEN.md` K6.
2. **GATE 1 ist gefallen.** Die tcrdist-Baseline der Organisatoren
   (`-nndist`, in `tcrdist_predictions.csv`) erreicht Macro-AUC₀.₁ **0.6961**
   und schlägt unser Strukturmodell (0.6460) um **0.051**. Der Zusatz der
   Struktur oben auf `nndist` beträgt **+0.007**, also ein Fünftel der
   Nachweisgrenze. **Das ist der wichtigste offene Punkt überhaupt.**
3. **D1 ist exakt gelöst.** `tcr_id` existiert auf dem Cluster, der Join
   braucht keine CDR3-Paare. Alle Sequenzspalten zeichengleich, 0
   Abweichungen. **Vier** Records brauchen E14, nicht 25.
4. **Der Cluster ist ab hier nicht mehr nötig** (K7). Alle AF3-Metriken
   ausser der Interface-PAE stehen in einer 14.7-MB-Datei, und die
   Interface-PAE ist nachgemessen die *schlechtere* Metrik. 18 MB liegen
   lokal, alles Weitere läuft auf dem Laptop. Einziger Clusterposten: C2.
5. **K4 aufgelöst (E16):** Seed-Aggregation `max` primär, Asymmetrieregel
   richtungserhaltend gelesen (`min` bei PAE).

**Fürs Diagramm:** `Gate 1` wird rot und führt zurück auf die Featurewahl,
nicht nach vorn. Stufe D ist durch bis auf D4. Der kritische Pfad ist jetzt
`Gate 1 → E`, und Stufe C ist bis auf das blockierte C2 leer.

## Was sich am 18.10. geändert hat

1. **Die Strukturen sind vollständig, jedes Epitop 100 %.** Damals
   2 642 / 2 642 gezählt; seit dem Datenupdate vom 23.10. sind es
   **2 645 / 2 645**.
   Die Zahl 2 067 war eine Fehlzählung, kein abgebrochener Array. Damit
   entfallen **C1** (9.6 GPU-h), **Gate 2** und **E11**, und der Vorbehalt
   „A1/A2/A4 laufen auf einer längenverzerrten Teilmenge" ist aufgehoben.
2. **AF3 ist für uns nicht ausführbar.** Gewichte und Datenbanken liegen im
   Home-Verzeichnis der Betreuung, das Original-Run-Verzeichnis in einer
   Gruppe, in der wir nicht sind. Die Datenbanken sind zudem
   TCR/pMHC-vorgefiltert — eine eigene Installation wäre nicht homogen.
   **C2 ist damit blockiert, und es ist der einzige GPU-Posten, der übrig
   war.**
3. **Scorer, Modell, D1-Matcher und Submission-Builder stehen** und sind
   einmal durchgelaufen. 62 Unit-Tests.

**Fürs Diagramm:** `Gate 2` und der `E11`-Zweig entfallen, `C1` entfällt,
`C2` wird rot (blockiert), und der kritische Pfad verkürzt sich auf
`A → Gate 1 → E`. Stufe B ist kein Blocker mehr.

## Zahlen, die oft verwechselt werden

| Zahl | Bedeutung |
|---|---|
| **2 034** | gelabelte Records (5 Epitope) — unser Trainingsset |
| **1 782** | davon nutzbar nach Verwerfen von `ambiguous` (E9) |
| **633** | Records der 3 Zielepitope insgesamt (2 667 − 2 034) |
| **608** | die Rekonstruktion der Betreuung davon — **unser Modellierungspool** |
| ~~**~330**~~ | **überholt.** Das echte Testset hat **2 636** Records über **acht** Epitope |
| **2 636** | Kaggle-Testset: **2 034 public** (gelabelt) + **602 private** |
| **2 633** | davon in unserem Pool, mit vollständiger Struktur |
| **4** | private Testrecords ohne verwertbare Struktur → E14 |
| ~~**2 642**~~ | **überholt.** Stand bis zum Datenupdate vom 23.10. |
| **2 645** | Records mit fertiger Struktur — **alle**, 100 % (Stand 30.10.) |
| **2 642** | …aber nur so viele stehen in `collected_af3metrics.csv`. Die drei vom 23.10. fehlen dort; `allresults_merged_expanded.csv` hat alle 2 645. **Für Neues die erweiterte Tabelle nehmen** |

**608 ist nicht das Testset.** Stand bis 15.10. falsch in beiden Dokumenten,
korrigiert am 16.10. nach Angaben der Betreuung. Wir modellieren 608, um jede
Teilmenge davon abzudecken — und das ist seit dem 18.10. **gratis**, weil
alle 608 schon gerechnet sind.

**Überholt:** die früheren Zeilen „1 661 gelabelte Records mit Struktur" und
„406 Strukturen im 608er-Pool (67 %)". Beide stammten aus der Fehlzählung.
Richtig sind 2 034 und 608.

## Das organisierende Prinzip

> **Alle Records, die gegeneinander gerankt werden, müssen aus einer
> identischen Konfiguration kommen. Trainingsdaten dürfen gemischt sein.**

AUC₀.₁ misst nur die Rangfolge innerhalb eines Epitops. Ein
Konfigurationsunterschied zwischen zwei Records desselben Epitops ist deshalb
kein Rauschen, sondern direkt ein Rangfehler. Daraus folgen **3 Seeds überall**
(E1) und **4 Ketten endgueltig** (E2). Die B2M-Ablation und Gate 3 wurden am
15.10. abends gestrichen (E3/E4) — die Schwelle war auf einer Statistik
vorregistriert, die sie nicht erreichen kann. Die 3.3 GPU-h gehen an M5.

## Gates sind Abbruchbedingungen

Kein Meilenstein, den man abhakt. Wird ein Gate nicht passiert, geht es
**nicht weiter**, sondern zurück zur Ursache oder in einen teureren Zweig.

```mermaid
flowchart TD
    A["<b>STUFE A</b> — Nullkosten-Fundament · 0 GPU · FERTIG<br/>
    A1 Strukturmetriken aus 2642 Records, α/β getrennt — 2641 gescort<br/>
    A2 ipSAE gegen Interface-PAE, LOEO → ipSAE bleibt (E7)<br/>
    A3 Baselines: Häufigkeit 0.499 · Studie nicht berechenbar · nndist 0.8247 (AUROC)<br/>
    A4 Modell, LOEO, 1782 Records → AUROC 0.8495"]

    B["<b>STUFE B</b> — Infrastruktur · FERTIG bis auf B4<br/>
    B1 GPU ungetestet — nicht noetig, CPU ueber sbatch verifiziert<br/>
    B3 Arbeitsverzeichnis <ARBEIT>/ angelegt<br/>
    B4 Kaggle: Zugang + API stehen, Teamname und E-Mail offen"]

    G1{"<b>GATE 1 — Inkrementtest</b><br/>Tragen Strukturfeatures etwas<br/>ueber die Baselines hinaus bei?<br/><b>BESTANDEN 22.10. unter AUROC</b><br/>nndist 0.8247 gegen nndist+Struktur 0.8495<br/>Boden 0.690 → 0.758"}
    N1["<b>Konsequenz</b>: Modell = nndist + Struktur.<br/>Gewinn ist der Boden, nicht das Mittel.<br/>Offen: nndist-Referenzmenge.<br/>(unter pAUC war Gate 1 am 20.10. gefallen)"]

    C["<b>STUFE C</b> — Struktur<br/>
    <s>C1 Lücken schliessen</s> — ENTFÄLLT, keine Lücken (18.10.)<br/>
    C2 Spezifitaetsnormalisierung (E13) — 608 x 1 Kontrollepitop — 10.1 h<br/>
    <b>BLOCKIERT, aber kleiner (20.10.)</b>: Gewichte lesbar,<br/>
    DBs nicht mehr noetig (Peptid hat keine MSA) — Container + Code fehlen"]

    D["<b>STUFE D</b> — Wettbewerbsstart · FERTIG bis auf D4<br/>
    D1 Testset gegen Pool: 2633/2636 exakt ueber tcr_id, 4 Records fuer E14<br/>
    D2 Artefaktpruefung: Pool-Effekt = Lageverschiebung, Well-Index wertlos<br/>
    D3 ambiguous existiert und wird ignoriert<br/>
    D4 Einreichung minpae_paper — Public 0.807, Metrik = AUROC (K9)"]

    E["<b>STUFE E</b> — Modell · 0 GPU ausser M5 · 23.10.–01.11.<br/>
    M1 Seed-Aggregation max vs. mean (E8)<br/>
    M2 Clustering-Features gegen A3-Baselines — Zirkularität<br/>
    M3 Rangnormalisierung + Class Weighting<br/>
    M4 Pro-Epitop-Ensembles · M5 → nach C2 vorgezogen<br/>
    <b>F1 Finale Einreichung — 01.11., VOR Wettbewerbsende</b>"]

    G4{"<b>GATE 4 — Einfrieren</b><br/>Modellwahl final VOR Public Score"}

    F["<b>STUFE F</b> — Abschluss · 02.11.–11.12. · reine Arbeitsschrift<br/>
    F2 Ablationsstudie pro Epitop<br/>
    F3 Negative-Sampling-Experiment — der eigenständige Beitrag<br/>
    F4 Einfrieren"]

    A --> G1
    G1 -->|bestanden| N1
    N1 --> E
    G1 -.->|haette ja geheissen| C
    B --> C
    A --> D
    C -.->|C2 blockiert, kein Beitrag| E
    D --> E
    E --> G4
    G4 --> F

    linkStyle 6 stroke:#b03030,stroke-width:2px
    linkStyle 0,5,7 stroke:#1f4e79,stroke-width:3px
```

Kantenindizes (0-basiert, in Deklarationsreihenfolge): rot = 6 (C2
blockiert). Bis 22.10. waren auch 1 und 2 rot (Gate 1 unter pAUC gefallen).
Blau/dick = der kritische Pfad `A → Gate 1 → … → E`.

**Geändert am 20.10.:** `Gate 1` ist **gefallen**, und zwar erst, nachdem die
vierte Baseline dazukam. Die rote Kante führt deshalb nicht mehr zurück nach
A, sondern **vorwärts in Stufe E** — Stufe A ist fertig, es gibt dort nichts
nachzurechnen. Die Konsequenz ist eine andere Featurebasis, kein neuer Lauf.
Stufe D ist durch bis auf D4.

**Geändert am 18.10.:** `Gate 2`, der `E11`-Zweig und `C1` sind entfallen.
Der kritische Pfad lief vorher über `B1 → Gate 2 → C1 → E` — davon existiert
nichts mehr.

**Rot heisst „führt zurück oder kostet extra", nicht „nein".** Die Legende
entsprechend beschriften — „Nein-Zweig" wäre irreführend, weil die roten
Kanten Rückführungen und Zusatzkosten markieren, keine Antworten.

**Zwei Korrekturen gegenüber der Fassung vom 15.10. nachmittags:**

1. **Gate 1 „nein" führt ausschliesslich zurück zu Stufe A.** Vorher mündete
   der Nein-Zweig faktisch doch in Stufe C — gezeichnet hiess das: Leakage
   festgestellt, trotzdem weiterrechnen. Ein Gate, das man passieren kann,
   indem man „nein" antwortet, ist keines.
2. **Stufe D haengt an Stufe A, nicht an Stufe C.** D1–D4 werden vom
   Kaggle-Release am 19.10. ausgelöst, nicht von unseren Strukturen; D4
   braucht nur die triviale Baseline aus A3. Vorher serialisierte das
   Diagramm `C → … → D` — damit hätte ein langer Strukturlauf die
   Artefaktprüfung am Wettbewerbsstart blockiert. Jetzt laufen C und D
   parallel und treffen sich erst vor Stufe E.

3. **Gate 3 und die B2M-Ablation sind entfallen** (15.10. abends, E3/E4).
   Die vorregistrierte Schwelle von 0.03 Macro-AUC₀.₁ war auf 200 Records
   über fünf Epitope angesetzt — 40 pro Epitop, bei FPR ≤ 0.1 entscheiden
   die obersten zwei Negativen. Eine Schwelle, die ihre eigene Statistik
   nicht erreichen kann, ist kein Gate. Die 3.3 GPU-h gehen an die
   Spezifitätsnormalisierung (C2).

**Kritischer Pfad: `B1 → Gate 2 → C1 → Stufe E`.** Nur dort kostet Verzug
etwas. Nicht `… → D1`: Stufe D hängt am Kaggle-Release, nicht an uns.

C2 darf bewusst über den 19.10. rutschen. Das ist der Grund, warum Stufe D
nicht hinter Stufe C hängen darf: sonst würde ein langer Strukturlauf genau
die Artefaktprüfung blockieren, die am Wettbewerbsstart zeitkritisch ist.

**Gate 2 bereits am 16.10. abfragen, nicht am 17.10.** Die Frist für B2 ist
der 17.10., Stufe C beginnt am 17.10. — das ist null Puffer. Einen Tag
vorher nachfassen, dann bleibt Zeit, E11 geordnet anzuwerfen.

## Stufe A — Nullkosten-Fundament · 15.–17.10. · 0 GPU

Läuft lokal oder auf dem Login-Knoten. Braucht keine GPU, keine Freigabe,
kein Testset. **Grösster Hebel im Projekt.**

| | Aufgabe | Ergebnis 18.10. |
|---|---|---|
| A1 | Interface-PAE aus den `confidences.json` extrahieren: roh, plus getrennt nach Peptid:TCRα und Peptid:TCRβ (E6). Interface = Reste < 8 Å vom Peptid | ✅ 2 034 / 2 034, 0 Ausfälle |
| A2 | ipSAE gegen Interface-PAE, LOEO über die fünf Kalibrierungsepitope → entscheidet E7 | ✅ `ipSAE_d0dom` nicht geschlagen (Δ +0.014, im Rauschen) → bleibt Primärmetrik |
| A3 | Triviale Baselines: Record-Häufigkeit, beitragende Studie | ✅ alle ~0.50. Studie **nicht berechenbar**: nur eine `data_origin` |
| A4 | Erstes Kalibrierungsmodell, logistische Regression, LOEO | ✅ Macro **0.6442** auf 1 782 Records |

**A1 lief in 7:25 auf einem CPU-Knoten**, ohne eine GPU-Minute. Es waren
2 034 gelabelte Records statt der erwarteten 1 661 — die Strukturabdeckung
ist vollständig (siehe oben). Der TCRvdb-Read-Count ist aus A3 gestrichen:
das ist der Assay-Readout, praktisch das Label, und zur Testzeit nicht
verfügbar.

**Zahlen im Detail:** `CLUSTER_STATUS.md`, Abschnitt 8.

## Stufe B — Infrastruktur · 15.–17.10. · parallel zu A

| | Aufgabe |
|---|---|
| B1 | GPU-Minijob mit `<slurm-account>` — klärt in zehn Minuten, ob die Partition nutzbar ist. **Blockiert alles mit GPU-Bedarf** |
| B2 | das Run-Skript der Betreuung und NetTCRfold-Version beschaffen. **Frist 17.10.**, sonst greift E11 |
| B3 | Arbeitsverzeichnis `<ARBEIT>/` anlegen (E12) |

## Stufe C — Struktur · 17.–22.10. · ~20 GPU-h

| | Aufgabe | Kosten | Stand |
|---|---|---|---|
| ~~C1~~ | ~~Lücken schliessen, 575 Records~~ | ~~9.6 h~~ | ❌ **entfällt** — keine Lücken (18.10.) |
| C2 | **Spezifitaetsnormalisierung** (E13): 608 Records gegen **ein** Kontrollepitop desselben HLA. Erst auf den fuenf gelabelten Epitopen validieren, dann anwenden | 10.1 h | 🔴 **blockiert** — AF3 nicht ausführbar |
| ~~C3~~ | ~~B2M-Ablation + Auswertung~~ — **gestrichen** 15.10. abends (E3/E4) | 0 h | — |

**Stufe C ist damit leer bis auf C2, und C2 hängt an der Betreuung.** Das ist die
wichtigste Planänderung des Tages: der Strukturstrang ist fertig, nicht
blockiert — blockiert ist nur die *Erweiterung*. Alles ab Stufe D und E
läuft ohne ihn.

## Stufe D — Wettbewerbsstart · 19.–20.10. · FERTIG bis auf D4

| | Aufgabe | Ergebnis |
|---|---|---|
| D1 | Testset gegen unseren Pool | ✅ **2 633 / 2 636** exakt über `tcr_id`, alle Sequenzen zeichengleich. **4** private Records brauchen E14 (3 ohne Struktur, 1 mit identischem CDR3α/β) |
| D2 | Artefaktprüfung | ✅ Pool-Effekt real, aber **Lageverschiebung ohne Diskriminierungsverlust** → LTD ↔ TTD bleibt brauchbar. Well-Index **wertlos** (Vorzeichen instabil), Platte stark aber nicht nutzbar |
| D3 | `ambiguous` im Ground Truth | ✅ existiert, wird **aus jeder Bewertung ignoriert** |
| D4 | Triviale Baseline einreichen | ✅ **20.10.** `minpae_paper`, Public Score **0.807** — Format stimmt, Join über `tcr_id`, und die Zahl hat die Metrik verraten (K9) |

## Stufe E — Modell · 23.10.–01.11. · 0 GPU

| | Aufgabe |
|---|---|
| M1 | Seed-Aggregation **`max` primär** gegen `mean` und `best-by-CDR3-pLDDT` (E8/E16), plus beide Asymmetrie-Lesarten — **deskriptiv, nicht auswählend** |
| **M0** | ~~`nndist`-Referenzmenge klären~~ — **entschärft 23.10. (K12).** R4 kommt ohne `nndist` aus. Frage bleibt für die Arbeit, nicht für die Abgabe |
| **M0b** | **Neu und vorrangig: K12-Skripte nach `scripts/` portieren** — `seqfeat.py` (V-Gen-Häufigkeit, eigene Distanz) und die Modellvarianten, mit Unit-Test für die **Vorzeichenrichtung je Feature** (K12, letzter Abschnitt) |
| **M0c** | **Johannes übernimmt die Sequenzseite** (siehe „Arbeitsteilung" unten): richtiges tcrdist3 statt unserer Näherung, Ziel `nndist` allein schlagen (0.825) |
| M2 | Clustering-Features gegen die Baselines aus A3 prüfen — **nicht blind übernehmen**, Zirkularitätsrisiko |
| M3 | Pro-Epitop-Rangnormalisierung (E10). Class Weighting: **`neg_weight` 1.0** seit K9, die pAUC-Begründung entfiel |
| M4 | Pro-Epitop-Ensembles: LLW↔YLQ, CIN↔GLC, LTD↔TTD |
| M5 | **Entfaellt hier** — als C2 in den Kernplan vorgezogen (E13) |
| **F1** | **Finale Einreichung auswaehlen — spaetestens 01.11.**, vor Wettbewerbsende am 02.11. Kaggle verlangt die Auswahl vor Schluss |

## Stufe F — Abschluss · 02.11.–11.12.

| | Aufgabe |
|---|---|

| F2 | Ablationsstudie: Beitrag jeder Komponente, pro Epitop |
| F3 | Negative-Sampling-Experiment — der eigenständige Beitrag, braucht **keinen** guten Leaderboard-Platz |
| F4 | Alles einfrieren: Konfigurationen, Seeds, Datenstände, Einreichungstabelle |

## Rechenbudget — **0 GPU-h für alles, was wir selbst können**

**Neu gerechnet 20.10.** Die Lückenposten entfielen mit K1, und mit K7 ist
auch der CPU-Bedarf erledigt.

| Vorhaben | Aufwand | Stand |
|---|---|---|
| ~~Lücken Zielepitope / Kalibrierung~~ | ~~9.6 GPU-h~~ | **entfällt** (K1) |
| A1 Strukturmetriken, alle 2 642, beide Lesarten | **0 GPU**, 2 × 10 min CPU | ✅ **erledigt 20.10.** |
| Stufe E, F2–F4, Einreichung | **0 GPU**, lokal auf 18 MB | offen, läuft auf dem Laptop |
| **C2** Spezifitätsnormalisierung (E13) | 1 824 Inferenzen, **~10 GPU-h** | 🔴 blockiert, liegt bei der Betreuung |
| *Optional:* zweites Kontrollepitop | *~10 GPU-h* | nur bei Budget |

**Von 100 GPU-h Budget brauchen wir 0 — bis auf C2, und das rechnen wir
nicht selbst.** Für die Arbeit ist das ein Ergebnis, nicht eine Fussnote:
die gesamte Auswertung läuft auf vorberechneten Strukturen und 18 MB
Tabellen.

### Clusternutzung — Regel ab 20.10.

**Vor jedem Clusterjob begründen, warum er nicht lokal läuft.** Wir sind
Gäste (harte Regel 1), und die Einschätzung der Betreuung ist, dass wir den Cluster
für unser Vorhaben nicht brauchen sollten — K7 bestätigt das.

Drei Dinge, die am 20.10. Zeit gekostet haben und nicht wiederkehren sollen:

- Der 12.7-GB-Lauf diente einer Metrik, die **E7 längst verworfen hatte**.
  Der Fehler war nicht die Einplanung, sondern den Job zu brauchen.
- **`af3_score.py` ist single-threaded.** Mit 8 angeforderten Kernen passte
  der Job nicht ins Backfill der drainierenden `cpu`-Partition und wartete
  hinter Jobs mit 72–100 Kernen. Mit **1 Kern** startete er sofort.
- **Das Abrechnungskonto ist nur für eine Partition freigegeben.** Die
  übrigen lehnen mit „Invalid account/partition combination" ab.

## Arbeitsteilung bis zur Einreichung (ab 23.10.)

Aus K12 folgt eine klare Trennung: **Johannes besitzt die Sequenzseite,
Moritz die Strukturseite**, und die beiden Stränge werden erst am Ende als
Ränge zusammengeführt. Das heisst: **kein gemeinsames Training nötig**, also
kein Abstimmungsaufwand während der Arbeit.

| Wer | Aufgabe | bis |
|---|---|---|
| **Johannes** | richtiges `tcrdist3` statt unserer BLOSUM-Näherung. Ziel: `nndist` allein schlagen (0.825 AUROC). Varianten: Nachbarzahl k (bei uns k = 10 > k = 1), nur CDR3 gegen alle Schleifen, V-Gen-Gewichtung | 28.10. |
| **Johannes** | `freq_vpair` übernehmen und verfeinern — gehört sachlich zur Sequenzseite und ist der grösste Einzelgewinn (K12) | 28.10. |
| **Moritz** | K12-Skripte portieren, Vorzeichen-Unit-Tests, Einreichungsdateien für R2/R4 bauen, D4-Format wiederverwenden | 27.10. |
| **beide** | Modellwahl nach E17/E19 **vor** Sichtung des Public Score (Gate 4) | 01.11. |

**Schnittstelle**, damit es ohne Abstimmung läuft: eine CSV mit `tcr_id` und
`score`, eine Zeile je Testrecord (2 636), **höher = eher validierend**. Die
Rangnormierung je Epitop macht `make_submission.py`. Zwei Bedingungen:

1. **Kein Zielepitop in der Referenzmenge** (harte Regel 2). Nachbarschaft
   nur aus Sequenzen von `test.csv`, keine TCRvdb-Labels.
2. **Referenzmenge dokumentieren**, auch wenn sie trivial ist — für die
   Arbeit und für das `submission details`-Feld. Genau diese Unklarheit ist
   das Problem der Organisator-Grösse.

## Woran es scheitern kann — neu sortiert 20.10., ergänzt 22.10.

> **Stand 22.10.:** Punkt 1 ist durch K10 entschärft (Gate 1 unter AUROC
> bestanden, Boden +0.067), Punkt 3 ist erledigt (Metrik gemessen: voller
> Macro-AUROC). **Punkt 2 ist jetzt das grösste Risiko.** Neu dazu kommt
> Punkt 8. Die Texte darunter sind der Stand vom 20.10.

1. **Die Struktur trägt nichts bei, was `nndist` nicht schon liefert.**
   **Jetzt das grösste Risiko, und es ist bereits eingetreten** (Gate 1).
   Die Strukturpipeline ist der Kern der Arbeit, und ihr messbarer Beitrag
   über die Baseline der Organisatoren beträgt +0.007 bei einer
   Nachweisgrenze von 0.03. Das ist kein Scheitern der Arbeit — ein
   Negativergebnis ist berichtbar und F3 hängt nicht daran —, aber es ist
   das Gegenteil der erhofften Geschichte und muss so geschrieben werden.
2. **`nndist` ist verzerrt und wir nutzen es trotzdem.** Wenn die
   Nachbarschaftsmenge der Organisatoren die gelabelten Public-TCRs
   enthält, ist 0.6961 auf den Public-Epitopen optimistisch und überträgt
   nicht auf die privaten. Dann bauen wir auf Sand. **[offen]**, bei den
   Organisatoren oder der Betreuung zu klären — vor F1.
3. **Die Metrik ist nicht die, die wir annehmen.** AUC₀.₁ bleibt
   `[vermutet]` — die Kaggle-Evaluation-Seite ist noch nicht geprüft. Die
   *Normierung* ist unpubliziert und verschiebt die Skala vollständig
   (Zufall 0.005, 0.05 oder 0.5). Deshalb **nie eine nackte Zahl nennen**.
4. **Overfitting an die Kalibrierungsepitope.** Der Public-Leaderboard läuft
   mengengleich auf unseren Trainingslabels und gibt deshalb **keine**
   unabhängige Rückmeldung. Gate 4 ist die einzige Bremse, die wir haben.
5. **C2 bleibt blockiert.** Dann fehlt die Spezifitätsnormalisierung — ein
   Verlust an Trennschärfe, kein Scheitern. Neu: der Bedarf ist kleiner
   geworden (Container und Code statt Gewichte und Datenbanken).
6. ~~Das Testset passt nicht zu unserem Pool~~ — **erledigt.** 2 633 / 2 636,
   alle Sequenzen zeichengleich, 4 Records für E14.
7. ~~Kein GPU-Zugang mit `<slurm-account>`~~ — **nachrangig.** CPU läuft
   nachweislich; GPU brauchen wir nur für C2.
8. **Unsere Einreichung wird mit der der Betreuung zu einer Methode gezählt.** Die
   Organisatoren behalten sich das vor, und beide stützen sich auf dieselben
   NetTCRfold-Strukturen. Gegenmittel: eine methodisch erkennbar eigene
   finale Einreichung (Kombination mit Sequenzähnlichkeit, eigene
   Kalibrierung), sauber im `submission details`-Feld beschrieben.

## Drei Zahlen, die alles andere erklären

- **2 034** — gelabelte Records mit fertiger Struktur, also *alle*. Deshalb
  ist das Kalibrierungsmodell nicht nur trainierbar, sondern **trainiert**,
  ohne eine einzige GPU-Minute.
- **0.8247** — die Baseline der Organisatoren (`nndist`) unter der
  Wettbewerbsmetrik, voller Macro-AUROC. Jede Zahl, die wir berichten, wird
  daran gemessen. Struktur allein liegt knapp darunter (0.811), die
  Kombination darüber (0.850). Bis 20.10. stand hier 0.6961 — dieselbe
  Baseline als McClish-pAUC₀.₁, also in der falschen Metrik.
- **130** — Records im kleinsten privaten Epitop (LTDEMIAQY), das ein
  Drittel des Macro-Mittels trägt. Bei AUC₀.₁ und etwa der Hälfte Negativen
  entscheiden dort die obersten **sechs bis sieben** Negativen. Deshalb ist
  Gate 4 zwingend. (Die frühere Zahl ~24 für einen Public-Split entfällt: es
  gibt keinen verdeckten Split innerhalb der privaten Epitope.)

## Ergebnisse — Stand 23.10. (Wettbewerbsmetrik)

Macro-AUROC, voller ROC-AUC je Epitop, `ambiguous` verworfen — **das ist die
gewertete Grösse** (K9). LOEO über die fünf publizierten Epitope, 1 782
Records, `asym=min`, `seed=max`. Die drei Zielepitope waren an keiner Stelle
Input.

| Modell | Macro | Boden |
|---|---|---|
| **R4** `knn10_tcr`+`ipsae_α`+`freq_vpair` — **primär (E19)** | **0.864** | 0.767 |
| **R2** `nndist`+`ipsae_α`+`freq_vpair` — Absicherung | **0.864** | 0.769 |
| *dieselbe Prozedur, geschachtelt gewählt — **die ehrliche Zahl*** | ***0.853*** | — |
| K10-Stand: LR `nndist`+`ipsae_β`+`cdr3_plddt` | 0.851 | 0.757 |
| Random Forest, alle Features | 0.851 | 0.763 |
| AF3 über Sequenznachbarn geglättet | 0.837 | 0.707 |
| Gradient Boosting, alle Features | 0.827 | 0.740 |
| **`nndist` allein — Baseline der Organisatoren** | **0.825** | 0.690 |
| eigene Sequenzdistanz `knn10_tcr` allein | 0.811 | 0.680 |
| AF3 allein, `ipsae_d0dom_α` | 0.808 | 0.672 |
| V-Gen-Häufigkeit `freq_vpair` allein | 0.805 | **0.724** |

**Der Vorsprung über `nndist` allein ist +0.029 bei p = 0.29** und liegt
damit auf der Nachweisgrenze; nach Multiplizitätskorrektur (≈ 12 Tests)
bleibt nichts signifikant. Die Rangfolge ist dennoch stabil: in **allen 10**
Leave-two-epitopes-out-Teilmengen gewinnt R2 oder R4, nie der K10-Stand.
Vollständige Belege, Ablation und die vier zurückgenommenen Befunde: `ENTSCHEIDUNGEN.md`, **K12**.

## Ergebnisse — Stand 20.10. (historisch, falsche Metrik)

> **⚠ Überholt.** Alle Zahlen hier sind McClish-pAUC₀.₁, **nicht** die
> Wettbewerbsmetrik (K9). Der Abschnitt bleibt zur Nachvollziehbarkeit;
> insbesondere ist das Verdikt „Gate 1 nicht bestanden" durch K10 aufgehoben.

Auf den fünf publizierten Epitopen, `ambiguous` verworfen (E9), 1 782
Records. Normierung **McClish, Zufall = 0.5** — ohne Angabe der Normierung
ist jede dieser Zahlen bedeutungslos (K5). Die drei Zielepitope waren an
keiner Stelle Input; `loeo_model.py` bricht ab, wenn doch.

| Modell / Baseline | Macro-AUC₀.₁ |
|---|---|
| **`nndist` + `ipsae_d0dom_β` + `cdr3_plddt`** | **0.7027** |
| **Baselinemodell** (Häufigkeit + Studie + `nndist`) | **0.6974** |
| **`nndist` allein — Baseline der Organisatoren** | **0.6961** |
| `ipsae_d0dom_α/β` + `cdr3_plddt` (E16-Default `asym=min`) | 0.6460 |
| `ipsae_d0dom_α/β` + `cdr3_plddt` (`asym=max`) | 0.6442 |
| `ipsae_d0dom_β` allein | 0.6392 |
| `pae_iface_β` allein | 0.6371 |
| `cdr3_plddt` allein | 0.6220 |
| Häufigkeit · Studie · `vdjdb_score` | 0.4999 · 0.5000 · 0.5022 |

**Gate 1 ist damit nicht bestanden.** Das Strukturmodell liegt 0.051 unter
der härtesten trivialen Vergleichsgrösse und ist nur in 1 von 5 Epitopen
besser. Der Zusatz oben auf `nndist` ist **+0.007** — ein Fünftel der
Nachweisgrenze (0.03 bei n = 5, SE 0.05–0.10). **Das ist eine Nullmessung
und als solche zu berichten, nicht als Verbesserung.**

**Was trotzdem für die Kombination spricht**, als Varianz- statt
Mittelwertargument: `nndist` ist schwach auf NLV (0.645), wo die Struktur
stark ist (0.735), und stark auf TTD (0.719), wo sie versagt (0.558). Die
Kombination hebt das *schlechteste* Epitop von 0.645 auf 0.667. Bei einem
Macro-Mittel über **drei** private Epitope ist der Boden wichtiger als der
Mittelwert. Das ist **[entschieden]**, kein gemessener Gewinn.

**Zwei Dinge sind vor jeder Nutzung von `nndist` zu klären:**
gegen welche Referenzmenge die Organisatoren es berechnen (enthält sie die
gelabelten Public-TCRs, ist der Wert verzerrt und überträgt nicht auf die
privaten), und ob harte Regel 4 damit erfüllt ist. **[offen]**

Die Zahl **0.60** aus IMMREP25 ist kein Vergleich: sie stammt von der
*unseen-peptide*-Aufgabe, unsere ist leichter. Sie taugt als Untergrenze für
Fremdvergleiche, nicht als Messlatte.
