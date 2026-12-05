# Was in der öffentlichen Fassung fehlt

Dieses Repo ist der veröffentlichte Stand einer ZHAW-Projektarbeit. Das
Arbeitsrepo ist privat geblieben. Hier ist entfernt oder ersetzt, was nicht
uns gehört: fremde Infrastruktur, fremde Namen, fremde Kennzahlen und alles,
woraus sich Datensätze rekonstruieren liessen.

Der Zweck dieser Datei ist Nachvollziehbarkeit: ein Platzhalter im Text ist
eine bewusste Auslassung, kein Flüchtigkeitsfehler.

## Ganz entfernte Dateien

| Datei | Grund |
|---|---|
| `CLUSTER_STATUS.md` | Bestandsaufnahme eines ZHAW-HPC-Clusters: Verzeichnislayout, Dateirechte, Gruppen, Accountabfragen. Fremde Infrastruktur, in jeder Zeile. Verweise darauf stehen noch in anderen Dokumenten |
| `docs/DEBRIEF_NACHBAU.md`, `docs/ergebnisse_debrief_nachbau.csv` | Nachbau von sechs Verfahren aus einem geschlossenen Debrief-Meeting von elf Teams, mit deren **privaten** Kennzahlen. Fremde Zahlen aus einer nicht öffentlichen Runde. Was ohne sie auskommt, steht in `docs/VERSUCHSHISTORIE.md`, Abschnitt 13 |
| `docs/figures/abb13_geometrie.png` | Ein Panel der Abbildung ist ein Streudiagramm mit **einem Punkt je Record**, eingefärbt nach TCRvdb-Label. Das sind Record-Level-Daten samt Label, auch ohne IDs. Die zugehörigen Zahlen stehen als Aggregat in `docs/ergebnisse_geometrie*.csv` |
| `IMMREP26_Vorgehen_kurz.pdf`, `IMMREP26_Ablaufdiagramm.pdf` | Ihr Inhalt war mit den vorhandenen Werkzeugen nicht auf vertrauliche Stellen prüfbar. Nicht geprüft heisst nicht veröffentlicht. Inhaltlich deckt `VORGEHEN.md` dasselbe ab |
| `.idea/` | Editorkonfiguration, mit lokalen Pfaden |

## Ersetzte Angaben

Platzhalter in spitzen Klammern stehen für entfernte Angaben:

| Platzhalter | war |
|---|---|
| `<cluster>` | Name des ZHAW-Clusters |
| `<knoten>` | Name eines Rechenknotens |
| `<gruppe>`, `<gruppe-fremd>` | Unix-Gruppen des Clusters |
| `<slurm-account>` | Slurm-Abrechnungskonto |
| `<PROJEKT>`, `<ARBEIT>`, `<STRUKTUREN>`, `<arbeitsverzeichnis>` | absolute Projekt- und Arbeitspfade |
| `<PROJEKT-FREMD>`, `<HOME-FREMD>`, `<betreuung>` | Verzeichnisse und Konto Dritter, für uns nicht lesbar |
| `<daten>` | lokale Datenverzeichnisse, auch in den Metadaten der `results/*.json` — dort standen die Benutzernamen beider Autoren |
| `<record-id:EPITOP>` | ID eines Testset-Records, Form `Platte_Well_Index_Epitop` |
| `<CDR3>` | eine CDR3-Aminosäuresequenz aus dem Testset |

Hostname, Login, Home-Verzeichnis und die Studierendengruppe des Clusters
kommen im Text nicht mehr vor, weil die Datei, in der sie standen, ganz
entfernt ist. In den Cluster-Skripten unter `jobs/` und in
`scripts/sync_cluster_data.sh` sind die Pfade durch Umgebungsvariablen
ersetzt (`ARBEIT`, `STRUKTUREN`, `PROJEKT`, `CLUSTER_HOST`); die Skripte
brechen ohne sie mit einer Meldung ab, statt mit falschen Pfaden zu laufen.
Das Abrechnungskonto in den `#SBATCH`-Zeilen steht auf `CHANGEME`.

Die **Epitopsequenzen** sind absichtlich stehen geblieben. Sie sind seit
Jahren publiziert, stehen in der Wettbewerbsbeschreibung und in der
zugehörigen Publikation; ohne sie wäre keine Zeile der Auswertung mehr
lesbar.

## Namen

Die Namen der betreuenden Personen sind durch „die Betreuung" ersetzt. Beim
Leaderboard sind die öffentlich einsehbaren Teamnamen fremder Teams stehen
geblieben; beim Team der Betreuung sind zusätzlich Rang, Score und
Einreichungsdatum vergröbert, weil diese drei Angaben auf dem öffentlichen
Leaderboard direkt zum Klarnamen führen.

**Vollständig anonym ist das nicht.** Wer das Projekt kennt, erkennt die
Rolle. Entfernt ist, was einem fremden Leser den Namen frei Haus liefert —
nicht mehr.

## Daten

Es liegen **keine** Record-Level-Daten im Repo, und es gibt keinen Weg, sie
aus dem Code zu lesen:

- Alle Python-Skripte nehmen Datenpfade als Argument. Kein Datensatz ist
  einkompiliert.
- Versioniert sind nur Aggregate: `docs/ergebnisse_*.csv` und
  `results/*.json` enthalten Kennzahlen je Modell, Feature oder Epitop —
  keine Record-IDs, keine Sequenzen, keine Labels je Record.
- Die `results/*.json` enthalten unter `coef_per_fold` die gefitteten
  Koeffizienten der logistischen Regression je LOEO-Fold, also drei bis
  siebzig Zahlen pro Lauf. Sie sind Teil des Ergebnisses und gehören
  veröffentlicht; Labels lassen sich daraus nicht rekonstruieren.
- Die Testsuite läuft gegen fabrizierte AF3-Outputs
  (`tests/synthetic_af3.py`). Die CDR3-artigen Sequenzen in den Tests sind
  erfunden und als solche erkennbar.
- `.gitignore` schliesst `*.csv` grundsätzlich aus; freigegeben sind nur die
  genannten Aggregatpfade.

Grund: TCRvdb untersagt die Weiterverbreitung seiner Daten ohne Erlaubnis der
Autoren, und für die AlphaFold-3-Outputs gelten die AF3-Output-Terms. Die
Rohdaten sind bei den Quellen zu beziehen:

- TCRvdb — Messemaker, Kwee et al., *Immunity* 59:2775–2788,
  DOI `10.1016/j.immuni.2026.09.007`, Daten auf Zenodo
  `10.5281/zenodo.18324503`
- VDJdb — `github.com/antigenomics/vdjdb-db`
- IMMREP26-Testset — über die Kaggle-Wettbewerbsseite
- NetTCRfold-1.0 — `github.com/mnielLab/NetTCRfold-1.0`

## Die Abbildungen

Die verbleibenden zwölf Diagramme unter `docs/figures/` zeigen Kennzahlen je
Feature, Modell oder Epitop. `abb1` bis `abb8` entstehen mit
`scripts/make_figures.py` allein aus den Aggregattabellen in `docs/` und sind
damit reproduzierbar; `abb9` bis `abb12` stammen aus den Auswertungsskripten
(`rtr_residual.py`, `minimax_stacking.py`, `mixweight_epitope.py`,
`diagnostik.py`), die Record-Level-Eingaben brauchen — ihre Ausgabe ist
aggregiert, die Eingabe liegt hier nicht. Jede der zwölf ist einzeln
angesehen worden. `abb13` ist entfernt, siehe oben.
