# NetTCRfold-1.0 — Eingabeformat, MSA-Wiederverwendung, AF3-Schema

Stand 18.10.2026. Zwei Quellen, bewusst getrennt gehalten:

- **(A)** die Dokumentation von `mnielLab/NetTCRfold-1.0` — was das Repo sagt
- **(B)** das, was wir an den echten Outputs der Betreuung auf `<cluster>` **gemessen**
  haben

Wo beides auseinandergeht, steht es dabei. Rate nichts aus (A) ab, wenn (B)
etwas anderes zeigt — (B) ist die Konfiguration, zu der unsere Records
homogen sein müssen.er

---

## (A) Was NetTCRfold erwartet

### Eingabe ist eine CSV, nicht JSON

Das ist der erste Punkt, an dem unsere Erwartung falsch war: NetTCRfold nimmt
**kein** AF3-JSON als Eingabe. Es nimmt eine CSV und *erzeugt* die
AF3-JSONs selbst, eine pro eindeutiger Kette, nach
`jsonFiles/json_msa_template/` (ein Ordner je Kette).

| Spalte | Pflicht | Bedeutung |
|---|---|---|
| `Epitope_aa` oder `peptide` | ja | das zu modellierende Peptid |
| `TRA_aa` | ja | TCRα, **variable-domain-getrimmt** |
| `TRB_aa` | ja | TCRβ, variable-domain-getrimmt |
| `MHCA_aa` | nein | MHCα variable Domäne; fehlt sie, wird sie aus `allele` abgeleitet |
| `allele` oder `HLA` | nein | Format `HLA-A*01:01` |
| `name` | nein | eindeutige ID je Datenpunkt |
| `pdb_id`, `A1`–`A3`, `B1`–`B3` | nein | optional |

**Bemerkenswert:** es gibt **keine B2M-Spalte**. Das Format ist auf vier
Ketten ausgelegt — eine unabhängige Stütze für unsere 4-Ketten-Festlegung,
die wir bisher nur mit Homogenität und Budget begründet hatten.

### Steuerung über `config.cfg`

Jeder Schritt wird mit `true`/`false` einzeln geschaltet, und jeder liest den
Output des vorigen von der Platte. Die Schritte sind also **getrennt
einreichbar**:

| Schalter | Schritt |
|---|---|
| `RUN_JSON_WITH_MSA_TEMPLATE_GENERATION` | AF3-JSON je Kette schreiben |
| `RUN_DATA_GENERATION_PIPELINE` | MSAs und Templates rechnen |
| `RUN_CUSTOM_JSON_GENERATION` | Ketten zum Komplex rekombinieren |
| `RUN_AF3_INFERENCE` | Strukturvorhersage |
| `COMPUTE_DOCKQ` | DockQ |
| `RUN_METRICS_COLLECTION` | Metriken sammeln |

| Parameter | Default | Bedeutung |
|---|---|---|
| `TEMPLATE_SELECTION_METHOD` | `onquery` | Liste aus `onquery` / `standard` |
| `MSA_TEMPLATE_COMBINATIONS` | `unpaired_onquery` | `<msaMode>_<templateMode>`; msaMode ∈ `unpaired`, `paired`, `full`, `no`; templateMode ∈ `onquery`, `standard`, `no` |
| `NUM_SEEDS` | **1** | Seeds je Datenpunkt |
| `NUM_DIFFUSION` | **5** | Diffusion-Samples je Seed |
| `SUFFIX_DATAGEN`, `SUFFIX_OUTPUT` | — | Suffixe für parallele Einstellungen |

Dazu Einzelskripte wie `runAF3_inference.sh`, das `NUM_SEEDS` und
`NUM_DIFFUSION` als Positionsargumente nimmt.

### ⚠ Für `Recycles` gibt es kein Flag

In der Dokumentation kommt **keine Recycle-Einstellung vor**. Unsere Annahme
„Recycles 10" ist damit **nicht belegt** und muss als `[offen]` geführt
werden — entweder ist es ein AF3-Default, der durchgereicht wird, oder es
steht in einer Datei, die wir nicht sehen. Nicht in die Arbeit schreiben,
ohne das zu klären.

---

## (B) Was wir an den echten Outputs gemessen haben

Quelle: `<STRUKTUREN>`,
Erzeuger `<betreuung>`, Lauf beendet 09.10.2026.

### Die Pipeline lief über Sarus, nicht Singularity

Aus einer Logdatei des Laufs:

```
AlphaFold3 resource:         <HOME-FREMD>/NetTCRfold-1.0/alphafold3_tcrpmhc
AlphaFold3 image:            load/library/af3tcrpmhc:1.0
AlphaFold3 model parameters: .../alphafold3_tcrpmhc/weights
AlphaFold3 database:         .../alphafold3_tcrpmhc/tcrpmhc_databases
Sarus image af3tcrpmhc:1.0 already staged on <knoten>
```

Alle vier Pfade liegen im Home-Verzeichnis der Betreuung und sind für
uns **nicht lesbar**. Auf `<cluster>` gibt es weder Singularity noch Apptainer,
nur `sarus` als Lmod-Modul.

### Die Datenbanken sind TCR/pMHC-vorgefiltert

Die tatsächlich aufgerufenen Suchen, aus demselben Log:

| Datei (Container: `/mnt/tcrpmhc_databases/`) | Tool | `--seq_limit` | Laufzeit |
|---|---|---|---|
| `uniref90.tcrmhc.fasta` | jackhmmer | 10 000 | 4.28 s |
| `uniprot.tcrmhc.fasta` | jackhmmer | 50 000 | 4.55 s |
| `mgnify.fasta` | jackhmmer | 5 000 | 0.035 s |
| `small_bfd.tcrmhc.fasta` | jackhmmer | 5 000 | 0.45 s |
| `pdb_seqres_tcrpmhc.txt` | hmmsearch | — | 0.57 s |

Das sind **nicht** die AF3-Standard-DBs (voll UniRef90 / MGnify / BFD),
sondern auf TCR/pMHC reduzierte Fassungen — der Mechanismus hinter dem
„> 70×"-Beschleunigungsbeleg. Eine Kette brauchte **4.73 s MSA + 0.82 s
Templates** und fand 8 587 unpaired / 12 225 paired Sequenzen sowie
4 Templates.

**Konsequenz für uns:** selbst mit Gewichten wäre ein eigener Lauf mit
vollen Standard-DBs eine *andere Konfiguration* — und damit nach der
Homogenitätsregel unbrauchbar für Records, die gegen die der Betreuung gerankt werden.

### MSA-Wiederverwendung: ja, pro Kette — und sie ist bezahlt

Das war die budgetkritische Frage. Antwort: **MSAs werden pro eindeutiger
Kette berechnet und sind wiederverwendbar.** Belege:

- Die Datenpipeline läuft **je Kette**, nicht je Komplex. Im Log:
  „Running data pipeline for chain D … took 5.70 seconds", danach
  „Skipping model inference" — Datenpipeline und Inferenz sind getrennte
  Schritte mit getrennten Schaltern.
- Auf dem Cluster liegen **4 449** MSA/Template-JSONs:
  2 206 TRA + 2 241 TRB + 2 MHCA. Das ist die Zahl *eindeutiger Ketten*,
  nicht die Zahl der Records (2 642).
- Nur **2 MHCA-MSAs** für alle 2 642 Records — HLA-A\*01:01 und
  HLA-A\*02:01. Genau die erwartete Wiederverwendung.

Zur ursprünglichen Vermutung, man könne „die Datenpipeline einmal pro Epitop
laufen lassen und nur die TCR-Ketten pro Record ergänzen": **so ist es schon
gebaut**, nur feiner — nicht pro Epitop, sondern pro eindeutiger Kette. Und
es ist bereits vollständig gerechnet. Für einen 5-Ketten-Lauf käme genau
**eine** zusätzliche MSA dazu, weil B2M in jedem Record dieselbe Sequenz
hätte.

### Das AF3-Eingabeschema, aus `_data.json` verifiziert

Pro Record eine Datei `<name>_data.json` (9.9 MB — sie enthält die MSAs):

```
name: <record-id:GILGFVFTL>      modelSeeds: [1, 2, 3]
sequences:
  protein  id=D  len=113  keys=[modifications, unpairedMsa, pairedMsa, templates]
  protein  id=E  len=112  keys=[modifications, unpairedMsa, pairedMsa, templates]
  protein  id=C  len=9    keys=[modifications, unpairedMsa, pairedMsa, templates, description]
  protein  id=A  len=175  keys=[modifications, unpairedMsa, pairedMsa, templates]
```

Kettenbelegung, **verifiziert** statt angenommen:

| Chain | Inhalt | Länge im Beispiel |
|---|---|---|
| `A` | MHCα | 175 |
| `C` | Peptid (trägt `description`) | 9 |
| `D` | TCRα | 113 |
| `E` | TCRβ | 112 |

Kein B2M → **4 Ketten**, deckt sich mit (A) und mit unserer Festlegung.
`modelSeeds: [1, 2, 3]` → **3 Seeds**, ebenfalls bestätigt.

### Ausgabe je Record

```
<name>/
  <name>_confidences.json          1.4 MB
  <name>_data.json                 9.9 MB
  <name>_model.cif
  <name>_ranking_scores.csv
  <name>_summary_confidences.json
  af3_extended_metrics.csv
  TERMS_OF_USE.md
  seed-1_sample-0/  seed-2_sample-0/  seed-3_sample-0/
      <name>_seed-N_sample-0_confidences.json
      <name>_seed-N_sample-0_model.cif
      <name>_seed-N_sample-0_summary_confidences.json
```

`confidences.json` enthält (Beispiel mit 409 Tokens, 3 289 Atomen):

| Feld | Form |
|---|---|
| `pae` | 409 × 409, **tokenweise** |
| `token_chain_ids`, `token_res_ids` | 409 |
| `atom_plddts`, `atom_chain_ids` | 3 289 |
| `contact_probs` | 409 × 409 |

**Wichtig für den Scorer:** 409 = 175 + 9 + 113 + 112, Tokens entsprechen
also 1:1 den Residuen. Aber **Koordinaten stehen hier nicht drin** — die
8-Å-Interface-Definition braucht die `model.cif`. Dort ist
`B_iso_or_equiv` der pLDDT, woraus sich der CDR3-pLDDT je Residuum ergibt.

Die Arrays in `summary_confidences.json` (`chain_iptm`, `chain_pair_iptm`,
`chain_pair_pae_min`, `chain_ptm`) sind **alphabetisch nach Chain-ID**
indexiert, also `[A, C, D, E]`. Belegt über
`chain_ptm = [0.93, 0.03, 0.88, 0.91]`: nur das 9-Residuen-Peptid kann ein
pTM von 0.03 haben, und es steht an Position 1 — dort, wo `C` liegt.

Unser Scorer verlässt sich trotzdem **nicht** auf diese Reihenfolge, sondern
identifiziert die Ketten pro Record über Sequenzgleichheit mit dem Epitop und
über das Vorkommen von CDR3α/CDR3β. Schlägt das fehl, wird der Record mit
Grund übersprungen statt stillschweigend falsch zugeordnet. Auf 2 034 echten
Records trat kein einziger Fehlschlag auf.

### `collected_af3metrics.csv` — eine Zeile je Record und Seed

7 927 Zeilen = 2 642 × 3 + Header, 19 Spalten:

```
pdb_id, seed, sample, sample_name, af_confidence, chain_iptm,
chain_pair_iptm, chain_pair_pae_min, chain_ptm, iptm, ptm, mean_plddt,
is_interface, plddt_cdrpep, dockq, cdr_metric_mean_chain, ipsae,
ipsae_d0chn, ipsae_d0dom
```

Zwei Fallen beim Einlesen:

1. Die verschachtelten Spalten (`ipsae*`, `chain_pair_*`, `is_interface`)
   sind **Python-Literale**, kein JSON: einfache Anführungszeichen und bares
   `nan`. `json.loads` scheitert. Und `ast.literal_eval` scheitert ebenfalls,
   wenn man `nan` naiv durch `float('nan')` ersetzt — das ist ein
   Funktionsaufruf und damit kein Literal. Wir ersetzen `nan` auf
   Wortgrenzen durch `None`.
2. `dockq` ist leer. `COMPUTE_DOCKQ` lief offenbar nicht — für uns
   unerheblich, es gibt keine Referenzstrukturen.

Der Cutoff der `ipsae`-Spalten ist **nicht dokumentiert**. Die angefragten
10 Å und 15 Å lassen sich daraus also nicht auseinanderhalten; wir nehmen
`ipsae_d0dom` wie vorliegend und führen den Cutoff als `[offen]`. Selbst
neu zu rechnen wäre möglich (PAE + Koordinaten liegen vor), aber eine
eigenständige Reimplementierung — und `ipsae_d0dom` ist bereits die beste
Einzelmetrik in unserer LOEO.
