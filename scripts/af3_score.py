#!/usr/bin/env python3
"""Scorer fuer NetTCRfold-/AF3-Outputs — Stufe A1/D9.

Liest fertige AF3-Vorhersagen und erzeugt pro Record eine Zeile im
Vertragsschema mit Johannes' tcrdist-Spur:

    record_id, epitope, score, <je eine Spalte pro Zusatzmetrik>

Dieses Schema wird nicht eigenmaechtig geaendert.

Primaermetrik
-------------
AF3-PTI-PAE = 31 - mean(Peptid:TCR-Interface-PAE), Interface = Reste mit
mindestens einem Schweratom < 8 A von einem Peptid-Schweratom (Woods et al.,
bioRxiv 2026.06.02.729478).

Intern wird **roh** gerechnet (Spalten `pae_iface_*`, kleiner = besser). Die
Spalte `score` traegt die gedrehte Fassung `31 - x`, damit der Vertrag
"groesser = besser" haelt. Die Konstante 31 ist der PAE-Maximalwert
(max_predicted_aligned_error = 31.75 A, 64 Bins a 0.5 A) und wegen strenger
Monotonie fuer eine Rangmetrik wie AUC_0.1 ein No-op — siehe ENTSCHEIDUNGEN.md,
"Die Konstante 31 in AF3-PTI-PAE ist ein No-op".

Aufspaltung nach Peptid:TCRalpha und Peptid:TCRbeta gemaess E6. Beide Werte
stehen als eigene Spalten, nicht nur vereinigt.

Zwei Interface-Definitionen, die NIE gemischt werden
----------------------------------------------------
- 8 A (Woods et al.) fuer die Interface-PAE. Das ist die hier berechnete.
- 5 A Schweratomabstand (NetTCRfold) fuer `ipSAE_d0dom`. Diese Werte werden
  **nicht** neu berechnet, sondern aus `collected_af3metrics.csv`
  uebernommen, wo sie mit der Definition ihrer Quelle vorliegen.

Asymmetrie — entschieden am 20.10.2026 (E16, loest K4 auf)
----------------------------------------------------------
PAE ist richtungsabhaengig. Die Regel in ENTSCHEIDUNGEN.md lautete woertlich
"pro Kettenpaar das Maximum beider Richtungen, fuer die kombinierte
TCR-Metrik das Maximum ueber TCRalpha/TCRbeta". Diese Formulierung stammt
aus dem **ipSAE**-Kontext, wo hoch = gut. Bei PAE ist hoch = schlecht,
"Maximum" waehlt dort also den *schlechteren* Wert.

**Festlegung: wir uebertragen die Bedeutung, nicht das Wort.** Gemeint ist
"der guenstigere der beiden Werte", und das ist bei PAE das Minimum. Default
ist deshalb `--asym min` und `--tcr-combine min`. Die woertliche Fassung
bleibt als `max` erreichbar.

Vorbehalt, der dazugehoert: fuer die woertliche Fassung (`max`) lagen am
20.10. bereits LOEO-Zahlen vom 18.10. vor, fuer `min` nicht. Die Wahl ist
also **nicht** blind getroffen — sie ist aber auch nicht nach Sichtung
optimiert, weil die Gegenvariante ungerechnet war und wir sie unabhaengig
vom Ergebnis beibehalten. Beide Varianten laufen in M1 zum Vergleich mit,
und der Vergleich ist deskriptiv, nicht auswaehlend.

Kettenzuordnung
---------------
Wird pro Record **verifiziert**, nicht aus der Konvention A/C/D/E geraten:
Peptidkette ueber Sequenzgleichheit mit `epitope_aa`, TCR-Ketten ueber
Vorkommen von CDR3alpha (`A3`) bzw. CDR3beta (`B3`). Schlaegt das fehl,
wird der Record mit Grund uebersprungen und am Ende gemeldet.

Seed-Aggregation
----------------
E8 (Fassung 15.10. abends): `max` ueber die Seeds nach der Primaermetrik
primaer, `mean` als vorregistrierte Alternative. Die Toolstack-Tabelle in
ENTSCHEIDUNGEN.md nennt noch `mean` primaer und `best-by-CDR3-pLDDT` als
Alternative; E8 ist die spaetere Festlegung und gewinnt. Alle drei Varianten
sind implementiert (`--seed-agg`), damit M1 sie in der LOEO vergleichen
kann. `best_cdr3plddt` waehlt die Pose mit dem hoechsten CDR3-pLDDT, nicht
nach dem AF3-Ranking-Score.
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import math
import os
import re
import sys
from collections import defaultdict

try:
    import numpy as np
except ImportError:
    sys.exit("numpy fehlt. Lokal: pip install numpy. Auf <cluster>: module load uv")

# PAE-Maximalwert aus dem letzten AlphaFold-PAE-Bin (max_predicted_aligned_error
# = 31.75 A, gerundet auf 31 wie bei Woods et al.).
PAE_MAX = 31.0

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}


# --------------------------------------------------------------------------
# mmCIF
# --------------------------------------------------------------------------
def parse_cif_atoms(path):
    """Liest den _atom_site-Loop einer AF3-mmCIF.

    Rueckgabe: dict mit numpy-Arrays chain, res_id, res_name, atom_name,
    element, xyz, bfac. B_iso_or_equiv ist bei AF3 der pLDDT.

    Spaltenindizes werden aus dem Loop-Header gelesen, nicht angenommen.
    """
    cols = {}
    rows = []
    in_loop = False
    header_done = False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                if not in_loop:
                    in_loop = True
                cols[s.split(".", 1)[1]] = len(cols)
                continue
            if in_loop and not header_done:
                if s.startswith(("ATOM", "HETATM")):
                    header_done = True
                else:
                    continue
            if header_done:
                if s.startswith(("ATOM", "HETATM")):
                    rows.append(s.split())
                elif s in ("#", "") or s.startswith("loop_") or s.startswith("_"):
                    break
    if not rows:
        raise ValueError(f"keine ATOM-Zeilen in {path}")

    def col(*names, required=True):
        for n in names:
            if n in cols:
                return cols[n]
        if required:
            raise ValueError(f"Spalte {names} fehlt in {path}; vorhanden: {list(cols)}")
        return None

    # auth_* ist die Nummerierung, auf die sich die confidences.json bezieht;
    # label_* nur als Rueckfall.
    i_chain = col("auth_asym_id", "label_asym_id")
    i_res = col("auth_seq_id", "label_seq_id")
    i_resn = col("label_comp_id", "auth_comp_id")
    i_atom = col("label_atom_id", "auth_atom_id")
    i_elem = col("type_symbol", required=False)
    i_x, i_y, i_z = col("Cartn_x"), col("Cartn_y"), col("Cartn_z")
    i_b = col("B_iso_or_equiv", required=False)

    n = len(rows)
    out = {
        "chain": np.empty(n, dtype=object),
        "res_id": np.empty(n, dtype=np.int64),
        "res_name": np.empty(n, dtype=object),
        "atom_name": np.empty(n, dtype=object),
        "element": np.empty(n, dtype=object),
        "xyz": np.empty((n, 3), dtype=np.float64),
        "bfac": np.zeros(n, dtype=np.float64),
    }
    for k, r in enumerate(rows):
        out["chain"][k] = r[i_chain]
        out["res_id"][k] = int(r[i_res])
        out["res_name"][k] = r[i_resn]
        out["atom_name"][k] = r[i_atom].strip('"')
        out["element"][k] = r[i_elem] if i_elem is not None else ""
        out["xyz"][k] = (float(r[i_x]), float(r[i_y]), float(r[i_z]))
        if i_b is not None:
            out["bfac"][k] = float(r[i_b])
    return out


def chain_sequences(atoms):
    """Pro Kette die Aminosaeuresequenz in Residuenreihenfolge."""
    seen = defaultdict(dict)
    for ch, rid, rn in zip(atoms["chain"], atoms["res_id"], atoms["res_name"]):
        seen[ch].setdefault(rid, rn)
    seqs, res_order = {}, {}
    for ch, d in seen.items():
        ids = sorted(d)
        seqs[ch] = "".join(AA3TO1.get(d[i], "X") for i in ids)
        res_order[ch] = ids
    return seqs, res_order


def residue_plddt(atoms):
    """Mittlerer pLDDT je (Kette, Residuum) aus den B-Faktoren."""
    acc = defaultdict(list)
    for ch, rid, b in zip(atoms["chain"], atoms["res_id"], atoms["bfac"]):
        acc[(ch, int(rid))].append(b)
    return {k: float(np.mean(v)) for k, v in acc.items()}


# --------------------------------------------------------------------------
# Ketten identifizieren — verifiziert, nicht geraten
# --------------------------------------------------------------------------
def identify_chains(seqs, epitope, cdr3a, cdr3b):
    """Ordnet Chain-IDs den Rollen zu. Wirft bei Mehrdeutigkeit."""
    pep = [c for c, s in seqs.items() if s == epitope]
    if not pep:
        pep = [c for c, s in seqs.items() if len(s) == len(epitope)]
        if len(pep) != 1:
            raise ValueError(
                f"Peptidkette nicht identifizierbar (Epitop {epitope!r}, "
                f"Ketten {{{', '.join(f'{c}:{len(s)}' for c, s in seqs.items())}}})"
            )
    if len(pep) != 1:
        raise ValueError(f"Peptidsequenz mehrfach vorhanden: {pep}")
    pep = pep[0]

    def find(cdr3, label):
        if not cdr3:
            raise ValueError(f"{label} fehlt in der Recordtabelle")
        hit = [c for c, s in seqs.items() if c != pep and cdr3 in s]
        if len(hit) != 1:
            raise ValueError(f"{label} {cdr3!r} passt auf {len(hit)} Ketten {hit}")
        return hit[0]

    tra = find(cdr3a, "CDR3alpha (A3)")
    trb = find(cdr3b, "CDR3beta (B3)")
    if tra == trb:
        raise ValueError("CDR3alpha und CDR3beta auf derselben Kette")
    mhc = [c for c in seqs if c not in (pep, tra, trb)]
    return {"peptide": pep, "tra": tra, "trb": trb, "mhc": mhc}


# --------------------------------------------------------------------------
# Interface-PAE
# --------------------------------------------------------------------------
def interface_residues(atoms, chain_a, chain_b, cutoff, heavy_only=True):
    """Residuen beider Ketten mit Atomabstand < cutoff zur anderen Kette."""
    sel_a = atoms["chain"] == chain_a
    sel_b = atoms["chain"] == chain_b
    if heavy_only:
        is_h = atoms["element"] == "H"
        sel_a &= ~is_h
        sel_b &= ~is_h
    if not sel_a.any() or not sel_b.any():
        return set(), set()
    xa, xb = atoms["xyz"][sel_a], atoms["xyz"][sel_b]
    ra = atoms["res_id"][sel_a]
    rb = atoms["res_id"][sel_b]
    # (na, nb) Distanzmatrix; Ketten sind klein (<1000 Atome), das ist billig.
    d2 = ((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1)
    close = d2 < cutoff * cutoff
    return set(ra[close.any(axis=1)].tolist()), set(rb[close.any(axis=0)].tolist())


def token_index(conf):
    """(chain, res_id) -> Tokenindex."""
    idx = {}
    for i, (c, r) in enumerate(zip(conf["token_chain_ids"], conf["token_res_ids"])):
        idx[(c, int(r))] = i
    return idx


def mean_pae_block(pae, tidx, chain_i, res_i, chain_j, res_j, asym):
    """Mittlere PAE zwischen zwei Residuenmengen, beide Richtungen kombiniert.

    Rueckgabe (value, n_pairs). Leeres Interface -> (nan, 0).
    """
    ii = [tidx[(chain_i, r)] for r in sorted(res_i) if (chain_i, r) in tidx]
    jj = [tidx[(chain_j, r)] for r in sorted(res_j) if (chain_j, r) in tidx]
    if not ii or not jj:
        return float("nan"), 0
    a = pae[np.ix_(ii, jj)].mean()   # Richtung i -> j
    b = pae[np.ix_(jj, ii)].mean()   # Richtung j -> i
    if asym == "max":
        v = max(a, b)
    elif asym == "min":
        v = min(a, b)
    elif asym == "mean":
        v = 0.5 * (a + b)
    else:
        raise ValueError(asym)
    return float(v), len(ii) * len(jj)


def combine(vals, how):
    vals = [v for v in vals if v is not None and not math.isnan(v)]
    if not vals:
        return float("nan")
    if how == "max":
        return max(vals)
    if how == "min":
        return min(vals)
    if how == "mean":
        return sum(vals) / len(vals)
    raise ValueError(how)


# --------------------------------------------------------------------------
# ein Seed
# --------------------------------------------------------------------------
def score_seed(cif_path, conf_path, rec, cutoff, asym, tcr_combine):
    atoms = parse_cif_atoms(cif_path)
    with open(conf_path) as fh:
        conf = json.load(fh)
    pae = np.asarray(conf["pae"], dtype=np.float64)
    if pae.shape[0] != len(conf["token_chain_ids"]):
        raise ValueError(
            f"pae {pae.shape} passt nicht zu {len(conf['token_chain_ids'])} Tokens"
        )

    seqs, _ = chain_sequences(atoms)
    roles = identify_chains(seqs, rec["epitope_aa"], rec.get("A3"), rec.get("B3"))
    tidx = token_index(conf)
    pep = roles["peptide"]

    # mhc kommt mit in die Karte: `minpae_paper_pmhc` braucht die Kette, und
    # `chain_order` braucht alle Chain-IDs in alphabetischer Reihenfolge,
    # weil `chain_pair_pae_min` eine positionelle Matrix ist.
    parts = [f"{k}={v}" for k, v in roles.items() if k != "mhc"]
    if roles["mhc"]:
        parts.append("mhc=" + roles["mhc"][0])
    parts.append("order=" + ",".join(sorted(seqs)))
    out = {"chain_map": "|".join(parts)}
    per_tcr = {}
    for role, key in (("tra", "alpha"), ("trb", "beta")):
        ch = roles[role]
        pep_if, tcr_if = interface_residues(atoms, pep, ch, cutoff)
        val, npairs = mean_pae_block(pae, tidx, pep, pep_if, ch, tcr_if, asym)
        per_tcr[key] = val
        out[f"pae_iface_{key}"] = val
        out[f"n_iface_res_{key}"] = len(tcr_if)
        out[f"n_iface_pairs_{key}"] = npairs
    out["pae_iface_tcr"] = combine(list(per_tcr.values()), tcr_combine)

    # CDR3-pLDDT (Seed-Auswahl, nicht AF3-Ranking-Score)
    rp = residue_plddt(atoms)
    for role, key, cdr3 in (("tra", "alpha", rec.get("A3")),
                            ("trb", "beta", rec.get("B3"))):
        ch = roles[role]
        seq = seqs[ch]
        pos = seq.find(cdr3) if cdr3 else -1
        if pos < 0:
            out[f"cdr3_plddt_{key}"] = float("nan")
            continue
        ids = sorted({int(r) for c, r in rp if c == ch})
        sel = ids[pos:pos + len(cdr3)]
        out[f"cdr3_plddt_{key}"] = float(np.mean([rp[(ch, r)] for r in sel]))
    out["cdr3_plddt"] = combine(
        [out.get("cdr3_plddt_alpha"), out.get("cdr3_plddt_beta")], "mean"
    )
    out["mean_plddt_model"] = float(np.mean(atoms["bfac"]))
    return out


# --------------------------------------------------------------------------
# Zusatzmetriken aus collected_af3metrics.csv
# --------------------------------------------------------------------------
_NAN_TOKEN = re.compile(r"\b(nan|inf|-inf|NaN|Infinity)\b")


def _lit(cell):
    """Python-Dict/Listen-Literale aus der Metrik-CSV.

    Kein json.loads: die Zellen nutzen einfache Anfuehrungszeichen und bares
    `nan`. Auch kein literal_eval auf `float('nan')` — das ist ein
    Funktionsaufruf und damit kein Literal, literal_eval lehnt es ab. Bare
    `nan` werden deshalb zu `None`; fehlende Werte und nan sind fuer uns
    dasselbe, und die Aufrufer behandeln None ohnehin als fehlend.

    Die Ersetzung laeuft auf Wortgrenzen, damit ein `nan` innerhalb eines
    Schluesselstrings nicht zerstoert wird.
    """
    if cell is None or cell == "":
        return None
    try:
        return ast.literal_eval(_NAN_TOKEN.sub("None", cell))
    except (ValueError, SyntaxError):
        return None


def load_extended_metrics(path):
    """sample_name/seed -> Zeile. Gibt {} zurueck, wenn die Datei fehlt."""
    if not path or not os.path.exists(path):
        return {}
    by = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            by.setdefault(row["pdb_id"], {})[str(row["seed"])] = row
    return by


def pick_pair(obj, a, b, how="max", chain_order=None):
    """Wert fuer das Kettenpaar (a,b), beide Richtungen nach `how` kombiniert.

    Die Metriktabelle nutzt **zwei verschiedene Formate**, und das war am
    20.10.2026 ein stiller Fehler: `ipsae*` sind Dicts mit Kettenbuchstaben
    als Schluessel, `chain_pair_pae_min` und `chain_pair_iptm` dagegen
    **positionelle Matrizen** (Liste von Listen), indexiert in der
    alphabetischen Reihenfolge der Chain-IDs. Die alte Fassung akzeptierte
    nur Dicts und lieferte fuer `chain_pair_pae_min` deshalb durchgaengig
    `nan` — die Spalte war in allen Score-Dateien leer, ohne Fehlermeldung.

    `chain_order` ist die alphabetisch sortierte Liste der Chain-IDs des
    Records; fehlt sie, kann eine Matrix nicht aufgeloest werden.
    """
    if isinstance(obj, dict):
        def get(x, y):
            v = obj.get(x, {})
            return v[y] if isinstance(v, dict) and y in v else None
    elif isinstance(obj, (list, tuple)):
        if not chain_order:
            return float("nan")
        idx = {c: i for i, c in enumerate(chain_order)}

        def get(x, y):
            i, j = idx.get(x), idx.get(y)
            if i is None or j is None or i >= len(obj):
                return None
            row = obj[i]
            if not isinstance(row, (list, tuple)) or j >= len(row):
                return None
            return row[j]
    else:
        return float("nan")

    vals = []
    for x, y in ((a, b), (b, a)):
        raw = get(x, y)
        if raw is None:
            continue
        try:
            f = float(raw)
        except (TypeError, ValueError):
            continue
        if not math.isnan(f):
            vals.append(f)
    return combine(vals, how)


# --------------------------------------------------------------------------
# ein Record
# --------------------------------------------------------------------------
def score_record(root, rec, args, ext):
    name = rec["name"]
    rdir = os.path.join(root, name)
    seeds = sorted(
        d for d in os.listdir(rdir) if d.startswith("seed-") and "_sample-" in d
    ) if os.path.isdir(rdir) else []
    if not seeds:
        return None, "kein seed-*_sample-*-Verzeichnis"

    rows = []
    for sd in seeds:
        stem = f"{name}_{sd}"
        cif = os.path.join(rdir, sd, f"{stem}_model.cif")
        conf = os.path.join(rdir, sd, f"{stem}_confidences.json")
        if not (os.path.exists(cif) and os.path.exists(conf)):
            return None, f"{sd}: model.cif oder confidences.json fehlt"
        try:
            r = score_seed(cif, conf, rec, args.interface_cutoff,
                           args.asym, args.tcr_combine)
        except Exception as exc:  # pro Record melden, nicht alles abbrechen
            return None, f"{sd}: {type(exc).__name__}: {exc}"
        r["seed"] = sd.split("_")[0].replace("seed-", "")
        rows.append(r)

    # Seed-Aggregation
    prim = "pae_iface_tcr"
    if args.seed_agg == "max":
        # "beste Pose nach der Primaermetrik" — PAE ist kleiner=besser,
        # also das Minimum des rohen Wertes (= max des gedrehten Scores).
        best = min(rows, key=lambda r: (math.isnan(r[prim]), r[prim]))
        agg = dict(best)
        agg["seed_selected"] = best["seed"]
    elif args.seed_agg == "best_cdr3plddt":
        best = max(rows, key=lambda r: (not math.isnan(r.get("cdr3_plddt", float("nan"))),
                                        r.get("cdr3_plddt", float("nan"))))
        agg = dict(best)
        agg["seed_selected"] = best["seed"]
    elif args.seed_agg == "mean":
        agg = {"seed_selected": "mean"}
        keys = [k for k in rows[0] if isinstance(rows[0][k], float)]
        for k in keys:
            agg[k] = combine([r[k] for r in rows], "mean")
        agg["chain_map"] = rows[0]["chain_map"]
        for k in rows[0]:
            if k.startswith("n_iface"):
                agg[k] = float(np.mean([r[k] for r in rows]))
    else:
        raise ValueError(args.seed_agg)
    agg["n_seeds"] = len(rows)
    # Spread nur ueber Seeds mit definiertem Interface. Ein einzelner Seed
    # ohne Interface (nan) darf die Streuung nicht unbrauchbar machen —
    # dass er fehlt, steht separat in n_seeds_valid.
    finite = [r[prim] for r in rows if not math.isnan(r[prim])]
    agg["n_seeds_valid"] = len(finite)
    agg["seed_pae_spread"] = (max(finite) - min(finite)) if len(finite) > 1 else 0.0

    # Zusatzmetriken: aus der vorhandenen CSV uebernehmen, nicht neu rechnen.
    # Die Kettenbelegung dafuer stammt aus der verifizierten Zuordnung.
    cmap = dict(p.split("=") for p in agg["chain_map"].split("|"))
    chain_order = cmap.pop("order", "").split(",") if cmap.get("order") else None
    seed_key = agg["seed_selected"] if agg["seed_selected"] != "mean" else None
    erows = ext.get(name, {})
    if erows:
        picks = [erows[seed_key]] if seed_key and seed_key in erows else list(erows.values())
        for label, col, how in (
            ("ipsae_d0dom", "ipsae_d0dom", "max"),
            ("ipsae_d0chn", "ipsae_d0chn", "max"),
            ("ipsae", "ipsae", "max"),
            ("chain_pair_pae_min", "chain_pair_pae_min", "min"),
            # Korrigiert 23.10.2026: `cdr_metric_mean_chain` ist ein **Dict**
            # mit Kettenbuchstaben, wurde aber unten mit float() gelesen und
            # war deshalb in jeder Score-Datei leer — dieselbe stille
            # nan-Falle wie bei `chain_pair_pae_min` (K8). Gehoert hierher.
            ("cdr_metric", "cdr_metric_mean_chain", "min"),
            ("chain_pair_iptm", "chain_pair_iptm", "max"),
        ):
            for key, ch in (("alpha", cmap["tra"]), ("beta", cmap["trb"])):
                vals = [pick_pair(_lit(p.get(col)), cmap["peptide"], ch, how,
                                  chain_order)
                        for p in picks]
                agg[f"{label}_{key}"] = combine(vals, "mean")

        # min-PAE der Publikation (Messemaker et al., Immunity 59:2775-2788):
        # "minimum chain_pair_pae_min score across the TCRalpha-pMHC and
        # TCRbeta-pMHC interfaces". Roh gerechnet, klein = gut; die
        # Publikation invertiert ("inverse min-PAE"), was fuer eine
        # Rangmetrik ein No-op ist (siehe "Die Konstante 31").
        #
        # ACHTUNG, zwei dokumentierte Abweichungen:
        #  1. "pMHC" ist im Text nicht eindeutig — dieselbe Legende schreibt
        #     einmal "TCRalpha-peptide", einmal "TCRalpha-pMHC". Wir rechnen
        #     **beide**: `minpae_paper` nur gegen das Peptid,
        #     `minpae_paper_pmhc` zusaetzlich gegen die MHC-Kette.
        #  2. Die Publikation modelliert **fuenf** Ketten inklusive B2M, wir
        #     vier (E2). PAE ist ueber den gesamten Tokensatz normalisiert,
        #     unsere Zahl ist also eine **Annaeherung**, keine Replikation.
        pep, tra, trb = cmap["peptide"], cmap["tra"], cmap["trb"]
        mhc = cmap.get("mhc")
        for label, partners in (("minpae_paper", (pep,)),
                                ("minpae_paper_pmhc",
                                 tuple(c for c in (pep, mhc) if c))):
            per_seed = []
            for p in picks:
                obj = _lit(p.get("chain_pair_pae_min"))
                cand = [pick_pair(obj, q, ch, "min", chain_order)
                        for ch in (tra, trb) for q in partners]
                cand = [v for v in cand if not math.isnan(v)]
                per_seed.append(min(cand) if cand else float("nan"))
            agg[label] = combine(per_seed, "mean")
        for label in ("af_confidence", "iptm", "ptm", "plddt_cdrpep",
                      "mean_plddt"):
            vals = []
            for p in picks:
                try:
                    vals.append(float(p.get(label, "")))
                except (TypeError, ValueError):
                    pass
            agg[label] = combine(vals, "mean")

    # Vertragsspalten
    agg["record_id"] = name
    agg["epitope"] = rec["epitope_aa"]
    raw = agg.get(prim, float("nan"))
    agg["score"] = float("nan") if math.isnan(raw) else PAE_MAX - raw
    return agg, None


# --------------------------------------------------------------------------
CONTRACT = ["record_id", "epitope", "score"]
EXTRAS = [
    "pae_iface_alpha", "pae_iface_beta", "pae_iface_tcr",
    "ipsae_d0dom_alpha", "ipsae_d0dom_beta",
    "ipsae_d0chn_alpha", "ipsae_d0chn_beta",
    "ipsae_alpha", "ipsae_beta",
    "chain_pair_pae_min_alpha", "chain_pair_pae_min_beta",
    "cdr_metric_alpha", "cdr_metric_beta",
    "chain_pair_iptm_alpha", "chain_pair_iptm_beta",
    "minpae_paper", "minpae_paper_pmhc",
    "cdr3_plddt_alpha", "cdr3_plddt_beta", "cdr3_plddt",
    "plddt_cdrpep", "mean_plddt",
    "af_confidence", "iptm", "ptm",
    "n_iface_res_alpha", "n_iface_res_beta",
    "n_iface_pairs_alpha", "n_iface_pairs_beta",
    "n_seeds", "n_seeds_valid", "seed_selected", "seed_pae_spread", "chain_map",
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--struct-root", required=True,
                   help="Verzeichnis mit einem Unterordner je Record")
    p.add_argument("--records", required=True,
                   help="Recordtabelle (name,epitope_aa,A3,B3,...)")
    p.add_argument("--out", required=True, help="Ziel-CSV")
    p.add_argument("--metrics", default=None,
                   help="collected_af3metrics.csv fuer die Zusatzmetriken")
    p.add_argument("--interface-cutoff", type=float, default=8.0,
                   help="Woods et al.: 8 A. NICHT mit der 5-A-Definition "
                        "von ipSAE mischen (Default: %(default)s)")
    p.add_argument("--asym", choices=("max", "min", "mean"), default="min",
                   help="E16: Richtungskombination je Kettenpaar. `min` ist "
                        "bei PAE der guenstigere Wert, `max` die woertliche "
                        "Fassung der Regel (Default: %(default)s)")
    p.add_argument("--tcr-combine", choices=("max", "min", "mean"), default="min",
                   help="E16: Kombination ueber TCRalpha/TCRbeta, gleiche "
                        "Begruendung wie --asym (Default: %(default)s)")
    p.add_argument("--seed-agg", choices=("max", "mean", "best_cdr3plddt"),
                   default="max", help="E8: max primaer (Default: %(default)s)")
    p.add_argument("--epitopes", default=None,
                   help="nur diese Epitope, kommagetrennt")
    p.add_argument("--exclude-epitopes", default=None,
                   help="diese Epitope auslassen, kommagetrennt")
    p.add_argument("--limit", type=int, default=None)
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)

    with open(args.records, newline="") as fh:
        recs = list(csv.DictReader(fh))
    for col in ("name", "epitope_aa"):
        if recs and col not in recs[0]:
            sys.exit(f"Spalte {col!r} fehlt in {args.records}")
    if args.epitopes:
        keep = set(args.epitopes.split(","))
        recs = [r for r in recs if r["epitope_aa"] in keep]
    if args.exclude_epitopes:
        drop = set(args.exclude_epitopes.split(","))
        recs = [r for r in recs if r["epitope_aa"] not in drop]
    if args.limit:
        recs = recs[:args.limit]

    ext = load_extended_metrics(args.metrics)
    if args.metrics and not ext and not args.quiet:
        print(f"WARNUNG: {args.metrics} nicht gelesen — Zusatzmetriken fehlen",
              file=sys.stderr)

    rows, skipped = [], []
    for i, rec in enumerate(recs, 1):
        row, err = score_record(args.struct_root, rec, args, ext)
        if row is None:
            skipped.append((rec["name"], err))
        else:
            rows.append(row)
        if not args.quiet and i % 200 == 0:
            print(f"  {i}/{len(recs)} … {len(skipped)} uebersprungen", file=sys.stderr)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    header = CONTRACT + EXTRAS
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in header})

    print(f"{len(rows)} Records geschrieben -> {args.out}")
    if skipped:
        print(f"{len(skipped)} uebersprungen:", file=sys.stderr)
        for name, err in skipped[:20]:
            print(f"  {name}: {err}", file=sys.stderr)
        if len(skipped) > 20:
            print(f"  … und {len(skipped) - 20} weitere", file=sys.stderr)
    return 0 if rows else 1


if __name__ == "__main__":
    sys.exit(main())
