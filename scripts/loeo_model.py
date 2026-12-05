#!/usr/bin/env python3
"""Kalibrierungsmodell und LOEO-Validierung — Stufen A2/A3/A4, Gate 1, M1/M3.

Nimmt die Scorer-Ausgabe (scripts/af3_score.py) plus die Recordtabelle mit
den TCRvdb-Labels und liefert:

  * A2  `ipSAE_d0dom` gegen Interface-PAE, LOEO  -> entscheidet E7
  * A3  triviale Baselines (Record-Haeufigkeit, Studie, vdjdb_score)
  * A4  logistische Regression, LOEO (Featurezahl per --features; der
        Deckel von drei Features ist mit E10 am 23.10.2026 entfallen)
  * Gate 1  Inkrementtest: tragen Strukturfeatures etwas ueber die
            Baselines hinaus bei?
  * E15 beide Label-Konventionen parallel (`ambiguous` verworfen bzw. = 0)

Festlegungen, die hier hart verdrahtet sind
-------------------------------------------
E10  Logistische Regression, **maximal 3 Features**, pro Epitop
     rangnormalisiert. Keine direkte pAUC-Optimierung. `neg_weight` steht
     seit K9 auf 1.0: die Begruendung fuer Class Weighting zugunsten
     hochgerankter Negativer war pAUC-spezifisch und ist entfallen.
M3   Rangnormalisierung je Epitop VOR dem Pooling. Die Metrik wird pro
     Epitop berechnet, epitop-interne monotone Transformationen sind fuer
     sie also kostenlos.
Harte Regel 3  Labels ausschliesslich aus den TCRvdb-Spalten
     `pos`/`neg`/`ambiguous`. Niemals `vdjdb_score`. Dieses Skript
     verweigert den Dienst, wenn die Spalten fehlen.
Harte Regel 2  Kein Zielepitop im Training. `--exclude-epitopes` ist mit den
     drei Zielepitopen vorbelegt und wird zusaetzlich geprueft.

Zur Metrik — [gemessen], K9/K10
-------------------------------
Die Wettbewerbsmetrik ist der **volle ROC-AUC pro Epitop, Macro-gemittelt,
`ambiguous` verworfen**. Belegt ueber die D4-Einreichung: Public Score
0.807, nachgerechnet 0.8079, und dieselbe Zahl liefert `minpae_paper` in
der LOEO. Deshalb ist `auroc` Default.

Die frueher angenommene Metrik (partieller AUC bis FPR 0.1, aus IMMREP23)
bleibt per `--norm` erreichbar, damit die Zahlen vor dem 22.10.
nachvollziehbar bleiben:

  * `raw`     Flaeche bis FPR 0.1, Maximum 0.1, Zufall 0.005
  * `frac`    raw / 0.1, Zufall 0.05
  * `mcclish` McClish-standardisiert, Zufall 0.5, perfekt 1.0

`--norm all` berichtet AUROC und alle drei pAUC-Varianten nebeneinander.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

try:
    import numpy as np
except ImportError:
    sys.exit("numpy fehlt. Auf <cluster> die eigene venv nutzen: "
             "<ARBEIT>/.venv/bin/python")

TARGET_EPITOPES = ("LTDEMIAQY", "CINGVCWTV", "LLWNGPMAV")

# Strukturfeatures (Stufe A). Vorzeichen: siehe flip_sign.
STRUCTURE_FEATURES = {
    # min-PAE der Publikation (Messemaker et al., Immunity 59:2775-2788):
    # Minimum von `chain_pair_pae_min` ueber TCRalpha- und TCRbeta-Interface.
    # Roh, klein = gut. `_pmhc` nimmt zusaetzlich die MHC-Kette dazu, weil
    # die Publikation "pMHC" und "peptide" in derselben Legende synonym
    # verwendet — beide Lesarten laufen, die Wahl ist dokumentiert.
    "minpae_paper": "lower_better",
    "minpae_paper_pmhc": "lower_better",
    "pae_iface_alpha": "lower_better",
    "pae_iface_beta": "lower_better",
    "pae_iface_tcr": "lower_better",
    "ipsae_d0dom_alpha": "higher_better",
    "ipsae_d0dom_beta": "higher_better",
    "ipsae_d0chn_alpha": "higher_better",
    "ipsae_d0chn_beta": "higher_better",
    "cdr3_plddt_alpha": "higher_better",
    "cdr3_plddt_beta": "higher_better",
    "cdr3_plddt": "higher_better",
    "plddt_cdrpep": "higher_better",
    # `cdr_metric_mean_chain` entfernt 23.10.2026: war ein Dict, wurde mit
    # float() gelesen und war in jeder Score-Datei leer. af3_score.py liefert
    # jetzt cdr_metric_alpha/beta; lokal liefert af3_confidence.py cdrmet_*.
    "cdr_metric_alpha": "lower_better",
    "cdr_metric_beta": "lower_better",
    "chain_pair_iptm_alpha": "higher_better",
    "chain_pair_iptm_beta": "higher_better",
    "mean_plddt": "higher_better",
    "af_confidence": "higher_better",
    "iptm": "higher_better",
    "ptm": "higher_better",
    "chain_pair_pae_min_alpha": "lower_better",
    "chain_pair_pae_min_beta": "lower_better",
    "n_iface_res_alpha": "higher_better",
    "n_iface_res_beta": "higher_better",
    "seed_pae_spread": "lower_better",
}

# Baselines (A3). Haeufigkeit ist invers: IMMREP23 fand die haeufigsten TCRs
# alle negativ, Singletons alle positiv.
BASELINE_FEATURES = {
    "freq_inverse": "higher_better",
    "study_positive_rate": "higher_better",
    "vdjdb_score": "higher_better",   # nur als Sonde, nie als Label
    # nndist = tcrdist-Distanz zum naechsten Nachbarn, aus
    # tcrdist_predictions.csv der Organisatoren. Deren Einreichung ist
    # prediction = -nndist, also klein = wahrscheinlicher validierend.
    # [belegt] Kaggle, 20.10.2026. Das ist der offizielle Referenzwert und
    # damit die Latte, die in der Arbeit zitiert wird — nicht bloss eine
    # weitere triviale Baseline.
    "nndist": "lower_better",
}

def _load_direction(module_name):
    """Richtungstabelle eines Featureskripts importieren statt abschreiben.

    Eine falsche Richtung kostete am 23.10. in einer Pruefung 0.11 AUROC,
    ohne Fehlermeldung. Deshalb gibt es sie genau einmal — im erzeugenden
    Skript — und tests/test_feature_direction.py haelt sie fest.
    """
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), module_name + ".py")
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        return {}
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception:
        return {}
    return dict(getattr(mod, "DIRECTION", {}))


SEQ_FEATURES = _load_direction("seq_features")
AF3_CONF_FEATURES = _load_direction("af3_confidence")
GEOMETRY_FEATURES = _load_direction("af3_geometry")

# Features aus scripts/tcrdist_features.py. Bewusst getrennt von
# BASELINE_FEATURES: Kandidatenfeatures, nicht der Referenzwert der
# Organisatoren aus Gate 1.
#
# Seit 29.10. kommt die Richtungstabelle aus dem erzeugenden Skript (wie bei
# seq_features), weil die Spalten jetzt ihren Radius im Namen tragen und ein
# Nachpflegen an zwei Stellen genau der Fehler waere, den
# tests/test_feature_direction.py verhindern soll. `_load_direction`
# schluckt jeden Importfehler still, deshalb hier ein Fallback **mit
# Warnung** statt einer lautlos leeren Registry (K8).
TCRDIST_FEATURES = _load_direction("tcrdist_features")
_TCRDIST_FALLBACK_GRID = (40, 60, 80, 90, 100, 120, 150, 180, 200, 240)
if not TCRDIST_FEATURES:
    print("WARNUNG: tcrdist_features.py nicht importierbar — Richtungen aus "
          "dem lokalen Fallback. Pruefen, ob das Skript laeuft.",
          file=sys.stderr)
    TCRDIST_FEATURES = {"td_nearest_distance": "lower_better"}
    for _r in _TCRDIST_FALLBACK_GRID:
        TCRDIST_FEATURES[f"td_neighbors_r{_r}"] = "higher_better"
        TCRDIST_FEATURES[f"td_component_size_r{_r}"] = "higher_better"
    TCRDIST_FEATURES["td_neighbors_120"] = "higher_better"
    TCRDIST_FEATURES["td_component_size_120"] = "higher_better"

ALL_FEATURES = {**STRUCTURE_FEATURES, **BASELINE_FEATURES, **TCRDIST_FEATURES,
                **SEQ_FEATURES, **AF3_CONF_FEATURES, **GEOMETRY_FEATURES}

# Familien fuer `--features all|struktur|sequenz`. `nndist` bleibt aussen
# vor: seit 23.10. nutzen wir es nicht mehr, weil die Referenzmenge der
# Organisatoren unbekannt ist. Einzeln anwaehlbar bleibt es als die
# zitierte Vergleichsgroesse.
# Die Altnamen `td_neighbors_120`/`td_component_size_120` sind wertgleich mit
# `*_r120` und bleiben nur fuer alte Befehle und Dateien ansprechbar. In der
# Familie haetten sie nichts zu suchen: zwei identische Spalten sind exakt
# kollinear, und die L2-Regression wuerde denselben Beitrag auf beide
# verteilen — kein Fehler, aber eine unnoetige Verdopplung im Vollmodell.
_TCRDIST_ALIASES = {"td_neighbors_120", "td_component_size_120"}

FAMILIES = {
    "struktur": list(STRUCTURE_FEATURES) + list(AF3_CONF_FEATURES),
    "sequenz": list(SEQ_FEATURES) + [f for f in TCRDIST_FEATURES
                                     if f not in _TCRDIST_ALIASES],
    # Geometrie getrennt halten: sie kommt aus denselben Dateien, aber nicht
    # aus dem Konfidenzkopf. Nur so bleibt messbar, ob sie etwas eigenes
    # beitraegt (scripts/geometry_report.py).
    "geometrie": list(GEOMETRY_FEATURES),
    "struktur+geometrie": (list(STRUCTURE_FEATURES) + list(AF3_CONF_FEATURES)
                           + list(GEOMETRY_FEATURES)),
}
FAMILIES["all"] = FAMILIES["struktur"] + FAMILIES["sequenz"]


def _ohne_dopplung(namen):
    """Reihenfolge erhalten, Namen nur einmal.

    [gemessen 29.10.2026] `af3_confidence.py` deklariert seit dem Ausbau
    `ipsae_d0dom_alpha/beta` und `ipsae_d0chn_alpha/beta` ein zweites Mal —
    die Namen stehen schon in STRUCTURE_FEATURES. Die Familien sind
    Listenverkettungen, also standen diese vier doppelt in `--features all`
    und gingen zweimal in dieselbe Regression. Zwei wertgleiche Spalten sind
    exakt kollinear: die L2-Strafe sieht zweimal den halben Koeffizienten
    (2*(b/2)^2 = b^2/2 statt b^2), diese vier Features sind damit faktisch
    schwaecher regularisiert als alle anderen. Kein Absturz, kein Hinweis,
    nur eine stille Ungleichbehandlung — dieselbe Klasse wie die
    tcrdist-Altnamen eine Ebene darueber.
    """
    return list(dict.fromkeys(namen))


for _fam in FAMILIES:
    FAMILIES[_fam] = _ohne_dopplung(FAMILIES[_fam])


# --------------------------------------------------------------------------
# Metrik
# --------------------------------------------------------------------------
def roc_points(y, s):
    """ROC-Punkte (fpr, tpr), Ties korrekt zusammengefasst."""
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    s = s[order]
    npos, nneg = float((y == 1).sum()), float((y == 0).sum())
    if npos == 0 or nneg == 0:
        return None
    tp = fp = 0.0
    fprs, tprs = [0.0], [0.0]
    i = 0
    n = len(y)
    while i < n:
        j = i
        while j < n and s[j] == s[i]:
            j += 1
        tp += float((y[i:j] == 1).sum())
        fp += float((y[i:j] == 0).sum())
        fprs.append(fp / nneg)
        tprs.append(tp / npos)
        i = j
    return np.asarray(fprs), np.asarray(tprs)


def _trapz(t, f):
    return float(np.trapezoid(t, f)) if hasattr(np, "trapezoid") else float(np.trapz(t, f))


def partial_auc(y, s, max_fpr=0.1, mode="mcclish"):
    """Partieller ROC-AUC bis max_fpr.

    mode: 'raw' (Flaeche, max = max_fpr), 'frac' (raw/max_fpr),
    'mcclish' (standardisiert auf Zufall 0.5, perfekt 1.0),
    'auroc' (voller AUROC, max_fpr wird ignoriert).

    K9 [gemessen] 20.10.2026: die Wettbewerbsmetrik ist 'auroc' — Public
    Score 0.807 gegen nachgerechnet 0.8079. Ties zaehlen halb, wie bei
    sklearn `roc_auc_score`.
    """
    pts = roc_points(np.asarray(y), np.asarray(s, dtype=np.float64))
    if pts is None:
        return float("nan")
    fpr, tpr = pts
    if mode == "auroc":
        return _trapz(tpr, fpr)
    # bei max_fpr abschneiden, mit linearer Interpolation am Rand
    keep = fpr <= max_fpr
    f, t = fpr[keep], tpr[keep]
    if f.size == 0 or f[-1] < max_fpr:
        idx = np.searchsorted(fpr, max_fpr)
        if idx < len(fpr):
            f0 = fpr[idx - 1] if idx > 0 else 0.0
            t0 = tpr[idx - 1] if idx > 0 else 0.0
            f1, t1 = fpr[idx], tpr[idx]
            ti = t0 if f1 == f0 else t0 + (t1 - t0) * (max_fpr - f0) / (f1 - f0)
            f = np.append(f, max_fpr)
            t = np.append(t, ti)
    raw = _trapz(t, f)
    if mode == "raw":
        return raw
    if mode == "frac":
        return raw / max_fpr
    if mode == "mcclish":
        amin = 0.5 * max_fpr * max_fpr          # Zufallsflaeche
        amax = max_fpr                          # perfekte Flaeche
        if amax <= amin:
            return float("nan")
        return 0.5 * (1.0 + (raw - amin) / (amax - amin))
    raise ValueError(mode)


def macro_pauc(groups, mode="mcclish", max_fpr=0.1):
    """Macro-Mittel ueber Epitope. Jedes Epitop gleich gewichtet."""
    vals = {}
    for ep, (y, s) in groups.items():
        vals[ep] = partial_auc(y, s, max_fpr=max_fpr, mode=mode)
    ok = [v for v in vals.values() if not math.isnan(v)]
    return (sum(ok) / len(ok) if ok else float("nan")), vals


# --------------------------------------------------------------------------
# Logistische Regression (Newton/IRLS, eigene Implementierung)
# --------------------------------------------------------------------------
class LogReg:
    """L2-regularisierte logistische Regression mit Sample-Gewichten.

    Eigene Implementierung statt scikit-learn, damit Laptop und Cluster
    identisch rechnen und keine weitere Abhaengigkeit entsteht. Bei <= 3
    Features (E10) ist Newton in wenigen Iterationen exakt.
    """

    def __init__(self, l2=1.0, max_iter=100, tol=1e-9):
        self.l2, self.max_iter, self.tol = l2, max_iter, tol
        self.beta = None

    def fit(self, X, y, w=None):
        n, d = X.shape
        X1 = np.hstack([np.ones((n, 1)), X])
        w = np.ones(n) if w is None else np.asarray(w, dtype=np.float64)
        beta = np.zeros(d + 1)
        # Ridge nicht auf den Intercept
        pen = np.full(d + 1, self.l2)
        pen[0] = 0.0
        for _ in range(self.max_iter):
            eta = X1 @ beta
            p = 1.0 / (1.0 + np.exp(-np.clip(eta, -35, 35)))
            grad = X1.T @ (w * (p - y)) + pen * beta
            s = w * p * (1.0 - p)
            H = X1.T @ (X1 * s[:, None]) + np.diag(pen)
            try:
                step = np.linalg.solve(H + 1e-10 * np.eye(d + 1), grad)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(H, grad, rcond=None)[0]
            beta -= step
            if np.max(np.abs(step)) < self.tol:
                break
        self.beta = beta
        return self

    def decision(self, X):
        X1 = np.hstack([np.ones((X.shape[0], 1)), X])
        return X1 @ self.beta


# --------------------------------------------------------------------------
# Features
# --------------------------------------------------------------------------
def flip_sign(values, direction):
    """Vorzeichen erst hier drehen, nicht im Scorer (ENTSCHEIDUNGEN.md)."""
    v = np.asarray(values, dtype=np.float64)
    return -v if direction == "lower_better" else v


def rank_normalize(values, nan_policy="worst"):
    """Rangnormalisierung auf [0,1] innerhalb EINES Epitops (M3).

    nan_policy:
      worst   nan erhaelt den schlechtesten Rang (0.0). Begruendung: nan
              heisst hier "keine Struktur" oder "leeres Interface", also eine
              fehlgeschlagene Vorhersage — kein fehlender Messwert.
      median  nan erhaelt 0.5, also keine Aussage.
      drop    nan bleibt nan; der Record fliegt aus diesem Feature.
    """
    v = np.asarray(values, dtype=np.float64)
    out = np.full(v.shape, np.nan)
    ok = ~np.isnan(v)
    if ok.sum() == 0:
        return out if nan_policy == "drop" else np.zeros_like(v)
    vv = v[ok]
    order = np.argsort(vv, kind="mergesort")
    ranks = np.empty(len(vv), dtype=np.float64)
    # Mittlere Raenge bei Ties, damit gleiche Werte gleich bleiben
    sv = vv[order]
    i = 0
    while i < len(sv):
        j = i
        while j < len(sv) and sv[j] == sv[i]:
            j += 1
        ranks[order[i:j]] = 0.5 * (i + j - 1)
        i = j
    denom = max(len(vv) - 1, 1)
    out[ok] = ranks / denom
    if nan_policy == "worst":
        out[~ok] = 0.0
    elif nan_policy == "median":
        out[~ok] = 0.5
    return out


def build_frequency_baseline(records):
    """A3: Record-Haeufigkeit ueber die CDR3-Paare, invers.

    IMMREP23 fand Target Leakage ueber die TCR-Frequenz: die haeufigsten TCRs
    im Testset waren alle negativ, Singletons alle positiv. Eine Baseline,
    die nur nach inverser Frequenz rankt, erreichte AUC_0.1 > 0.7.
    """
    key = lambda r: (r.get("A3", ""), r.get("B3", ""))
    cnt = Counter(key(r) for r in records)
    return {r["name"]: 1.0 / cnt[key(r)] for r in records}


# Features, die von den Labels abhaengen und deshalb NUR innerhalb eines
# LOEO-Folds aus den Trainingsepitopen gebaut werden duerfen.
FOLD_DEPENDENT = {"study_positive_rate"}


def build_study_baseline(train_records, labels, origin_by_name):
    """A3: Positivrate der beitragenden Studie, **nur aus den Trainingsepitopen**.

    WARNUNG, teuer gelernt am 18.10.2026: eine Leave-one-out-Rate ueber den
    *Gesamtdatensatz* leckt das eigene Label. `TCRvdb_10_2026.csv` enthaelt
    genau **eine** `data_origin`, damit wird
        rate = (Summe_pos - eigenes_Label) / (n - 1)
    zu einer streng monotonen Funktion des eigenen Labels. Die logistische
    Regression dreht das Vorzeichen und trennt perfekt: Gate 1 meldete 1.0000
    fuer eine Baseline, deren Einzelfeatures bei 0.4999 und 0.4737 lagen.

    Korrekt ist, die Rate ausschliesslich aus den Trainingsepitopen zu
    schaetzen. Das gehaltene Epitop kommt darin nicht vor, also kann auch
    kein Label daraus zurueckfliessen, und ein Leave-one-out ist unnoetig.

    Rueckgabe: dict origin -> Positivrate. Bei <= 1 Studie ist das Feature
    konstant und damit wertlos; das meldet der Aufrufer.
    """
    agg = defaultdict(lambda: [0, 0])
    for r in train_records:
        nm = r["name"]
        if nm not in labels or nm not in origin_by_name:
            continue
        o = origin_by_name[nm]
        agg[o][0] += int(labels[nm] == 1)
        agg[o][1] += 1
    return {o: pos / n for o, (pos, n) in agg.items() if n > 0}


# --------------------------------------------------------------------------
# Daten
# --------------------------------------------------------------------------
def require_label_columns(records):
    """Harte Regel 3 frueh pruefen, damit sie vor allen anderen Meldungen kommt.

    Eigene Funktion seit 29.10.2026: die Pruefung lief erst kurz vor dem
    Modell, also nach den Featurepruefungen. Fehlten beide Dinge, meldete das
    Skript das Nebensaechliche (eine fehlende Featurespalte) und verschwieg
    das Grundsaetzliche (es gibt keine Labels). Die harte Regel geht vor.
    """
    for col in ("pos", "neg", "ambiguous"):
        if records and col not in records[0]:
            sys.exit(f"Spalte {col!r} fehlt — harte Regel 3: Labels nur aus TCRvdb")


def load_labels(records, convention):
    """TCRvdb-Labels. convention: 'drop_ambiguous' (E9) oder 'ambiguous_neg' (E15)."""
    require_label_columns(records)
    def truthy(v):
        """Die Spalten stehen als '1.0'/'0.0' in der CSV, nicht als '1'/'0'.
        [gemessen] 18.10.2026 auf immrep26_nettcrfold.csv."""
        s = str(v or "").strip()
        if s in ("", "nan", "NA"):
            return False
        try:
            return float(s) == 1.0
        except ValueError:
            return s.lower() in ("true", "yes", "y")

    labels = {}
    for r in records:
        is_pos, is_neg, is_amb = (truthy(r.get(c))
                                  for c in ("pos", "neg", "ambiguous"))
        if sum((is_pos, is_neg, is_amb)) != 1:
            continue                      # ungelabelt (Zielepitope) oder kaputt
        if is_pos:
            labels[r["name"]] = 1
        elif is_neg:
            labels[r["name"]] = 0
        elif is_amb and convention == "ambiguous_neg":
            labels[r["name"]] = 0
    return labels


def load_scores(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for r in rows:
        d = {}
        for k, v in r.items():
            if k in ("record_id", "epitope", "chain_map", "seed_selected"):
                d[k] = v
            else:
                try:
                    d[k] = float(v) if v not in ("", "nan") else float("nan")
                except ValueError:
                    d[k] = float("nan")
        out[r["record_id"]] = d
    return out


# --------------------------------------------------------------------------
# LOEO
# --------------------------------------------------------------------------
class Dataset:
    """Records, Labels und Scores, nach Epitop gruppiert.

    Haelt bewusst keine Featurematrix: label-abhaengige Features (siehe
    FOLD_DEPENDENT) duerfen erst innerhalb eines Folds gebaut werden, sonst
    leckt das gehaltene Epitop ins Feature.
    """

    def __init__(self, records, scores, labels, origin):
        self.scores, self.labels, self.origin = scores, labels, origin
        self.names_by_ep = defaultdict(list)
        self.recs_by_ep = defaultdict(list)
        for r in records:
            nm = r["name"]
            if nm not in labels or nm not in scores:
                continue
            self.names_by_ep[r["epitope_aa"]].append(nm)
            self.recs_by_ep[r["epitope_aa"]].append(r)
        self.epitopes = sorted(self.names_by_ep)
        self.y = {ep: np.array([labels[n] for n in names], dtype=np.float64)
                  for ep, names in self.names_by_ep.items()}

    def raw_values(self, names, fname, static_extra, study_map):
        if fname == "study_positive_rate":
            return [study_map.get(self.origin.get(n), float("nan"))
                    for n in names]
        if fname in static_extra:
            return [static_extra[fname].get(n, float("nan")) for n in names]
        return [self.scores[n].get(fname, float("nan")) for n in names]

    def matrix(self, ep, feats, static_extra, study_map, nan_policy):
        """Rangnormalisierte Matrix fuer EIN Epitop (M3: pro Epitop, vor dem
        Pooling)."""
        names = self.names_by_ep[ep]
        cols = []
        for fname, direction in feats:
            raw = self.raw_values(names, fname, static_extra, study_map)
            cols.append(rank_normalize(flip_sign(raw, direction), nan_policy))
        return (np.column_stack(cols) if cols
                else np.zeros((len(names), 0), dtype=np.float64))

    def study_map_for(self, held):
        """Studienraten nur aus den Trainingsepitopen dieses Folds."""
        return self.study_map_from([e for e in self.epitopes if e != held])

    def study_map_from(self, train_eps):
        """Dasselbe, aber fuer eine explizit genannte Trainingsmenge.

        Gebraucht fuer die innere LOEO: dort darf die Studienrate weder das
        aeussere gehaltene Epitop noch das innere kennen. `study_map_for`
        schliesst nur eines aus und waere damit ein Leck.
        """
        train = [r for e in train_eps for r in self.recs_by_ep[e]]
        return build_study_baseline(train, self.labels, self.origin)


def _fold_matrices(ds, feats, static_extra, nan_policy, neg_weight,
                   train_eps, study_map):
    """Trainingsmatrix, Labels und Gewichte fuer eine Epitopmenge."""
    Xtr = np.vstack([ds.matrix(e, feats, static_extra, study_map, nan_policy)
                     for e in train_eps])
    ytr = np.concatenate([ds.y[e] for e in train_eps])
    # Pro Epitop gleich gewichten: GIL ist 3.5x so gross wie GLC,
    # ungewichtet wuerde GIL die Modellwahl dominieren.
    wtr = np.concatenate([np.full(len(ds.y[e]), 1.0 / max(len(ds.y[e]), 1))
                          for e in train_eps])
    wtr = wtr / wtr.mean()
    # Class Weighting zugunsten hochgerankter Negativer (E10).
    wtr = wtr * np.where(ytr == 0, neg_weight, 1.0)
    return Xtr, ytr, wtr


def select_l2(ds, feats, static_extra, nan_policy, neg_weight, l2_grid,
              mode, max_fpr, train_eps):
    """Lambda per **innerer** LOEO, nur auf den Trainingsepitopen.

    Das ist die Definition von "ehrlich" aus docs/FEATUREWAHL.md Abschnitt 9:
    Featurewahl, Vorzeichen und Regularisierungsstaerke werden auf vier
    Epitopen bestimmt und auf dem fuenften gewertet. Wer Lambda stattdessen
    am aeusseren Ergebnis aussucht, waehlt auf dem gehaltenen Epitop — genau
    die freie Suche, die dort mit +0.029 Optimismus gemessen wurde.

    Rueckgabe: (gewaehltes Lambda, {Lambda: innerer Macro}).
    """
    per_l2 = {}
    for kandidat in l2_grid:
        groups = {}
        for inner_held in train_eps:
            inner_train = [e for e in train_eps if e != inner_held]
            if not inner_train:
                continue
            smap = ds.study_map_from(inner_train)
            Xtr, ytr, wtr = _fold_matrices(ds, feats, static_extra, nan_policy,
                                           neg_weight, inner_train, smap)
            if len(np.unique(ytr)) < 2 or Xtr.shape[1] == 0:
                continue
            m = LogReg(l2=kandidat).fit(np.nan_to_num(Xtr, nan=0.0), ytr, wtr)
            Xte = ds.matrix(inner_held, feats, static_extra, smap, nan_policy)
            groups[inner_held] = (ds.y[inner_held],
                                  m.decision(np.nan_to_num(Xte, nan=0.0)))
        if groups:
            macro, _ = macro_pauc(groups, mode=mode, max_fpr=max_fpr)
            per_l2[kandidat] = macro
    if not per_l2:
        return l2_grid[0], {}
    # Bei Gleichstand das groessere Lambda: staerker reguralisiert ist die
    # sparsamere und konservativere Wahl.
    best = max(per_l2, key=lambda c: (per_l2[c], c))
    return best, per_l2


def loeo(ds, feats, static_extra, nan_policy, neg_weight, l2, mode, max_fpr,
         l2_grid=None, l2_out=None):
    """Leave-one-epitope-out mit fold-internem Featurebau.

    `l2_grid` schaltet die geschachtelte Wahl von Lambda ein: je aeusserem
    Fold wird Lambda per innerer LOEO auf den vier Trainingsepitopen
    bestimmt. Ohne `l2_grid` bleibt es beim festen `l2` wie bisher.

    `l2_out` ist ein optionales Dict, das die Funktion mit dem je Fold
    gewaehlten Lambda fuellt. Absichtlich ein Ausgabeparameter und kein
    fuenfter Rueckgabewert: die Vierer-Rueckgabe ist bestehende Schnittstelle
    (tests/test_loeo_model.py entpackt sie), und eine Signaturaenderung waere
    hier der teurere Weg fuer dieselbe Information.
    """
    eps = ds.epitopes
    groups, coefs, notes = {}, {}, []
    l2_per_fold = {}
    uses_fold_dep = any(f in FOLD_DEPENDENT for f, _ in feats)
    for held in eps:
        study_map = ds.study_map_for(held)
        if uses_fold_dep and len(study_map) <= 1:
            notes.append(f"{held}: nur {len(study_map)} Studie(n) im Training "
                         f"-> study_positive_rate ist konstant und wertlos")
        tr = [e for e in eps if e != held]
        fold_l2 = l2
        if l2_grid:
            fold_l2, inner = select_l2(ds, feats, static_extra, nan_policy,
                                       neg_weight, l2_grid, mode, max_fpr, tr)
            l2_per_fold[held] = {"l2": fold_l2,
                                 "inner_macro": {str(k): v
                                                 for k, v in inner.items()}}
            if l2_out is not None:
                l2_out[held] = l2_per_fold[held]
        Xtr, ytr, wtr = _fold_matrices(ds, feats, static_extra, nan_policy,
                                       neg_weight, tr, study_map)
        yte = ds.y[held]
        if len(np.unique(ytr)) < 2 or Xtr.shape[1] == 0:
            groups[held] = (yte, np.zeros(len(yte)))
            continue
        m = LogReg(l2=fold_l2).fit(np.nan_to_num(Xtr, nan=0.0), ytr, wtr)
        coefs[held] = m.beta.tolist()
        Xte = ds.matrix(held, feats, static_extra, study_map, nan_policy)
        groups[held] = (yte, m.decision(np.nan_to_num(Xte, nan=0.0)))
    macro, per = macro_pauc(groups, mode=mode, max_fpr=max_fpr)
    return macro, per, coefs, notes


def single_feature(ds, fname, direction, static_extra, nan_policy, mode, max_fpr):
    """Ein Feature allein, ohne Training — A2 und die Baselines.

    Auch hier wird die Studienrate je Fold aus den Trainingsepitopen gebaut,
    damit die Zahl mit der im Modell vergleichbar ist.
    """
    groups = {}
    for ep in ds.epitopes:
        study_map = ds.study_map_for(ep)
        X = ds.matrix(ep, [(fname, direction)], static_extra, study_map,
                      nan_policy)
        groups[ep] = (ds.y[ep], np.nan_to_num(X[:, 0], nan=0.0))
    return macro_pauc(groups, mode=mode, max_fpr=max_fpr)


# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scores", required=True, help="Ausgabe von af3_score.py")
    p.add_argument("--records", required=True,
                   help="Recordtabelle mit pos/neg/ambiguous")
    p.add_argument("--tcrvdb", default=None,
                   help="TCRvdb_10_2026.csv fuer data_origin (Studien-Baseline)")
    p.add_argument("--out", default=None, help="Bericht als JSON")
    p.add_argument("--features", default="pae_iface_alpha,pae_iface_beta,cdr3_plddt",
                   help="kommagetrennt, oder eine Familie: all | struktur | sequenz")
    # K9: die Begruendung fuer neg_weight > 1 war "AUC_0.1 bestraft
    # hochgerankte Negative". Voller AUROC gewichtet alle Schwellen gleich,
    # also 1.0, bis eine Messung etwas anderes stuetzt.
    p.add_argument("--neg-weight", type=float, default=1.0)
    p.add_argument("--l2", type=float, default=1.0,
                   help="L2-Staerke **Lambda**, direkt auf den Strafterm: "
                        "gross = stark reguralisiert. Das ist NICHT sklearns "
                        "C. Die sklearn-Skripte dieses Repos benutzen C, und "
                        "C entspricht ungefaehr 1/Lambda (C=0.1 ~ --l2 10). "
                        "Default: %(default)s")
    p.add_argument("--l2-grid", default=None,
                   help="Kommaliste von Lambda-Kandidaten, z.B. "
                        "0.1,0.3,1,3,10,30. Dann wird Lambda je aeusserem "
                        "Fold per INNERER LOEO auf den vier Trainingsepitopen "
                        "bestimmt (ehrliches Verfahren, FEATUREWAHL.md 9). "
                        "Ohne diese Option gilt das feste --l2.")
    p.add_argument("--max-fpr", type=float, default=0.1)
    p.add_argument("--norm", choices=("auroc", "mcclish", "frac", "raw", "all"),
                   default="auroc",
                   help="K9: `auroc` ist die Wettbewerbsmetrik (voller "
                        "Macro-AUROC). `mcclish`/`frac`/`raw` sind die alten "
                        "pAUC-Varianten bis --max-fpr (K5). `all` berichtet "
                        "alle vier, die erste (auroc) entscheidet die Verdikte.")
    p.add_argument("--tcrdist", default=None,
                   help="tcrdist_predictions.csv der Organisatoren "
                        "(Spalten tcr_id, nndist). Registriert das Feature "
                        "`nndist` und nimmt es als Referenzbaseline in Gate 1.")
    p.add_argument("--tcrdist-features", default=None,
                   help="Feature-CSV aus scripts/tcrdist_features.py "
                        "(Spalten record_id, td_neighbors_120, etc.).")
    p.add_argument("--seq-features", default=None,
                   help="Feature-CSV aus scripts/seq_features.py")
    p.add_argument("--af3-confidence", default=None,
                   help="Feature-CSV aus scripts/af3_confidence.py")
    p.add_argument("--geometry", default=None,
                   help="Feature-CSV aus scripts/af3_geometry.py "
                        "(geometrische Features aus den model.cif)")
    p.add_argument("--nan-policy", choices=("worst", "median", "drop"),
                   default="worst")
    p.add_argument("--exclude-epitopes", default=",".join(TARGET_EPITOPES))
    args = p.parse_args(argv)

    # K5/K9: alle Varianten berichten, die erste entscheidet die Verdikte.
    norms = (("auroc", "mcclish", "frac", "raw") if args.norm == "all"
             else (args.norm,))
    primary = norms[0]

    # Der Drei-Feature-Deckel (E10) ist am 23.10.2026 aufgehoben. Gemessen
    # ist dabei: mehr Suchfreiheit hebt den scheinbaren und senkt den echten
    # Wert — die beste Nutzung ist `--features all` mit Regularisierung
    # statt einer Suche (docs/FEATUREWAHL.md, Abschnitt 9).
    used_family = args.features.strip() in FAMILIES
    if used_family:
        feat_names = list(FAMILIES[args.features.strip()])
        # Eine Familie nennt alles, was es gibt. Was mangels Quelldatei nicht
        # berechenbar ist, faellt hier heraus — mit Meldung, nicht still.
        quellen = ((TCRDIST_FEATURES, args.tcrdist_features, "--tcrdist-features"),
                   (SEQ_FEATURES, args.seq_features, "--seq-features"),
                   (AF3_CONF_FEATURES, args.af3_confidence, "--af3-confidence"),
                   (GEOMETRY_FEATURES, args.geometry, "--geometry"))
        # Weggelassen wird nur, was **keine** vorhandene Quelle liefert.
        # [gemessen 29.10.2026] Vorher fiel ein Feature allein deshalb heraus,
        # weil es in einer Tabelle ohne Datei *auch* vorkommt. Konkret:
        # `af3_confidence.py` deklariert seit dem Ausbau `ipsae_d0dom_alpha/beta`
        # und `ipsae_d0chn_alpha/beta`, die zugleich in STRUCTURE_FEATURES
        # stehen und aus der Score-Datei kommen. Ohne `--af3-confidence`
        # verschwanden sie trotzdem — in einem echten Lauf waren das die
        # **beiden staerksten Einzelfeatures** (0.8054 / 0.8056), still aus dem
        # Modell entfernt, waehrend der singles-Block sie weiter auswies.
        verfuegbar = set(STRUCTURE_FEATURES) | set(BASELINE_FEATURES)
        for tabelle, pfad, _flag in quellen:
            if pfad:
                verfuegbar |= set(tabelle)
        for tabelle, pfad, flag in quellen:
            if pfad:
                continue
            weg = [f for f in feat_names
                   if f in tabelle and f not in verfuegbar]
            if weg:
                feat_names = [f for f in feat_names if f not in weg]
                print(f"HINWEIS: {len(weg)} Features ohne {flag} weggelassen: "
                      f"{', '.join(sorted(weg))}")
            doppelt = sorted(f for f in feat_names if f in tabelle)
            if doppelt:
                print(f"HINWEIS: {len(doppelt)} Features stehen auch in "
                      f"{flag}, kommen aber aus einer vorhandenen Quelle und "
                      f"bleiben: {', '.join(doppelt)}")
        if not feat_names:
            sys.exit("Keine Features uebrig — mindestens eine Feature-CSV angeben.")
    else:
        feat_names = [f.strip() for f in args.features.split(",") if f.strip()]
    unknown = [f for f in feat_names if f not in ALL_FEATURES]
    if unknown:
        sys.exit(f"unbekannte Features: {unknown}")
    requested_tcrdist = set(feat_names) & set(TCRDIST_FEATURES)
    if requested_tcrdist and not args.tcrdist_features:
        sys.exit("TCRdist-Features angefordert, aber --tcrdist-features fehlt: "
                 f"{sorted(requested_tcrdist)}")

    with open(args.records, newline="") as fh:
        records = list(csv.DictReader(fh))
    drop = {e for e in args.exclude_epitopes.split(",") if e}
    before = len(records)
    records = [r for r in records if r["epitope_aa"] not in drop]
    l2_grid = None
    if args.l2_grid:
        try:
            l2_grid = [float(x) for x in args.l2_grid.split(",") if x.strip()]
        except ValueError:
            sys.exit(f"--l2-grid braucht Zahlen: {args.l2_grid!r}")
        if not l2_grid:
            sys.exit("--l2-grid ist leer")
        if any(c < 0 for c in l2_grid):
            sys.exit(f"--l2-grid: Lambda darf nicht negativ sein: {l2_grid}")
        l2_grid = sorted(dict.fromkeys(l2_grid))
        print(f"Lambda per innerer LOEO aus {l2_grid} — `--l2` wird ignoriert")

    scores = load_scores(args.scores)

    # Die harten Regeln zuerst, vor jeder Featurediagnose: wenn ein
    # Zielepitop im Material steht oder die Labels fehlen, ist eine Meldung
    # ueber fehlende Featurespalten Nebensache und verdeckt sie nur.
    # [29.10.2026] Vorher lief die Score-Datei des ganzen Pools (alle acht
    # Epitope) erst durch vier HINWEIS-Zeilen, bevor der eigentliche Grund
    # kam.
    require_label_columns(records)

    # Harte Regel 2 doppelt pruefen: kein Zielepitop im Trainingsmaterial.
    # Die Pruefung der Score-Datei haengt NICHT an --exclude-epitopes: dort
    # wird nur die Recordtabelle gefiltert. Eine Score-Datei mit
    # Zielepitopen wird immer abgelehnt, und das ist richtig so.
    leaked = {r["epitope_aa"] for r in records} & set(TARGET_EPITOPES)
    if leaked:
        sys.exit(f"ABBRUCH, harte Regel 2: Zielepitop im Trainingsset: {leaked}")
    in_scores = {scores[n]["epitope"] for n in scores} & set(TARGET_EPITOPES)
    if in_scores:
        sys.exit(f"ABBRUCH, harte Regel 2: Zielepitop in der Score-Datei: "
                 f"{in_scores}. Die Kalibrierdatei nehmen (nur die fuenf "
                 f"Epitope mit Labels), nicht die des ganzen Pools.")

    # Strukturfeatures, die in DIESER Score-Datei fehlen. Ohne die Pruefung
    # laeuft so ein Feature ueber raw_values() in lauter nan und wird von
    # nan_policy="worst" zu einer konstanten Nullspalte — Beitrag exakt
    # null, ohne Meldung. [gemessen 29.10.2026] Eine Score-Datei vom 20.10.
    # (`scores_calib_asym-max_seed-max.csv`) enthaelt sechs der 26
    # registrierten Strukturfeatures nicht, darunter `minpae_paper` — das
    # staerkste Einzelfeature (0.8079) und der Beleg fuer die Metrik (K9).
    # Mit `--features all` waere das Modell also ohne sein bestes Feature
    # gelaufen und haette es nicht gesagt. Dieselbe Fehlerklasse wie K8,
    # hier fuer die Score-Datei statt fuer die Feature-CSVs.
    score_cols = set()
    for _row in scores.values():
        score_cols |= set(_row)
        break
    # Zwei Faelle, gleiche Folge: die Spalte fehlt, oder sie ist da und
    # durchgehend nan. [gemessen 29.10.2026] In einer aelteren Score-Datei
    # (31 Spalten, ohne `n_seeds_valid`) stehen `chain_pair_pae_min_alpha`
    # und `_beta` in jeder Zeile auf nan. Eine *teilweise* leere Spalte ist
    # dagegen normal und gewollt — nan heisst dort "keine Struktur" oder
    # "leeres Interface", und genau dafuer gibt es nan_policy. Geprueft wird
    # also nur auf vollstaendig leer, wie in _load_feature_csv.
    def _ganz_leer(fname):
        gesehen = False
        for row in scores.values():
            v = row.get(fname)
            if isinstance(v, float) and v != v:
                gesehen = True
                continue
            if v is None:
                continue
            return False
        return gesehen

    fehlt_struct = [f for f in feat_names
                    if f in STRUCTURE_FEATURES
                    and (f not in score_cols or _ganz_leer(f))]
    if fehlt_struct:
        leer_aber_da = sorted(f for f in fehlt_struct if f in score_cols)
        gar_nicht_da = sorted(f for f in fehlt_struct if f not in score_cols)
        if not used_family:
            sys.exit(f"ABBRUCH: Score-Datei liefert angeforderte "
                     f"Strukturfeatures nicht. Spalte fehlt: "
                     f"{gar_nicht_da or '-'}; Spalte da, aber durchgehend "
                     f"nan: {leer_aber_da or '-'}. Mit der aktuellen "
                     f"af3_score.py neu erzeugen.")
        feat_names = [f for f in feat_names if f not in fehlt_struct]
        print(f"HINWEIS: {len(fehlt_struct)} Strukturfeatures nicht nutzbar, "
              f"weggelassen. Spalte fehlt: {', '.join(gar_nicht_da) or '-'}; "
              f"Spalte da, aber durchgehend nan: "
              f"{', '.join(leer_aber_da) or '-'}")
        if any(f.startswith("minpae") for f in fehlt_struct):
            print("   ACHTUNG: `minpae_paper` fehlt — das ist das staerkste "
                  "Einzelfeature (0.8079, K9). Die Score-Datei ist vermutlich "
                  "aelter als af3_score.py vom 23.10. Vor dem Berichten einer "
                  "Zahl neu scoren.", file=sys.stderr)

    # Baseline der Organisatoren. Der Join laeuft ueber tcr_id, und zwar
    # exakt: [gemessen] 20.10.2026 sind die Verzeichnis- und `name`-Werte des
    # Clusters zeichengleich mit den Kaggle-`tcr_id`.
    nndist = {}
    if args.tcrdist and os.path.exists(args.tcrdist):
        with open(args.tcrdist, newline="") as fh:
            for row in csv.DictReader(fh):
                try:
                    nndist[row["tcr_id"]] = float(row["nndist"])
                except (KeyError, TypeError, ValueError):
                    continue
        hits = sum(1 for r in records if r["name"] in nndist)
        print(f"tcrdist-Join: {hits}/{len(records)} Records mit nndist "
              f"({len(nndist)} Zeilen in der Datei)")
        if hits == 0:
            sys.exit("ABBRUCH: --tcrdist angegeben, aber kein einziger "
                     "Record getroffen. Join pruefen, nicht ignorieren.")

    # Eigene tcrdist3-/Clustering-Features, berechnet von tcrdist_features.py.
    # Join immer ueber die Record-ID (records.name), niemals ueber Zeilenposition.
    tcrdist_feature_maps = {}
    if args.tcrdist_features:
        if not os.path.exists(args.tcrdist_features):
            sys.exit(f"TCRdist-Featuredatei nicht gefunden: {args.tcrdist_features}")
        with open(args.tcrdist_features, newline="") as fh:
            reader = csv.DictReader(fh)
            feature_rows = list(reader)
            feature_cols = set(reader.fieldnames or [])
        id_col = next((c for c in ("record_id", "name", "tcr_id")
                       if c in feature_cols), None)
        if id_col is None:
            sys.exit("TCRdist-Featuredatei braucht eine ID-Spalte: record_id, name oder tcr_id")
        if len({r.get(id_col, "") for r in feature_rows}) != len(feature_rows):
            sys.exit(f"Doppelte IDs in {args.tcrdist_features} ({id_col})")
        for fname in TCRDIST_FEATURES:
            if fname not in feature_cols:
                continue
            values = {}
            for row in feature_rows:
                key = str(row.get(id_col, "")).strip()
                try:
                    values[key] = float(row[fname]) if row[fname] not in (None, "", "nan", "NaN") else float("nan")
                except (TypeError, ValueError):
                    values[key] = float("nan")
            tcrdist_feature_maps[fname] = values
        fehlend = requested_tcrdist - set(tcrdist_feature_maps)
        if fehlend and not used_family:
            sys.exit("TCRdist-Featuredatei fehlt angeforderte Spalten: "
                     f"{sorted(fehlend)}")
        if fehlend:
            # Familienmodus: die Registry kennt das ganze Radienraster
            # (RADII_GRID), berechnet ist aber nur, was `--thresholds` im
            # Featurelauf umfasste. Nicht berechnete Radien fallen hier mit
            # Meldung heraus — nicht still, und nicht als Abbruch.
            feat_names = [f for f in feat_names if f not in fehlend]
            print(f"HINWEIS: {len(fehlend)} tcrdist-Radien nicht in der "
                  f"Featuredatei, weggelassen: {', '.join(sorted(fehlend))}")
        hits = sum(1 for r in records if str(r.get("name", "")).strip() in
                   set(str(x.get(id_col, "")).strip() for x in feature_rows))
        print(f"TCRdist-Feature-Join: {hits}/{len(records)} records "
              f"({len(feature_rows)} Feature-Zeilen, ID={id_col})")
        if hits == 0:
            sys.exit("ABBRUCH: kein Record-ID-Treffer fuer --tcrdist-features. "
                     "Die Featuredatei muss aus derselben Recordtabelle erzeugt sein.")

    # Eigene Sequenz-/Repertoirefeatures und AF3-Konfidenzen. Gleicher
    # Vertrag wie oben: Join ueber die Record-ID, Abbruch bei null Treffern,
    # und vollstaendig leere Spalten werden gemeldet statt durchgelassen.
    def _load_feature_csv(path, wanted, what):
        if not path:
            return {}
        if not os.path.exists(path):
            sys.exit(f"{what} nicht gefunden: {path}")
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh)
            rows_ = list(reader)
            cols_ = set(reader.fieldnames or [])
        id_col = next((c for c in ("record_id", "name", "tcr_id") if c in cols_), None)
        if id_col is None:
            sys.exit(f"{what} braucht eine ID-Spalte: record_id, name oder tcr_id")
        maps = {}
        for fname in wanted:
            if fname not in cols_:
                continue
            values = {}
            for row in rows_:
                key = str(row.get(id_col, "")).strip()
                raw = row.get(fname)
                try:
                    values[key] = (float(raw) if raw not in (None, "", "nan", "NaN")
                                   else float("nan"))
                except (TypeError, ValueError):
                    values[key] = float("nan")
            maps[fname] = values
        hits = sum(1 for r in records
                   if str(r.get("name", "")).strip() in
                   {str(x.get(id_col, "")).strip() for x in rows_})
        print(f"{what}-Join: {hits}/{len(records)} records ({len(rows_)} Zeilen)")
        if hits == 0:
            sys.exit(f"ABBRUCH: kein Record-ID-Treffer fuer {what}.")
        leer = [f for f, v in maps.items()
                if all(x != x for x in (v.get(str(r.get("name", "")).strip(),
                                              float("nan")) for r in records))]
        if leer:
            sys.exit(f"ABBRUCH: {what} hat vollstaendig leere Spalten: {leer}. "
                     f"Das war der stille Fehler von K8 — nicht ignorieren.")
        return maps

    extra_feature_maps = {}
    extra_feature_maps.update(_load_feature_csv(
        args.seq_features, SEQ_FEATURES, "Sequenzfeatures"))
    extra_feature_maps.update(_load_feature_csv(
        args.af3_confidence, AF3_CONF_FEATURES, "AF3-Konfidenzen"))
    extra_feature_maps.update(_load_feature_csv(
        args.geometry, GEOMETRY_FEATURES, "Geometriefeatures"))

    # Angefordert, aber in keiner Quelldatei vorhanden? Ohne diese Pruefung
    # laeuft so ein Feature ueber raw_values() in lauter nan und wird von
    # nan_policy="worst" zu einer **konstanten Nullspalte** — ein stiller
    # Beitrag von genau null, ohne Fehlermeldung. Das trifft vor allem eine
    # veraltete seq_features.csv, die die aa_*-Spalten vom 29.10. noch nicht
    # enthaelt. Im Familienmodus wird weggelassen, bei namentlicher
    # Anforderung abgebrochen.
    quellen_tabellen = (("Sequenzfeatures", SEQ_FEATURES, args.seq_features,
                         "--seq-features"),
                        ("AF3-Konfidenzen", AF3_CONF_FEATURES,
                         args.af3_confidence, "--af3-confidence"),
                        ("Geometriefeatures", GEOMETRY_FEATURES,
                         args.geometry, "--geometry"))
    for was, tabelle, pfad, flag in quellen_tabellen:
        if not pfad:
            continue   # Fehlende Datei ist oben schon behandelt.
        fehlt = [f for f in feat_names
                 if f in tabelle and f not in extra_feature_maps]
        if not fehlt:
            continue
        if not used_family:
            sys.exit(f"ABBRUCH: {was} ({flag}) enthaelt angeforderte Spalten "
                     f"nicht: {sorted(fehlt)}. Featuredatei neu erzeugen.")
        feat_names = [f for f in feat_names if f not in fehlt]
        print(f"HINWEIS: {len(fehlt)} Spalten fehlen in {was}, weggelassen: "
              f"{', '.join(sorted(fehlt))}")

    # Studien-Baseline: `data_origin` steht nur in TCRvdb_10_2026.csv, und
    # dort gibt es kein `name`. Der Join laeuft deshalb ueber
    # (Epitop, CDR3alpha, CDR3beta) gegen unsere Spalten (epitope_aa, A3, B3).
    origin = {}
    if args.tcrvdb and os.path.exists(args.tcrvdb):
        key_to_origin = {}
        with open(args.tcrvdb, newline="") as fh:
            for row in csv.DictReader(fh):
                k = (str(row.get("epitope_aa", "")).strip().upper(),
                     str(row.get("cdr3_alpha_aa", "")).strip().upper(),
                     str(row.get("cdr3_beta_aa", "")).strip().upper())
                if all(k):
                    key_to_origin[k] = row.get("data_origin", "")
        hits = 0
        for r in records:
            k = (str(r.get("epitope_aa", "")).strip().upper(),
                 str(r.get("A3", "")).strip().upper(),
                 str(r.get("B3", "")).strip().upper())
            if k in key_to_origin:
                origin[r["name"]] = key_to_origin[k]
                hits += 1
        print(f"Studien-Join: {hits}/{len(records)} Records mit data_origin "
              f"({len(set(origin.values()))} verschiedene Studien)")

    # Waechter gegen den Fehler, der uns zweimal getroffen hat (K8 und
    # 23.10.): eine Featurespalte ist vollstaendig leer, das Modell rechnet
    # klaglos weiter und die Spalte traegt nichts bei. Lieber laut sein.
    static_extra_names = (set(BASELINE_FEATURES) | set(TCRDIST_FEATURES)
                          | set(SEQ_FEATURES) | set(AF3_CONF_FEATURES))
    leere = []
    for f in feat_names:
        werte = [ds_row.get(f) for ds_row in scores.values()] if isinstance(scores, dict) else []
        werte = [v for v in werte if v is not None and v == v]
        if not werte and f not in static_extra_names:
            leere.append(f)
    if leere:
        print(f"WARNUNG: diese Featurespalten sind vollstaendig leer und "
              f"tragen nichts bei: {', '.join(leere)}", file=sys.stderr)

    report = {
        "scores_file": os.path.abspath(args.scores),
        "tcrdist_features_file": (os.path.abspath(args.tcrdist_features)
                                  if args.tcrdist_features else None),
        "records_total": before,
        "records_after_exclude": len(records),
        "excluded_epitopes": sorted(drop),
        "features": feat_names,
        "norm": args.norm,
        "norms_reported": list(norms),
        "max_fpr": args.max_fpr,
        "nan_policy": args.nan_policy,
        "neg_weight": args.neg_weight,
        # L2-Staerke mitschreiben. [29.10.2026] Sie stand bisher in keinem
        # Bericht, und keine Datei unter results/ nennt sie — die Staerke,
        # mit der die 0.861 aus FEATUREWAHL.md Abschnitt 9 entstanden sind,
        # ist damit aus den Artefakten nicht mehr rekonstruierbar. Eine Zahl
        # ohne ihre Regularisierungsstaerke ist nicht nachrechenbar.
        #
        # Zur Lesart: `l2` ist hier **Lambda**, direkt auf den Strafterm
        # (`pen` in LogReg.fit), also gross = stark reguralisiert. Die
        # sklearn-Skripte (diagnostik.py, geometry_report.py, rtr_residual.py
        # u.a.) benutzen dagegen `C`, und sklearn gewichtet die Summe der
        # Verluste mit C — das entspricht Lambda ~ 1/C. "C = 0.1" aus
        # Abschnitt 9 heisst hier also etwa `--l2 10`, "C = 0.3" etwa
        # `--l2 3`. Die Umrechnung ist nur **naeherungsweise** gueltig, weil
        # dieses Modell die Samplegewichte je Epitop auf Mittel 1
        # normalisiert und die sklearn-Skripte das nicht tun. Deshalb wird
        # Lambda bestimmt und nicht umgerechnet.
        "l2": args.l2,
        "conventions": {},
    }

    print("=" * 74)
    print(f"LOEO  |  Features: {', '.join(feat_names)}")
    chance = {"auroc": 0.5, "mcclish": 0.5, "frac": args.max_fpr / 2,
              "raw": args.max_fpr ** 2 / 2}[primary]
    if primary == "auroc":
        print(f"Metrik: voller Macro-AUROC (Wettbewerbsmetrik, K9), "
              f"Zufall = {chance:.3f}")
    else:
        print(f"Metrik: partieller AUC bis FPR {args.max_fpr}, Normierung "
              f"{primary} (Zufall = {chance:.3f})")
    print("=" * 74)

    for convention in ("drop_ambiguous", "ambiguous_neg"):
        labels = load_labels(records, convention)
        if not labels:
            print(f"\n[{convention}] keine Labels gefunden — uebersprungen")
            continue
        # Label-UNabhaengige Features duerfen global gebaut werden.
        # study_positive_rate steht hier bewusst NICHT (FOLD_DEPENDENT).
        static_extra = {
            "freq_inverse": build_frequency_baseline(records),
            "vdjdb_score": {
                r["name"]: (float(r["vdjdb_score"])
                            if str(r.get("vdjdb_score", "")).strip()
                            not in ("", "nan") else float("nan"))
                for r in records
            },
        }
        if nndist:
            static_extra["nndist"] = {
                r["name"]: nndist.get(r["name"], float("nan")) for r in records
            }
        for fname, values in {**tcrdist_feature_maps, **extra_feature_maps}.items():
            static_extra[fname] = {
                r["name"]: values.get(str(r.get("name", "")).strip(), float("nan"))
                for r in records
            }
        ds = Dataset(records, scores, labels, origin)
        n_studies = len(set(origin.get(n) for ep in ds.epitopes
                            for n in ds.names_by_ep[ep]) - {None})

        n_pos = sum(1 for v in labels.values() if v == 1)
        print(f"\n### Konvention: {convention}   "
              f"n = {len(labels)}  (pos {n_pos}, neg {len(labels) - n_pos})")
        if n_studies <= 1:
            print(f"    HINWEIS: nur {n_studies} verschiedene data_origin im "
                  f"Datensatz. `study_positive_rate` ist damit konstant und "
                  f"als Baseline wertlos — nicht als 'geschlagen' lesen.")

        conv = {"n": len(labels), "n_pos": n_pos, "n_studies": n_studies}

        # --- A2: Einzelfeatures, kein Training -------------------------------
        print("\n  A2/A3 — Einzelfeatures, ohne Training")
        singles = {}
        # Welche Features einzeln berichtet werden, ist eine Auswahl (A2/A3).
        # Ihre **Richtung** ist es nicht — die kommt aus ALL_FEATURES, der
        # einen Tabelle. Bis zum 30.10.2026 stand sie hier ein zweites Mal
        # ausgeschrieben; beide Kopien stimmten, aber genau so faengt der
        # K12-Fehler an (falsche Richtung, 0.11 AUROC, keine Meldung).
        # `tests/test_feature_direction.py` prueft die Registry — eine
        # Zweitkopie im Funktionsrumpf sieht er nicht.
        A2_BERICHT = ("minpae_paper", "minpae_paper_pmhc",
                      "ipsae_d0dom_alpha", "ipsae_d0dom_beta",
                      "pae_iface_alpha", "pae_iface_beta", "pae_iface_tcr",
                      "cdr3_plddt", "freq_inverse", "study_positive_rate",
                      "vdjdb_score")
        cand = []
        for fname in A2_BERICHT:
            if fname not in ALL_FEATURES:
                sys.exit(f"A2-Bericht nennt '{fname}', das in ALL_FEATURES "
                         f"fehlt — Richtung unbekannt, Abbruch statt Raten.")
            cand.append((fname, ALL_FEATURES[fname]))
        if nndist:
            cand.append(("nndist", ALL_FEATURES["nndist"]))
        for fname, direction in TCRDIST_FEATURES.items():
            if fname in tcrdist_feature_maps:
                cand.append((fname, direction))
        for fname, direction in cand:
            byn = {}
            for nm in norms:
                macro, per = single_feature(ds, fname, direction, static_extra,
                                            args.nan_policy, nm, args.max_fpr)
                byn[nm] = {"macro": macro, "per_epitope": per}
            singles[fname] = dict(byn[primary], all_norms={
                nm: byn[nm]["macro"] for nm in norms})
            tag = "  <- Baseline" if fname in BASELINE_FEATURES else ""
            if fname == "study_positive_rate" and n_studies <= 1:
                tag += " (konstant, siehe Hinweis)"
            if fname == "nndist":
                tag += " (Organisatoren, offizieller Referenzwert)"
            vals = "  ".join(f"{nm}={byn[nm]['macro']:.4f}" for nm in norms)
            print(f"    {fname:26s} {vals}{tag}")
        conv["singles"] = singles

        # --- A4: Modell ------------------------------------------------------
        feats = [(f, ALL_FEATURES[f]) for f in feat_names]
        m_byn = {}
        l2_per_fold = {}
        for nm in norms:
            l2_gewaehlt = {}
            m_byn[nm] = loeo(ds, feats, static_extra, args.nan_policy,
                             args.neg_weight, args.l2, nm, args.max_fpr,
                             l2_grid, l2_gewaehlt)
            if nm == primary:
                l2_per_fold = dict(l2_gewaehlt)
        macro, per, coefs, notes = m_byn[primary]
        # Der Deckel von drei Features ist mit dem Rahmenwechsel am 23.10.
        # entfallen (E10). Die Ueberschrift nannte trotzdem weiter "max 3" —
        # bei 100 Features eine irrefuehrende Zeile im Bericht. Jetzt steht
        # da, was wirklich gerechnet wurde.
        if l2_per_fold:
            gewaehlt = sorted({v["l2"] for v in l2_per_fold.values()})
            l2_text = ("L2 je Fold innen bestimmt: "
                       + ", ".join(f"{k}" for k in gewaehlt))
        else:
            l2_text = f"L2 {args.l2}"
        print(f"\n  A4 — Modell ({len(feats)} Features, rangnormalisiert, "
              f"{l2_text}, neg_weight {args.neg_weight})")
        if l2_per_fold:
            for ep in sorted(l2_per_fold):
                print(f"      {ep:12s} lambda={l2_per_fold[ep]['l2']}")
            # Schon EIN Fold am Rand heisst: fuer diesen Fold hoerte das
            # Raster auf, bevor das Optimum erreicht war. Die Schwelle lag
            # frueher bei "alle Folds" und war damit zu stumpf — im Lauf vom
            # 29.10. wählten vier von fuenf Folds das groesste Lambda und die
            # Meldung blieb aus, weil ein Fold dazwischen lag.
            oben = sorted(e for e, v in l2_per_fold.items()
                          if v["l2"] == max(l2_grid))
            unten = sorted(e for e, v in l2_per_fold.items()
                           if v["l2"] == min(l2_grid))
            if oben and len(l2_grid) > 1:
                print(f"      HINWEIS: {len(oben)}/{len(l2_per_fold)} Folds "
                      f"waehlen das groesste Lambda {max(l2_grid)} "
                      f"({', '.join(oben)}). Das Optimum liegt dort "
                      f"vermutlich hoeher — Raster nach oben erweitern.",
                      file=sys.stderr)
            if unten and len(l2_grid) > 1:
                print(f"      HINWEIS: {len(unten)}/{len(l2_per_fold)} Folds "
                      f"waehlen das kleinste Lambda {min(l2_grid)} "
                      f"({', '.join(unten)}). Raster nach unten erweitern.",
                      file=sys.stderr)
        print("    " + "  ".join(f"{nm}={m_byn[nm][0]:.4f}" for nm in norms))
        for ep in sorted(per):
            print(f"      {ep:12s} {per[ep]:.4f}  ({primary})")
        conv["model"] = {"macro": macro, "per_epitope": per,
                         "l2_per_fold": l2_per_fold or None,
                         "coef_per_fold": coefs,
                         "all_norms": {nm: m_byn[nm][0] for nm in norms}}

        # --- Gate 1: Inkrementtest ------------------------------------------
        # Konstante Spalten fliegen aus der Baseline-Kombination.
        #
        # Warum, teuer gelernt am 20.10.2026: `data_origin` ist in
        # TCRvdb_10_2026.csv fuer alle 2 034 Zeilen `vdjdb`, und
        # Mehrfachrecords gibt es praktisch keine. `study_positive_rate` und
        # `freq_inverse` sind damit **konstante Spalten**, keine Baselines.
        # Das "Baselinemodell" war deshalb `nndist` plus zwei Konstanten, und
        # die 0.0013, um die es `nndist` allein uebertraf, waren
        # Anpassungsrauschen der Regression — keine geschlagene Latte.
        # Die ehrliche Latte ist `nndist` allein.
        def is_constant(fname):
            vals = [static_extra.get(fname, {}).get(n)
                    for ep in ds.epitopes for n in ds.names_by_ep[ep]]
            vals = [v for v in vals
                    if v is not None and not (isinstance(v, float) and np.isnan(v))]
            return len(set(vals)) <= 1

        cand_base = [("freq_inverse", "higher_better"),
                     ("study_positive_rate", "higher_better")]
        if nndist:
            cand_base.append(("nndist", "lower_better"))
        base_feats, dropped = [], []
        for fname, direction in cand_base:
            # study_positive_rate wird pro Fold gebaut und ist hier nicht in
            # static_extra; sie ist konstant, sobald es nur eine Studie gibt.
            const = (n_studies <= 1 if fname == "study_positive_rate"
                     else is_constant(fname))
            (dropped if const else base_feats).append(fname)
        for fname in dropped:
            print(f"    HINWEIS {fname}: konstant, nicht verwendbar — "
                  f"aus der Baseline-Kombination entfernt")
        # Fast-konstante Spalten sind das subtilere Problem: `freq_inverse`
        # ist nicht konstant (es gibt fuenf Dubletten), traegt aber praktisch
        # keine Variation. Darum die Verteilung ausweisen, statt sie per
        # Schwellenwert wegzudefinieren — eine Schwelle waere Tuning.
        for fname in base_feats:   # noch Namen, nicht Paare
            vals = [static_extra.get(fname, {}).get(n)
                    for ep in ds.epitopes for n in ds.names_by_ep[ep]]
            vals = [v for v in vals if v is not None
                    and not (isinstance(v, float) and np.isnan(v))]
            if not vals:
                continue
            uniq = len(set(vals))
            modal = max(Counter(vals).values())
            share = modal / len(vals)
            conv.setdefault("baseline_variation", {})[fname] = {
                "n_distinct": uniq, "modal_share": share}
            if share > 0.99:
                print(f"    HINWEIS {fname}: {uniq} verschiedene Werte, "
                      f"{share:.1%} davon identisch — faktisch konstant. Ein "
                      f"Vorsprung der Kombination darueber ist Anpassungsrauschen")
        base_feats = [(f, BASELINE_FEATURES[f]) for f in base_feats]
        conv["baselines_constant"] = dropped
        b_macro, b_per, _, b_notes = loeo(ds, base_feats, static_extra,
                                          args.nan_policy, args.neg_weight,
                                          args.l2, primary, args.max_fpr)
        for n in b_notes:
            print(f"    HINWEIS {n}")
        # Die Latte ist die *staerkste* triviale Vergleichsgroesse, nicht ihr
        # Mittel: das Baselinemodell und jede Baseline einzeln.
        # Konstante Spalten zaehlen hier NICHT mit: eine Baseline bei 0.4999,
        # die aus einer einwertigen Spalte kommt, ist nicht geschlagen worden,
        # sondern war nie eine Messung.
        rivals = {}
        if len(base_feats) > 1:
            rivals["baselinemodell"] = (b_macro, b_per)
        for fname in BASELINE_FEATURES:
            if fname in singles and fname not in dropped:
                rivals[fname] = (singles[fname]["macro"],
                                 singles[fname]["per_epitope"])
        if not rivals:
            print("    HINWEIS: keine verwendbare Baseline — Gate 1 ist auf "
                  "dieser Datenbasis nicht entscheidbar")
            rivals["keine"] = (float("nan"), {})
        hardest, (h_macro, h_per) = max(
            rivals.items(),
            key=lambda kv: (-1e9 if np.isnan(kv[1][0]) else kv[1][0]))
        delta = macro - h_macro
        same_sign = sum(1 for ep in per
                        if ep in h_per and per[ep] > h_per[ep])
        print(f"\n  GATE 1 — Inkrementtest  (Normierung {primary})")
        for name, (v, _) in sorted(rivals.items(), key=lambda kv: -kv[1][0]):
            print(f"    {name:26s} {v:.4f}"
                  + ("   <- haerteste Latte" if name == hardest else ""))
        print(f"    {'mit Strukturfeatures':26s} {macro:.4f}")
        print(f"    Delta = {delta:+.4f}  "
              f"(besser in {same_sign} von {len(per)} Epitopen)")
        verdict = ("Strukturfeatures tragen bei" if delta > 0 and same_sign >= 3
                   else "KEIN belastbarer Beitrag — siehe Gate 1 in ENTSCHEIDUNGEN.md")
        print(f"    -> {verdict}")
        print(f"    ACHTUNG: effektives n = {len(per)} Epitope, SE grob "
              f"0.05-0.10. Ein Delta unter ~0.03 ist nicht von Rauschen zu "
              f"trennen.")
        conv["gate1"] = {"baseline_macro": b_macro, "model_macro": macro,
                         "hardest_baseline": hardest,
                         "hardest_baseline_macro": h_macro,
                         "rivals": {k: v[0] for k, v in rivals.items()},
                         "norm": primary,
                         "delta": delta, "better_in": same_sign,
                         "n_epitopes": len(per), "verdict": verdict}

        report["conventions"][convention] = conv

    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as fh:
            json.dump(report, fh, indent=2, default=str)
        print(f"\nBericht -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
