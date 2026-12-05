#!/usr/bin/env python3
"""Compute same-epitope paired-chain tcrdist3 and clustering features.

Input is the project's record CSV (e.g. immrep26_nettcrfold.csv) or Kaggle
 test.csv. The script detects common column names, but accepts explicit column
 overrides. It writes one row per input record, keyed by record_id.

Features are label-independent and are computed separately within each epitope:
  td_neighbors_r<R>       number of other TCRs with paired distance < R
  td_component_size_r<R>  size of the connected component in the <R graph
  td_nearest_distance     distance to the nearest other TCR in the same epitope
                          (radius-free, emitted once)

The input must contain paired CDR3 alpha/beta sequences and alpha/beta V/J genes.
Use IMGT gene columns where available. No labels are read by this script.

Zur Radiuswahl (23.10. -> 29.10.2026)
-------------------------------------
Frueher gab es **einen** Radius, 120, den Konventionswert fuer gepaarte
Ketten aus der tcrdist-Literatur. Der Radius war per `--threshold`
einstellbar, die Spalten hiessen aber in jedem Fall `*_120` — ein Sweep
schrieb also Dateien, die bei jedem Radius 120 behaupteten. Deshalb heissen
die Spalten jetzt nach ihrem Radius.

**Der Radius wird nicht mehr ausgewaehlt.** `--thresholds 60,90,120,150,200`
rechnet alle Radien in einem Lauf und uebergibt sie der L2-Regression als
mehrere Spalten. Begruendung: `docs/FEATUREWAHL.md` Abschnitt 9 — auf fuenf
Kalibrierepitopen kostet jede Auswahl mehr Optimismus (+0.029 bei freier
Suche) als sie echten Wert bringt, waehrend das nicht-auswaehlende
Vollmodell bei +0.001 liegt. Die Distanzmatrix wird ohnehin nur einmal je
Epitop berechnet; weitere Radien sind praktisch gratis.

Wer trotzdem **einen** Radius berichten muss, waehlt ihn per *innerer* LOEO
wie das C der Regression, nie auf dem gehaltenen Epitop.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict, deque

import numpy as np

# pandas wird erst in main() importiert. Grund: `loeo_model._load_direction`
# fuehrt dieses Modul aus, um DIRECTION zu lesen, und faengt jeden Fehler
# still ab (`except Exception: return {}`). Mit einem pandas-Import auf
# Modulebene wuerden auf einer numpy-only-Umgebung — der Fall auf <cluster> und
# in der Testsuite — alle tcrdist-Features **lautlos** aus der Registry
# fallen. Das ist genau die Fehlerklasse von K8.

ALIASES = {
    "id": ["name", "record_id", "tcr_id"],
    "epitope": ["epitope_aa", "epitope"],
    "cdr3_a_aa": ["cdr3_alpha_aa", "cdr3_a_aa", "A3", "cdr3a"],
    "cdr3_b_aa": ["cdr3_beta_aa", "cdr3_b_aa", "B3", "cdr3b"],
    "v_a_gene": ["TRAV_IMGT", "TRAV_vdjdb", "v_a_gene", "TRAV", "trav"],
    "j_a_gene": ["TRAJ_IMGT", "TRAJ_vdjdb", "j_a_gene", "TRAJ", "traj"],
    "v_b_gene": ["TRBV_IMGT", "TRBV_vdjdb", "v_b_gene", "TRBV", "trbv"],
    "j_b_gene": ["TRBJ_IMGT", "TRBJ_vdjdb", "j_b_gene", "TRBJ", "trbj"],
}
CLONE_COLS = ["cdr3_a_aa", "v_a_gene", "j_a_gene",
              "cdr3_b_aa", "v_b_gene", "j_b_gene"]

# Radien, fuer die `loeo_model.py` Spaltennamen kennt. Ein Radius ausserhalb
# dieses Rasters laesst sich rechnen, wird vom Modell aber als "unbekanntes
# Feature" abgelehnt — das Skript warnt dann.
RADII_GRID = (40, 60, 80, 90, 100, 120, 150, 180, 200, 240)
DEFAULT_RADII = (60, 90, 120, 150, 200)

# Radiusfreie Features.
RADIUS_FREE = ["td_nearest_distance"]


def neighbor_col(radius: float) -> str:
    return f"td_neighbors_r{_radius_tag(radius)}"


def component_col(radius: float) -> str:
    return f"td_component_size_r{_radius_tag(radius)}"


def _radius_tag(radius: float) -> str:
    """120.0 -> '120', 97.5 -> '97p5'. Spaltennamen bleiben so CSV-tauglich."""
    if float(radius).is_integer():
        return str(int(radius))
    return str(radius).replace(".", "p")


def feature_names(radii) -> list[str]:
    """Spalten in Ausgabereihenfolge: je Radius zwei, dann die radiusfreien.

    Bei Radius 120 kommen zusaetzlich die historischen Namen
    `td_neighbors_120`/`td_component_size_120` dazu (wertgleich), damit
    bestehende Befehle, `results/*.json` und `docs/` weiter aufgehen.
    """
    names: list[str] = []
    for r in radii:
        names += [neighbor_col(r), component_col(r)]
    if any(float(r) == 120.0 for r in radii):
        names += LEGACY_120
    return names + RADIUS_FREE


LEGACY_120 = ["td_neighbors_120", "td_component_size_120"]

# Richtung je Feature — gross = eher validierend. Genau einmal hier, im
# erzeugenden Skript; `loeo_model.py` importiert sie (wie bei seq_features).
# Nachbarschaft gross = konvergent = eher echt, Distanz klein = aehnlich.
DIRECTION = {}
for _r in RADII_GRID:
    DIRECTION[neighbor_col(_r)] = "higher_better"
    DIRECTION[component_col(_r)] = "higher_better"
for _name in LEGACY_120:
    DIRECTION[_name] = "higher_better"
DIRECTION["td_nearest_distance"] = "lower_better"

# Rueckwaertskompatibel: frueher die drei Namen des 120er-Laufs.
FEATURES = LEGACY_120 + RADIUS_FREE


def detect_column(df: pd.DataFrame, role: str, override: str | None) -> str:
    if override:
        if override not in df.columns:
            raise ValueError(f"Column override for {role}={override!r} not found. "
                             f"Columns: {list(df.columns)}")
        return override
    # Case-insensitive lookup; prefer the first alias in the declared order.
    lower = {str(c).strip().lower(): c for c in df.columns}
    for candidate in ALIASES[role]:
        if candidate.lower() in lower:
            return lower[candidate.lower()]
    raise ValueError(f"Could not detect column for {role}. Tried: {ALIASES[role]}")


def normalize_gene(value: object, role: str) -> str:
    """Normalize IMGT alpha V names such as TRAV14_DV4*01 to TRAV14/DV4*01."""
    # Pandas-freie NaN/None-Pruefung, damit dieses Modul ohne pandas
    # importierbar bleibt (siehe Anmerkung am Import).
    if value is None or (isinstance(value, float) and value != value):
        return ""
    gene = str(value).strip().replace(" ", "")
    if not gene:
        return ""
    if role == "v_a_gene":
        gene = gene.replace("_DV", "/DV")
    return gene


def connected_component_sizes(distance: np.ndarray, threshold: float) -> np.ndarray:
    """Connected-component size for an undirected graph with distance < threshold."""
    n = distance.shape[0]
    adjacency = distance < threshold
    np.fill_diagonal(adjacency, False)
    sizes = np.zeros(n, dtype=np.int64)
    seen = np.zeros(n, dtype=bool)
    for start in range(n):
        if seen[start]:
            continue
        queue = deque([start])
        seen[start] = True
        component = []
        while queue:
            i = queue.popleft()
            component.append(i)
            for j in np.flatnonzero(adjacency[i]):
                if not seen[j]:
                    seen[j] = True
                    queue.append(int(j))
        sizes[component] = len(component)
    return sizes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", required=True, help="Input record CSV")
    parser.add_argument("--out", required=True, help="Output feature CSV")
    parser.add_argument("--thresholds", default=",".join(str(r) for r in DEFAULT_RADII),
                        help="Comma-separated paired-chain tcrdist radii, all "
                             "computed in one pass (default: %(default)s). The "
                             "radius is deliberately not selected; see the "
                             "module docstring and docs/FEATUREWAHL.md section 9.")
    parser.add_argument("--threshold", type=float, default=None,
                        help="Deprecated single-radius form, kept so old "
                             "commands still run. Overrides --thresholds.")
    for role in ALIASES:
        parser.add_argument(f"--col-{role.replace('_', '-')}", default=None,
                            help=f"Override detected input column for {role}")
    args = parser.parse_args(argv)

    import pandas as pd

    if args.threshold is not None:
        radii = [float(args.threshold)]
        print(f"NOTE: --threshold {args.threshold} given; --thresholds ignored. "
              f"Columns are named after the radius, not '_120'.")
    else:
        try:
            radii = [float(x) for x in str(args.thresholds).split(",") if x.strip()]
        except ValueError as exc:
            raise SystemExit(f"--thresholds must be numbers: {args.thresholds!r}") from exc
    if not radii:
        raise SystemExit("--thresholds is empty")
    if any(r <= 0 for r in radii):
        raise SystemExit(f"radii must be positive: {radii}")
    # Duplikate raus, Reihenfolge erhalten.
    radii = list(dict.fromkeys(radii))
    off_grid = [r for r in radii if float(r) not in {float(g) for g in RADII_GRID}]
    if off_grid:
        print(f"WARNING: radii {off_grid} are outside RADII_GRID {list(RADII_GRID)}. "
              f"The columns will be written, but loeo_model.py will reject them as "
              f"unknown features until you add them to RADII_GRID here.", file=sys.stderr)
    out_features = feature_names(radii)
    print(f"Radii: {', '.join(_radius_tag(r) for r in radii)} "
          f"-> {len(out_features)} feature columns")

    df = pd.read_csv(args.records, dtype=str, keep_default_na=True)
    if df.empty:
        raise SystemExit(f"Input CSV is empty: {args.records}")

    selected = {}
    for role in ALIASES:
        override = getattr(args, f"col_{role.replace('-', '_')}")
        selected[role] = detect_column(df, role, override)
    print("Input column mapping:")
    for role, col in selected.items():
        print(f"  {role:12s} <- {col}")

    work = pd.DataFrame({role: df[col] for role, col in selected.items()})
    work = work.rename(columns={
        "id": "record_id", "epitope": "epitope_aa"
    })
    work["record_id"] = work["record_id"].astype(str).str.strip()
    if work["record_id"].duplicated().any():
        dup = work.loc[work["record_id"].duplicated(), "record_id"].head().tolist()
        raise SystemExit(f"record IDs must be unique; duplicates include {dup}")

    for col in ("cdr3_a_aa", "cdr3_b_aa"):
        work[col] = work[col].fillna("").astype(str).str.strip().str.upper()
    for col in ("v_a_gene", "j_a_gene", "v_b_gene", "j_b_gene"):
        work[col] = work[col].map(lambda x: normalize_gene(x, col))
    work["epitope_aa"] = work["epitope_aa"].fillna("").astype(str).str.strip().str.upper()

    # Preserve every input record in the output; records lacking any required
    # sequence/gene field receive NaN features rather than silently disappearing.
    valid_mask = work["epitope_aa"].ne("")
    for col in CLONE_COLS:
        valid_mask &= work[col].ne("")
    valid = work.loc[valid_mask].copy()
    if valid.empty:
        raise SystemExit("No records have all required CDR3/V/J fields.")

    try:
        from tcrdist.repertoire import TCRrep
    except ImportError as exc:
        raise SystemExit("tcrdist3 is not installed in this Python environment. "
                         "Install the project's pinned tcrdist3 dependency first.") from exc

    # Initialize NaNs for every record, then fill only records successfully scored.
    feature_by_key: dict[tuple[str, ...], dict[str, float]] = {}
    n_scored = 0
    for epitope, ep_rows in valid.groupby("epitope_aa", sort=True):
        # One distance node per distinct paired clonotype in this epitope.
        clones = ep_rows[CLONE_COLS].drop_duplicates().reset_index(drop=True)
        clones["count"] = 1
        clones["subject"] = "immrep26"
        print(f"Scoring {epitope}: {len(ep_rows)} records, "
              f"{len(clones)} unique paired clonotypes")
        try:
            tr = TCRrep(cell_df=clones, organism="human", chains=["alpha", "beta"],
                        compute_distances=True)
        except Exception as exc:
            raise SystemExit(
                f"tcrdist3 failed for epitope {epitope}. Check that V/J gene names "
                f"are recognized by the installed tcrdist3 gene database. "
                f"First input genes: {clones[CLONE_COLS[1:3] + CLONE_COLS[4:6]].head(3).to_dict('records')}\n"
                f"Original error: {type(exc).__name__}: {exc}"
            ) from exc

        scored_clones = tr.clone_df.reset_index(drop=True)
        if not all(c in scored_clones.columns for c in CLONE_COLS):
            raise SystemExit("tcrdist3 clone_df does not contain expected clonotype columns: "
                             f"{list(scored_clones.columns)}")
        if not hasattr(tr, "pw_alpha") or not hasattr(tr, "pw_beta"):
            raise SystemExit("tcrdist3 did not produce pw_alpha/pw_beta matrices; "
                             "check the installed tcrdist3 version/API.")
        D = np.asarray(tr.pw_alpha, dtype=float) + np.asarray(tr.pw_beta, dtype=float)
        if D.shape != (len(scored_clones), len(scored_clones)):
            raise SystemExit(f"Distance matrix shape {D.shape} does not match "
                             f"{len(scored_clones)} scored clonotypes for {epitope}.")

        # Use the actual order in tr.clone_df; TCRrep can reorder/aggregate rows.
        # Die Distanzmatrix ist der teure Teil und wird einmal berechnet; jeder
        # weitere Radius ist ein Schwellenvergleich darauf.
        sizes_by_radius = {r: connected_component_sizes(D, r) for r in radii}
        for i, row in scored_clones.iterrows():
            key = (str(epitope),) + tuple(str(row[c]) for c in CLONE_COLS)
            distances = D[i].copy()
            if i < len(distances):
                distances[i] = np.inf
            finite = distances[np.isfinite(distances)]
            nearest = float(np.min(finite)) if finite.size else float("nan")
            values: dict[str, float] = {}
            for r in radii:
                values[neighbor_col(r)] = float(np.sum(distances < r))
                values[component_col(r)] = float(sizes_by_radius[r][i])
            if any(float(r) == 120.0 for r in radii):
                values["td_neighbors_120"] = values[neighbor_col(120.0)]
                values["td_component_size_120"] = values[component_col(120.0)]
            values["td_nearest_distance"] = nearest
            feature_by_key[key] = values
        n_scored += len(scored_clones)

    output = []
    missing_feature_rows = 0
    for _, row in work.iterrows():
        key = (str(row["epitope_aa"]),) + tuple(str(row[c]) for c in CLONE_COLS)
        values = feature_by_key.get(key)
        if values is None:
            missing_feature_rows += 1
            values = {f: float("nan") for f in out_features}
        output.append({
            "record_id": row["record_id"],
            "epitope_aa": row["epitope_aa"],
            **values,
        })
    result = pd.DataFrame(output, columns=["record_id", "epitope_aa", *out_features])
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    result.to_csv(args.out, index=False, na_rep="nan")
    print(f"\nWrote {len(result)} rows to {args.out}")
    print(f"Feature rows with values: {len(result) - missing_feature_rows}/{len(result)}")
    if missing_feature_rows:
        print(f"WARNING: {missing_feature_rows} records have missing required fields "
              "or were not retained by tcrdist3; inspect them before modeling.")

    # Ein zu kleiner Radius liefert ueberall 0 Nachbarn, ein zu grosser
    # ueberall n-1: beides sind konstante Spalten, die unter der
    # Rangnormalisierung nichts tragen. Im Sweep ist das die Information,
    # welche Radien ueberhaupt informativ sind.
    constant = []
    for col in out_features:
        series = result[col].dropna()
        if len(series) and series.nunique() <= 1:
            constant.append(f"{col}={series.iloc[0]:g}")
    if constant:
        print(f"WARNING: constant columns, no signal under per-epitope rank "
              f"normalization: {', '.join(constant)}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
