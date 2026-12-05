#!/bin/bash
#SBATCH --account=CHANGEME
#SBATCH --partition=cpu
#SBATCH --job-name=af3score
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/score_%j.out
#SBATCH --error=logs/score_%j.err
#
# Scoring der fertigen AF3-Vorhersagen. REIN CPU — keine GPU, keine
# AF3-Inferenz. Das hier rechnet nichts vorher, es liest nur aus.
#
# Immer mit sbatch starten, nie mit bash:
#   - der Login-Knoten unterstuetzt X86_V2 nicht, numpy bricht dort ab
#   - ENTSCHEIDUNGEN.md, harte Regel: Jobs ueber sbatch
#
# Aufruf:
#   sbatch jobs/score_af3.sbatch [weitere Flags fuer af3_score.py]
# Beispiel (nur Kalibrierungsepitope):
#   sbatch jobs/score_af3.sbatch --epitopes YLQPRTFLL,TTDPSFLGRY
set -euo pipefail

W="${ARBEIT:?ARBEIT auf das eigene Arbeitsverzeichnis setzen}"
P="${STRUKTUREN:?STRUKTUREN auf das Strukturarchiv setzen}"
S="$P/af3_output/structInference/json_unpairedMSA_onqueryTemplate"
OUT="${OUT:-$W/results/scores_$(date +%Y%m%d).csv}"

echo "Knoten:   $(hostname)"
echo "Start:    $(date -Is)"
echo "Struktur: $S"
echo "Output:   $OUT"

"$W/.venv/bin/python" "$W/scripts/af3_score.py" \
    --struct-root "$S" \
    --records "$P/immrep26_nettcrfold.csv" \
    --metrics "$S/collected_af3metrics.csv" \
    --out "$OUT" \
    "$@"

echo "Ende:     $(date -Is)"
wc -l "$OUT"
