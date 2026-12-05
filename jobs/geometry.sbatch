#!/bin/bash
#SBATCH --account=CHANGEME
#SBATCH --partition=cpu
#SBATCH --job-name=af3geom
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=logs/geom_%j.out
#SBATCH --error=logs/geom_%j.err
#
# Geometrie aus den model.cif. REIN CPU, keine GPU, keine AF3-Inferenz.
#
# **1 Kern, nicht 8** — das ist die Lehre aus K7: af3_score.py ist
# single-threaded, und mit 8 angeforderten Kernen passte der Job nicht ins
# Backfill der drainierenden cpu-Partition (6 freie Kerne) und wartete
# hinter Jobs mit 72-100 Kernen. Mit 1 Kern startete er sofort.
# af3_geometry.py ist ebenfalls single-threaded.
#
# **Das Abrechnungskonto ist nur fuer eine Partition freigegeben** (K7). Die
# uebrigen lehnen mit "Invalid account/partition combination" ab.
#
# Immer mit sbatch starten, nie mit bash: der Login-Knoten unterstuetzt
# X86_V2 nicht, numpy bricht dort ab.
#
# Warum dieser Job ueberhaupt auf den Cluster muss (K7 verlangt die
# Begruendung): die Atomkoordinaten stehen **nur** in den model.cif. Anders
# als beim Fehlgriff vom 20.10. wird hier keine confidences.json gelesen
# (12.7 GB), sondern nur die .cif des **einen** gewaehlten Seeds.
#
# ⚠ NAMENSFALLE, behoben 30.10.2026. Die Seedwahl las bis dahin
#   $S/collected_af3metrics.csv — und die ist auf dem Cluster die
#   ORIGINALTABELLE vom 9. Oktober mit nur 2 642 Records. Es fehlen genau
#   die drei am 20.10. nachgefalteten Komplexe, alle LLWNGPMAV:
#     <record-id:LLWNGPMAV>, <record-id:LLWNGPMAV>, <record-id:LLWNGPMAV>
#   Fuer die fiel die Seedwahl auf seed-1 zurueck statt auf den nach
#   minpae_paper besten — eine andere Auswahlregel als fuer alle uebrigen.
#   Besonders unguenstig, weil LLWNGPMAV ein privates Epitop ist und das
#   mit der staerksten AF3-Spur.
#
#   Die Falle: sync_cluster_data.sh laedt allresults_merged.csv (2 645,
#   aktuell) herunter und benennt sie LOKAL in collected_af3metrics.csv um,
#   damit alte Aufrufe gueltig bleiben. Derselbe Dateiname bedeutet lokal
#   also die neue und auf dem Cluster die alte Tabelle. Dieser Job liest
#   jetzt $P/af3_output/structInference/allresults_merged.csv direkt.
#   Gegenprobe: `Seedwahl aus ...: 2645 Records mit minpae_paper` im Log,
#   und 0 Records mit seed_fallback=1.
#
# Laufzeit [gemessen 30.10.2026 auf einem CPU-Knoten]: **0.70 s/Record**,
# also rund 31 min fuer alle 2 645. Die Wandzeit stand bis dahin auf 6 h,
# geschaetzt aus der Annahme, die Shrake-Rupley-SASA mit 192 Kugelpunkten
# daure ~8 s/Record. Sie ist zehnmal billiger. --time steht jetzt auf 1:30,
# also dreifacher Reserve, statt auf einem Vielfachen davon.
# `--sphere-points` muss deshalb NICHT reduziert werden.
#
# Aufruf:
#   sbatch jobs/geometry.sbatch
# Probelauf ueber 20 Records, bevor alles laeuft (14 s):
#   OUT=$W/results/geom_probe.csv sbatch jobs/geometry.sbatch --limit 20
set -euo pipefail

W="${ARBEIT:?ARBEIT auf das eigene Arbeitsverzeichnis setzen}"
P="${STRUKTUREN:?STRUKTUREN auf das Strukturarchiv setzen}"
S="$P/af3_output/structInference/json_unpairedMSA_onqueryTemplate"
OUT="${OUT:-$W/results/geometry_$(date +%Y%m%d).csv}"

mkdir -p "$W/logs" "$W/results"

echo "Knoten:   $(hostname)"
echo "Start:    $(date -Is)"
echo "Struktur: $S"
echo "Output:   $OUT"

"$W/.venv/bin/python" "$W/scripts/af3_geometry.py" \
    --struct-root "$S" \
    --records "$P/immrep26_nettcrfold.csv" \
    --metrics "$P/af3_output/structInference/allresults_merged.csv" \
    --seed-select minpae_paper \
    --out "$OUT" \
    "$@"

echo "Ende:     $(date -Is)"
wc -l "$OUT"
echo
echo "Jetzt lokal holen und auswerten:"
echo "  scp <cluster>:$OUT <clusterdata>/geometry.csv"
echo "  python3 scripts/geometry_report.py --geometry <clusterdata>/geometry.csv ..."
