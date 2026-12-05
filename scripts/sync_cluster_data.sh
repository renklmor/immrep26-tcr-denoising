#!/usr/bin/env bash
# Holt die Clusterdaten, die das Modell braucht, in ein lokales Verzeichnis.
#
# **Nur lesen.** Auf dem Cluster wird nichts angelegt, geaendert oder
# gestartet; das Skript laeuft ausschliesslich mit `scp`/`ssh cat`.
#
# Stand 23.10.2026: Die Betreuung hat drei Komplexe nachgefaltet
# (<record-id:LLWNGPMAV>, <record-id:LLWNGPMAV>, <record-id:LLWNGPMAV>) und
# das Archiv damit auf 2 645 Records gebracht. Die betroffenen Dateien
# gehoerten bis zuletzt der Gruppe `<gruppe-fremd>`, in der wir nicht
# sind — bis das behoben ist, schlaegt der Abruf hier mit "Permission denied"
# fehl. Das Skript sagt das deutlich, statt stillschweigend die alten Daten
# stehen zu lassen.
#
#   ./scripts/sync_cluster_data.sh <zielverzeichnis>
#
set -euo pipefail

ZIEL="${1:-}"
HOST="${CLUSTER_HOST:?CLUSTER_HOST auf den Clusterhost setzen}"
P="${PROJEKT:?PROJEKT auf das Projektverzeichnis setzen}"
S="$P/immrep26-af3-structures"

if [[ -z "$ZIEL" ]]; then
    echo "Aufruf: $0 <zielverzeichnis>" >&2
    exit 2
fi
mkdir -p "$ZIEL"

# Quelle -> Zielname. Die Metriktabelle heisst lokal weiter
# collected_af3metrics.csv, damit bestehende Aufrufe gueltig bleiben.
declare -a DATEIEN=(
    "$S/immrep26_nettcrfold.csv|immrep26_nettcrfold.csv"
    "$S/af3_output/structInference/allresults_merged.csv|collected_af3metrics.csv"
    "$S/af3_output/structInference/allresults_merged_expanded.csv|allresults_merged_expanded.csv"
    "$P/TCRvdb_10_2026.csv|TCRvdb_10_2026.csv"
    "$S/PROVENANCE.md|PROVENANCE.md"
)

echo "Quelle: $HOST:$S"
echo "Ziel:   $ZIEL"
echo

gesperrt=0
for eintrag in "${DATEIEN[@]}"; do
    quelle="${eintrag%%|*}"
    name="${eintrag##*|}"
    if ssh -o ConnectTimeout=10 "$HOST" "test -r '$quelle'"; then
        scp -q "$HOST:$quelle" "$ZIEL/$name"
        zeilen=$(wc -l < "$ZIEL/$name" | tr -d ' ')
        printf '  ok        %-36s %8s Zeilen\n' "$name" "$zeilen"
    else
        gruppe=$(ssh -o ConnectTimeout=10 "$HOST" "stat -c %G '$quelle' 2>/dev/null" || echo "?")
        printf '  GESPERRT  %-36s Gruppe: %s\n' "$name" "$gruppe"
        gesperrt=$((gesperrt + 1))
    fi
done

echo
if (( gesperrt > 0 )); then
    cat >&2 <<'HINWEIS'
WARNUNG: Dateien sind nicht lesbar. Das liegt an der Gruppe, nicht am Ort.
Die Betreuung muss einmalig korrigieren:

    chgrp -R <gruppe> \
      <STRUKTUREN>

Beim naechsten Kopieren `cp`/`rsync` ohne -p/-a verwenden, dann greift das
setgid-Bit des Zielordners von selbst.
HINWEIS
    exit 1
fi

echo "Vollstaendig. Naechste Schritte (alle lokal, kein Clusterjob):"
echo "  1. scripts/af3_confidence.py  --metrics <ziel>/collected_af3metrics.csv ..."
echo "  2. scripts/seq_features.py    --records <test.csv> ..."
echo "  3. scripts/loeo_model.py      --features all ..."
