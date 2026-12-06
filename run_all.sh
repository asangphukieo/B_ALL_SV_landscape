#!/usr/bin/env bash
# Run the full screen and summarise Figures 4-5.
# Usage: bash run_all.sh [samples_ont.tsv] [samples_ogm.tsv] [cgc_genes.txt] [outdir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ONT=${1:-$HERE/example/samples_ont.tsv}; OGM=${2:-$HERE/example/samples_ogm.tsv}
CGC=${3:-$HERE/ref/cgc_v102_genes.txt}; OUT=${4:-$HERE/results}
EXP=$HERE/expected_output
mkdir -p "$OUT"; cd "$OUT"
bash "$HERE/scripts/screen_ONT.sh"          "$ONT" "$CGC" "$EXP/published_S5_long.csv" S5_ONT
bash "$HERE/scripts/screen_OGM.sh"          "$OGM" "$CGC" "$EXP/published_S6_long.csv" S6_OGM
python3 "$HERE/scripts/summarize_fig4_fig5.py" "$OUT" | tee figure4_5_summary.txt
