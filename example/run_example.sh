#!/usr/bin/env bash
# TideCluster test example: two small tomato inputs, all main features, about 15 min on 2 CPUs.
# See example/README.md.
#
# Usage:  ./run_example.sh [OUTDIR]        (default OUTDIR: ./output next to this script)
# Env:    CPU (default 2)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=$(realpath -m "${1:-$HERE/output}")
CPU=${CPU:-2}
DATA=$HERE/data
LIB=$DATA/solanum_custom_library_v4.fasta
SAMPLES="Solanum_lycopersicum_win Solanum_pennellii_win"

mkdir -p "$OUT"
LOG=$OUT/run_example.log
say(){ echo "[$(date -Is)] $*" | tee -a "$LOG"; }
say "TideCluster $(TideCluster.py --version 2>&1 | tail -1); CPU=$CPU; out=$OUT"

for S in $SAMPLES; do
  D=$OUT/$S
  if [ -f "$D/tc_index.html" ]; then say "skip $S (done)"; continue; fi
  mkdir -p "$D"
  say "START $S"
  ( cd "$D" && TideCluster.py run_all -c "$CPU" -pr tc -f "$DATA/$S.fasta.gz" \
      --long -l "$LIB" --kite_rescore_max_period 15000 -M 10000 > run.log 2>&1 )
  say "END   $S"
done

C=$OUT/comparative
mkdir -p "$C"
{ printf 'input_dir\tsample_code\ttidecluster_prefix\n'
  for S in $SAMPLES; do printf '%s\t%s\ttc\n' "$OUT/$S" "$S"; done; } > "$C/comparative_input.tsv"
if [ ! -f "$C/results/.done" ]; then
  rm -rf "$C/results"
  say "START comparative"
  ( cd "$C" && tc_comparative_analysis.R -i comparative_input.tsv -c "$CPU" -o results \
      --coverage_mode min --min_coverage 0.2 --min_identity 70 --lowcomplexity_mask 0 \
      --deterministic > run.log 2>&1 &&
    tc_summarize_comparative_analysis.R -i results -o trc_comparative_report.html >> run.log 2>&1 )
  touch "$C/results/.done"
  say "END   comparative"
fi

python3 "$HERE/summarize_example.py" "$OUT" "$HERE/expected_features.tsv" | tee -a "$LOG"
