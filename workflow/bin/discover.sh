#!/usr/bin/env bash
# REDItools3 genome-wide mismatch discovery (all 12 substitution types; strand-agnostic counting,
# D-011). Primary chromosomes only. Reads were already filtered to unique proper-pair primary
# non-duplicate alignments; -q 255 re-asserts STAR uniqueness. -bq 25 (proposal), read-end 5 bases
# ignored (-mbp/-Mbp; read-position bias control), positions with coverage >= 5 reported.
#   discover.sh <sample> <bam> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; t="$3"; out="$4"; mkdir -p "$out"; cd "$out"
regions=$(for c in $(seq 1 22) X Y; do printf 'chr%s ' "$c"; done)
: > "$s.reditools.txt"
for r in $regions; do
  python -m reditools analyze "$bam" -g "$r" -q 255 -bq 25 -mbp 5 -Mbp 5 -l 5 -s 0 \
     -t "$t" -w 5000000 --temp-dir "$PWD" -o "_$r.txt"
  if [ "$r" = chr1 ]; then cat "_$r.txt"; else tail -n +2 "_$r.txt"; fi >> "$s.reditools.txt"
  rm -f "_$r.txt"
done
bgzip -f -@ "$t" "$s.reditools.txt"
echo DISCOVER_OK
