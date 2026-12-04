#!/usr/bin/env bash
# Re-quantify every sample at the cohort union of high-confidence A>G sites (no minimum edits,
# coverage >= 1 reported) so the matrix can separate "0% edited with adequate coverage" from
# "not measurable". Same read/base filters as discovery.
#   quantify.sh <sample> <bam> <hc_ag_sites.bed> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; bed="$3"; t="$4"; out="$5"; mkdir -p "$out"; cd "$out"
cut -f1-3 "$bed" > _sites.bed
python -m reditools analyze "$bam" -B _sites.bed -q 255 -bq 25 -mbp 5 -Mbp 5 -l 1 -me 0 -s 0 \
   -t "$t" -w 5000000 --temp-dir "$PWD" -o "$s.quant.txt"
bgzip -f -@ "$t" "$s.quant.txt"; rm -f _sites.bed
echo QUANT_OK
