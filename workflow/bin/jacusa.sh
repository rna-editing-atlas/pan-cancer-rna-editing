#!/usr/bin/env bash
# JACUSA2 call-1 (RNA only vs reference; no DNA) for cross-caller concordance (D-008).
# Filters: D (INDEL + read start/end + splice-site proximity, 6 nt), Y (homopolymer >=7), M (<=2 alleles).
#   jacusa.sh <sample> <bam> <ref_fasta> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; ref="$3"; t="$4"; out="$5"; mkdir -p "$out"; cd "$out"
J=/opt/conda/share/jacusa2-2.1.17-0/JACUSA_v2.1.17.jar
java -Xmx24g -jar "$J" call-1 -p "$t" -c 10 -q 25 -m 255 -filterNH 1 -P UNSTRANDED \
     -a D,Y,M -R "$ref" -r "$s.jacusa2.out" "$bam"
bgzip -f -@ "$t" "$s.jacusa2.out"
echo JACUSA_OK
