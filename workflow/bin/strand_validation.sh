#!/usr/bin/env bash
# D-011 validation: on a STRANDED library, re-count the cohort HC A>G sites strand-aware
# (REDItools -s <1|2>, strand inferred per position at confidence >= 0.7) and compare the read-derived
# strand with the GENCODE-assigned strand used by the uniform pipeline.
#   strand_validation.sh <sample> <bam> <hc_ag_sites.bed> <reditools_s> <threads> <outdir>
# Output: <sample>.strand_validation.tsv (site_id, annot_strand, read_strand, edited-on-read-strand counts)
set -euo pipefail
s="$1"; bam="$2"; bed="$3"; rs="$4"; t="$5"; out="$6"; mkdir -p "$out"; cd "$out"
cut -f1-3 "$bed" > _sv.bed
python -m reditools analyze "$bam" -B _sv.bed -q 255 -bq 25 -mbp 5 -Mbp 5 -l 1 -me 0 -s "$rs" -T 0.7 \
   -t "$t" -w 5000000 --temp-dir "$PWD" -o _sv.txt
python3 - "$s" "$bed" <<'PY' > "$s.strand_validation.tsv"
import sys
s, bed = sys.argv[1], sys.argv[2]
ann = {}
for l in open(bed):
    c, st, e, sid, sc, strand = l.rstrip("\n").split("\t")
    ann[(c, int(e))] = (sid, strand)
print("sample\tsite_id\tannot_strand\tread_strand\tcoverage\tbasecount")
for l in open("_sv.txt"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "Region":
        continue
    k = (f[0], int(f[1]))
    if k not in ann:
        continue
    rs = {"1": "+", "0": "-", "+": "+", "-": "-"}.get(f[3], "?")
    print(f"{s}\t{ann[k][0]}\t{ann[k][1]}\t{rs}\t{f[4]}\t{f[6]}")
PY
rm -f _sv.bed _sv.txt
echo SV_OK
