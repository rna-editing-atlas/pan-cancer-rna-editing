#!/usr/bin/env bash
# Per-library processing for the external ADAR2 study (spec §5). Runs INSIDE the rna-editing/1.0 container.
#   run_sample.sh <sample> <r1_csv> <r2_csv|-> <outdir> <threads>
# 1. align_filter.sh (fastp -> STAR 2-pass Basic -> NH==1 [proper pair] -> dedup)  [project SA1 procedure]
# 2. strandedness from STAR ReadsPerGene (infer_strand.py)
# 3. transcript-strand pileup (primary): reads assigned to the transcript strand by library type, + sites on
#    plus-transcript reads and - sites on minus-transcript reads; strand-agnostic pileup (sensitivity) on all sites.
set -euo pipefail
s="$1"; r1="$2"; r2="$3"; out="$4"; t="$5"
P=./
BIN=$P/src/sa1/bin; X=$P/results/adar2_perturbation_binding
IDX=${EDITING_REFERENCE_DIR:-reference}/star_index
REF=data/reference/genome/GRCh38.gencode_v50.primary.fa
mkdir -p "$out"; cd "$out"
if [ ! -f "$s.bam.bai" ]; then TWOPASS=Basic STAR_SORT_RAM=20000000000 bash ${ALIGN_SCRIPT:-$BIN/align_filter.sh} "$s" "$r1" "$r2" "$IDX" "$t" "$PWD"; fi
python3 $BIN/infer_strand.py "$s" "$s.ReadsPerGene.out.tab" > "$s.strand.tsv"
lt=$(tail -1 "$s.strand.tsv" | cut -f5)
SE=0; [ "$r2" = "-" ] && SE=1
# expressions selecting reads that originate from a PLUS-strand transcript
if [ "$lt" = "RF" ]; then
  if [ $SE -eq 1 ]; then EP='flag.reverse'; EM='!flag.reverse'
  else EP='(flag.read1 && flag.reverse) || (flag.read2 && !flag.reverse)'; EM='(flag.read1 && !flag.reverse) || (flag.read2 && flag.reverse)'; fi
elif [ "$lt" = "FR" ]; then
  if [ $SE -eq 1 ]; then EP='!flag.reverse'; EM='flag.reverse'
  else EP='(flag.read1 && !flag.reverse) || (flag.read2 && flag.reverse)'; EM='(flag.read1 && flag.reverse) || (flag.read2 && !flag.reverse)'; fi
else EP=''; EM=''; fi
if [ -n "$EP" ]; then
  samtools view -@ "$t" -b -e "$EP" -o "$s.tplus.bam" "$s.bam"; samtools index "$s.tplus.bam"
  samtools view -@ "$t" -b -e "$EM" -o "$s.tminus.bam" "$s.bam"; samtools index "$s.tminus.bam"
  bash $BIN/quantify_mpileup.sh "${s}_plus" "$PWD/$s.tplus.bam" "$X/x00_sites_plus.bed" "$REF" "$t" "$PWD/q_plus"
  bash $BIN/quantify_mpileup.sh "${s}_minus" "$PWD/$s.tminus.bam" "$X/x00_sites_minus.bed" "$REF" "$t" "$PWD/q_minus"
  rm -f "$s.tplus.bam"* "$s.tminus.bam"*
fi
bash $BIN/quantify_mpileup.sh "${s}_all" "$PWD/$s.bam" "$X/x00_sites_all.bed" "$REF" "$t" "$PWD/q_all"
echo "$lt" > "$s.library_type"
echo SAMPLE_OK
