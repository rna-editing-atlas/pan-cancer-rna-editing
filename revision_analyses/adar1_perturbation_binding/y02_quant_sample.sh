#!/usr/bin/env bash
# y02: re-quantify EXISTING alignments at the y00 site set (no realignment). Runs INSIDE the rna-editing/1.0 container.
#   y02_quant_sample.sh <sample> <bam> <library_type RF|FR|U> <outdir> <threads>
# Stranded libraries (A549, GSE147487, RF): transcript-strand split exactly as revision_analyses/adar2_perturbation_binding/run_sample.sh
# (+ sites on plus-transcript reads, - sites on minus-transcript reads) plus a strand-agnostic pileup (sensitivity).
# Unstranded libraries (HEK293T GSE99249): strand-agnostic pileup only, as in revision_analyses/adjustment_reassessment/r02_ko_quantify.sh.
set -euo pipefail
s="$1"; bam="$2"; lt="$3"; out="$4"; t="$5"
P=./
BIN=$P/src/sa1/bin; Y=$P/results/adar1_perturbation_binding
REF=data/reference/genome/GRCh38.gencode_v50.primary.fa
mkdir -p "$out"; cd "$out"
if [ "$lt" = "RF" ]; then EP='(flag.read1 && flag.reverse) || (flag.read2 && !flag.reverse)'; EM='(flag.read1 && !flag.reverse) || (flag.read2 && flag.reverse)'
elif [ "$lt" = "FR" ]; then EP='(flag.read1 && !flag.reverse) || (flag.read2 && flag.reverse)'; EM='(flag.read1 && flag.reverse) || (flag.read2 && !flag.reverse)'
else EP=''; fi
if [ -n "$EP" ]; then
  samtools view -@ "$t" -b -e "$EP" -o "$s.tplus.bam" "$bam"; samtools index "$s.tplus.bam"
  samtools view -@ "$t" -b -e "$EM" -o "$s.tminus.bam" "$bam"; samtools index "$s.tminus.bam"
  bash $BIN/quantify_mpileup.sh "${s}_plus" "$PWD/$s.tplus.bam" "$Y/y00_sites_plus.bed" "$REF" "$t" "$PWD/q_plus"
  bash $BIN/quantify_mpileup.sh "${s}_minus" "$PWD/$s.tminus.bam" "$Y/y00_sites_minus.bed" "$REF" "$t" "$PWD/q_minus"
  rm -f "$s.tplus.bam"* "$s.tminus.bam"*
fi
bash $BIN/quantify_mpileup.sh "${s}_all" "$bam" "$Y/y00_sites_all.bed" "$REF" "$t" "$PWD/q_all"
echo "$lt" > library_type
echo Y02_OK
