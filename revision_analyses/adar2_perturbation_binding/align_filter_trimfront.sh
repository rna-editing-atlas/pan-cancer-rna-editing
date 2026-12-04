#!/usr/bin/env bash
# LOCAL COPY of src/sa1/bin/align_filter.sh with optional TRIM_FRONT1 (fastp --trim_front1) for SMARTer Stranded libraries
# (3 template-switching nt at the 5′ end of read 1). Otherwise identical.
# fastp -> STAR 2-pass (per-sample) -> unique/proper/primary filter -> duplicate removal.
#   align_filter.sh <sample> <r1_csv> <r2_csv|-> <star_index> <threads> <outdir>
# env TWOPASS=Basic|None selects STAR two-pass (default Basic; sa1-v3 Gate-3 batches use None, D-023).
# r2 = "-" → single-end mode (sa1-v2; used when SRA mate pairing is broken, e.g. GSE115127): filter
# -F 0xF04 + NH==1, duplicates marked by position/orientation (no mate information).
# Outputs in <outdir>: <sample>.bam(+.bai) [final filtered], <sample>.ReadsPerGene.out.tab,
# <sample>.SJ.out.tab, <sample>.Log.final.out, <sample>.fastp.json, <sample>.flagstat.*.txt,
# <sample>.markdup.txt. Filter: -F 0xF0C (unmapped, mate-unmapped, secondary, QC-fail, dup,
# supplementary), -f 0x2 (proper pair), NH==1 (STAR unique; == MAPQ 255 at default outSAMmapqUnique).
set -euo pipefail
s="$1"; r1="$2"; r2="$3"; idx="$4"; t="$5"; out="$6"
mkdir -p "$out"; cd "$out"
SE=0; [ "$r2" = "-" ] && SE=1
IFS=, read -ra R1 <<< "$r1"; IFS=, read -ra R2 <<< "$r2"
t1=(); t2=()
for i in "${!R1[@]}"; do
  if [ $SE -eq 1 ]; then
    fastp -i "${R1[$i]}" -o "trim_${i}_1.fq.gz" --trim_front1 "${TRIM_FRONT1:-0}" --trim_poly_g --length_required 30 -w "$t" \
          -j "$s.fastp.$i.json" -h /dev/null 2> "$s.fastp.$i.log"
  else
    fastp -i "${R1[$i]}" -I "${R2[$i]}" -o "trim_${i}_1.fq.gz" -O "trim_${i}_2.fq.gz" \
          --detect_adapter_for_pe --trim_poly_g --length_required 30 -w "$t" \
          -j "$s.fastp.$i.json" -h /dev/null 2> "$s.fastp.$i.log"
    t2+=("trim_${i}_2.fq.gz")
  fi
  t1+=("trim_${i}_1.fq.gz")
done
J1=$(IFS=,; echo "${t1[*]}"); J2=$(IFS=,; echo "${t2[*]}")
STAR --runThreadN "$t" --genomeDir "$idx" --readFilesIn "$J1" $J2 --readFilesCommand zcat \
     --twopassMode "${TWOPASS:-Basic}" --outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI AS nM NM MD \
     --outSAMattrRGline ID:"$s" SM:"$s" --quantMode GeneCounts --limitBAMsortRAM "${STAR_SORT_RAM:-24000000000}" \
     --outFileNamePrefix "$s." --outTmpDir "$PWD/_STARtmp"
rm -f trim_*.fq.gz
mv "$s.Aligned.sortedByCoord.out.bam" "$s.star.bam"
samtools index -@ "$t" "$s.star.bam"
samtools flagstat -@ "$t" "$s.star.bam" > "$s.flagstat.star.txt"
if [ $SE -eq 1 ]; then
samtools view -@ "$t" -u -F 0xF04 -e '[NH]==1' "$s.star.bam" \
 | samtools markdup -@ "$t" -r -f "$s.markdup.txt" --write-index - "$s.bam##idx##$s.bam.bai"
else
# unique, properly paired, primary; then duplicate removal (fixmate needs name-grouped input)
samtools view -@ "$t" -u -F 0xF0C -f 0x2 -e '[NH]==1' "$s.star.bam" \
 | samtools collate -@ "$t" -O -u - "$PWD/_col" \
 | samtools fixmate -@ "$t" -m -u - - \
 | samtools sort -@ "$t" -m 1500M -u -T "$PWD/_srt" - \
 | samtools markdup -@ "$t" -r -f "$s.markdup.txt" --write-index - "$s.bam##idx##$s.bam.bai"
fi
samtools flagstat -@ "$t" "$s.bam" > "$s.flagstat.final.txt"
rm -f "$s.star.bam" "$s.star.bam.bai"; rm -rf _STARtmp "$s._STARgenome" "$s._STARpass1"
echo ALIGN_OK
