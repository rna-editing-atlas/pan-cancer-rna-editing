#!/usr/bin/env bash
# D-058 S04: align one Maynard batch (one sample, <=96 cells) with STARsolo SmartSeq; keep per-cell gene counts, STAR logs and a
# coordinate-sorted BAM slice of reads overlapping the 3,058 frozen + B0 sites; delete .sra, FASTQ and the full BAM.
# Usage (Slurm): sbatch -c 16 --mem=48G s04_align_batch.sh <batch>
#SBATCH -J editing-sc-align
#SBATCH -p analysis
#SBATCH -t 08:00:00
set -euo pipefail
b="$1"
SCR=scratch/luad_singlecell_2026-11-20
ROOT=./
OUTD=data/intermediate/luad_singlecell_2026-11-20/maynard/$b
IDX=/data/analysis/reference/index/star-GRCh38-gencode-v50/current/star_index
SIF=${EDITING_CONTAINER:?set EDITING_CONTAINER}
SRA=${SRA_TOOLS_CONTAINER:?set SRA_TOOLS_CONTAINER}
BED=$ROOT/results/luad_single_cell/s01_all_sites.bed
T=${SLURM_CPUS_PER_TASK:-16}
W=$SCR/work/$b; rm -rf "$W"; mkdir -p "$W/fq" "$OUTD"
B="-B ${EDITING_BIND:-$PWD},/dev/shm"
ls "$SCR/sra/$b"/*.sra > "$W/sra.list"
# 1) FASTQ (8 at a time, 2 threads each)
xargs -a "$W/sra.list" -P 8 -I{} sh -c 'a=$(basename {} .sra); apptainer exec '"$B"' '"$SRA"' fasterq-dump --split-files --threads 2 -t /dev/shm/sc_'"$b"'_$a -O '"$W"'/fq {} >/dev/null 2>&1; rm -rf /dev/shm/sc_'"$b"'_$a'
# 2) manifest: read1 read2 cellID (run accession; cell_id mapping kept in s02 manifest)
: > "$W/manifest.tsv"
while read -r s; do a=$(basename "$s" .sra)
  if [ -s "$W/fq/${a}_1.fastq" ] && [ -s "$W/fq/${a}_2.fastq" ]; then printf "%s\t%s\t%s\n" "$W/fq/${a}_1.fastq" "$W/fq/${a}_2.fastq" "$a" >> "$W/manifest.tsv"
  else echo "MISSING_FASTQ $a" >> "$OUTD/problems.txt"; fi
done < "$W/sra.list"
# 3) STARsolo SmartSeq (comma-separated mates + one RG per cell; --readFilesManifest fails in 2.7.11b with "could not open readFilesIn=Read1")
R1=$(cut -f1 "$W/manifest.tsv" | paste -sd,); R2=$(cut -f2 "$W/manifest.tsv" | paste -sd,)
RG=$(cut -f3 "$W/manifest.tsv" | sed 's/^/ID:/' | paste -sd' ' | sed 's/ / , /g')
apptainer exec $B "$SIF" STAR --runThreadN "$T" --genomeDir "$IDX" --readFilesIn "$R1" "$R2" --outSAMattrRGline $RG \
  --soloType SmartSeq --soloUMIdedup Exact NoDedup --soloStrand Unstranded --soloFeatures Gene \
  --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM RG --outFilterMultimapNmax 10 \
  --outFileNamePrefix "$W/star_" > "$W/star.stdout" 2>&1
# 4) slice the UNSORTED BAM to reads overlapping the frozen + B0 sites (samtools view -L streams without an index), then sort/index
#    only the slice (identical reads to slicing a sorted BAM; avoids a ~30 min full sort per batch; changed 2026-11-21 01:52)
apptainer exec $B "$SIF" samtools view -@ "$T" -b -L "$BED" -o "$W/slice_unsorted.bam" "$W/star_Aligned.out.bam"
apptainer exec $B "$SIF" samtools sort -@ "$T" -o "$OUTD/slice.bam" "$W/slice_unsorted.bam"
apptainer exec $B "$SIF" samtools index "$OUTD/slice.bam"
rm -f "$W/star_Aligned.out.bam" "$W/slice_unsorted.bam"
grep -E "Uniquely mapped reads number" "$W/star_Log.final.out" | awk -F'|' '{gsub(/ /,"",$2); print $2}' > "$OUTD/mapped_reads_total.txt"
# 5) keep counts and logs
cp -r "$W/star_Solo.out/Gene" "$OUTD/solo_gene"; cp "$W/star_Log.final.out" "$W/star_Log.out" "$W/manifest.tsv" "$OUTD/"
cut -f3 "$W/manifest.tsv" > "$OUTD/cells.txt"
# 6) clean (only after outputs exist)
test -s "$OUTD/slice.bam.bai" && test -s "$OUTD/solo_gene/raw/umiDedup-NoDedup.mtx" && { rm -rf "$W"; rm -f "$SCR/sra/$b"/*.sra; date -u +%FT%TZ > "$OUTD/DONE"; }
# 7) per-cell site counts (S05)
test -f "$OUTD/DONE" && python $ROOT/revision_analyses/luad_single_cell/s05_count_sites.py "$b"
