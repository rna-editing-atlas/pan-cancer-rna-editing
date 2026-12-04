#!/usr/bin/env bash
# Submit one Slurm job per library as soon as all of its runs have verified FASTQs (acquire_batch.sh writes
# <run>/<run>.fastq.ok). Idempotent: skips libraries whose SAMPLE_OK marker exists or whose job was submitted.
#   submit_when_ready.sh <sample_sheet.tsv> <fastq_root> <work_root> <PE|SE>
set -uo pipefail
sheet="$1"; fq="$2"; work="$3"; layout="$4"
P=./; SIF=${EDITING_CONTAINER:?set EDITING_CONTAINER}
mkdir -p "$work/_slurm"; cd "${SUBMIT_DIR:-.}"
pending=$(tail -n +2 "$sheet" | cut -f1 | tr '\n' ' ')
while [ -n "${pending// /}" ]; do
  next=""
  for s in $pending; do
    runs=$(awk -F'\t' -v s="$s" '$1==s{print $6}' "$sheet" | tr ';' ' ')
    ready=1; r1=(); r2=()
    for r in $runs; do
      [ -f "$fq/$r/$r.fastq.ok" ] || ready=0
      if [ "$layout" = PE ]; then r1+=("$fq/$r/${r}_1.fastq.gz"); r2+=("$fq/$r/${r}_2.fastq.gz"); else
        f=$(ls "$fq/$r/${r}"*.fastq.gz 2>/dev/null | head -1); r1+=("${f:-$fq/$r/${r}.fastq.gz}"); fi
    done
    if [ $ready -eq 0 ]; then next="$next $s"; continue; fi
    [ -f "$work/$s/SAMPLE_OK" ] || [ -f "$work/_slurm/$s.submitted" ] && continue
    R1=$(IFS=,; echo "${r1[*]}"); if [ "$layout" = PE ]; then R2=$(IFS=,; echo "${r2[*]}"); else R2=-; fi
    sbatch -J "editing-x-$s" -p analysis -c 12 --mem=60G -t 24:00:00 \
      -o "$work/_slurm/$s.%j.log" --wrap "apptainer exec -B ${EDITING_BIND:-$PWD} $SIF bash $P/revision_analyses/adar2_perturbation_binding/run_sample.sh $s $R1 $R2 $work/$s 12 && touch $work/$s/SAMPLE_OK" \
      && touch "$work/_slurm/$s.submitted" && echo "submitted $s $(date)"
  done
  pending="$next"; [ -n "${pending// /}" ] && sleep 120
done
echo ALL_SUBMITTED
