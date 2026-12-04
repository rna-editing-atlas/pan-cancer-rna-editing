#!/usr/bin/env bash
# D-058: submit one S04 align+count job per Maynard batch as soon as all its runs are fetched (MD5-verified). At most 3 jobs at once (raised from 2 at 2026-11-21 03:12 because the compute node had 16 idle CPUs)
# (14 cpu / 48 GB each; first 4 batches ran at 16 cpu) to stay within a modest share of the compute node. Usage: s04_dispatch.sh <tier>
set -u
tier=$1
ROOT=./
SCR=scratch/luad_singlecell_2026-11-20
M=$ROOT/results/luad_single_cell/s02_maynard_manifest.tsv
mkdir -p $SCR/submitted
while true; do
  left=0
  for b in $(awk -F'\t' -v t=$tier 'NR>1 && $11==t {print $12}' $M | sort -u); do
    [ -f $SCR/submitted/$b ] && continue
    left=$((left+1))
    need=$(awk -F'\t' -v b=$b 'NR>1 && $12==b {print $1}' $M)
    all=1; for a in $need; do [ -f $SCR/done_fetch/$a.ok ] || { all=0; break; }; done
    [ $all -eq 1 ] || continue
    running=$(squeue -h -u "$USER" -n editing-sc-align | wc -l)
    [ "$running" -ge 3 ] && continue
    (cd "${SUBMIT_DIR:-.}" && sbatch -c 14 --mem=48G -o $SCR/slurm_%j_%x.log $ROOT/revision_analyses/luad_single_cell/s04_align_batch.sh $b) && touch $SCR/submitted/$b && echo "$(date +%F' '%T) submitted $b"
  done
  [ $left -eq 0 ] && { echo "$(date +%F' '%T) all tier $tier batches submitted"; break; }
  sleep 120
done
