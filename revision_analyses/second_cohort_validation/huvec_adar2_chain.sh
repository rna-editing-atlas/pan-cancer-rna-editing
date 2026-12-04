#!/usr/bin/env bash
# D-061 A2: GSE60217 HUVEC ADAR1/ADAR2 knockdown (8 libraries, SE 52 nt). Waits for the GSE140343 downloads to finish
# (aggregate-rate cap), then acquires via acquire_batch.sh and runs the D-052 per-library pipeline via submit_when_ready.sh.
set -u
P="${REPO:-$PWD}"; L="${EDITING_DATA_ROOT:?set EDITING_DATA_ROOT}/logs"
S=${EDITING_SCRATCH:-scratch}/huvec_adar_2026-11-23; W=${EDITING_DATA_ROOT}/intermediate/adar2_external_2026-11-19/huvec
until command grep -q DOWNLOADS_DONE $L/acquire_gse140343.log 2>/dev/null; do sleep 600; done
mkdir -p $W $S/fastq; cd "${SUBMIT_DIR:-.}"
MIN_FREE_GB=600 bash "${ACQUIRE_SCRIPT:?set ACQUIRE_SCRIPT to a FASTQ download helper (not included)}" $S/sample_sheet.tsv $S/fastq 7 2 > $L/acquire_huvec.log 2>&1 &
bash $P/revision_analyses/adar2_perturbation_binding/submit_when_ready.sh $S/sample_sheet.tsv $S/fastq $W SE > $L/huvec_submit.log 2>&1
wait; echo "HUVEC_SUBMITTED $(date)" >> $L/huvec_submit.log
