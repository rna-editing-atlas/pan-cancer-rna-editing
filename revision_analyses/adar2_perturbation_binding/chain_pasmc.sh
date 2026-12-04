#!/usr/bin/env bash
while kill -0 $(cat scratch/a549_adar2_2026-11-19/acquire.pid) 2>/dev/null; do sleep 120; done
cd "${SUBMIT_DIR:-.}"
MIN_FREE_GB=800 bash ./src/pipeline/acquire_batch.sh scratch/pasmc_adar_2026-11-19/sample_sheet.tsv scratch/pasmc_adar_2026-11-19/fastq 7 3 > data/logs/acquire_pasmc_2026-11-19.log 2>&1 &
ALIGN_SCRIPT=./revision_analyses/adar2_perturbation_binding/align_filter_trimfront.sh TRIM_FRONT1=3 bash ./revision_analyses/adar2_perturbation_binding/submit_when_ready.sh scratch/pasmc_adar_2026-11-19/sample_sheet.tsv scratch/pasmc_adar_2026-11-19/fastq data/intermediate/adar2_external_2026-11-19/pasmc SE > data/logs/submit_pasmc_2026-11-19.log 2>&1
wait
