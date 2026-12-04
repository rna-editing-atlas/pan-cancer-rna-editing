#!/usr/bin/env bash
# Recovered verbatim from the analysis session log (2026-11-16T04:57Z): mpileup quantification of the ADAR1-knockout
# and wild-type control libraries at the candidate sites (written by adar1ko_candidate_sites.py to $W/sites.bed).
# Run from the repository root; was submitted with sbatch (-c 3 --mem=4G).
set -euo pipefail
D="${EDITING_DATA_ROOT:-data}"; W="${EDITING_SCRATCH:-scratch}/adar_ko"; P=$PWD; SIF="${EDITING_CONTAINER:?set EDITING_CONTAINER to the editing workflow apptainer image}"
cd $W && for s in GSE99249_HEK_WT_mock1 GSE99249_HEK_WT_mock2 GSE99249_HEK_WT_mock3 GSE99249_HEK_ADAR1KO_mock1 GSE99249_HEK_ADAR1KO_mock2 GSE99249_HEK_ADAR1KO_mock3 GSE115127_HeLa_WT_R1 GSE115127_HeLa_ADAR1KO_R1; do apptainer exec "$SIF" $P/workflow/bin/quantify_mpileup.sh $s $D/intermediate/controls/align/$s.bam $W/sites.bed $D/reference/genome/GRCh38.gencode_v50.primary.fa 2 $W/q_$s & [ $(jobs -rp | wc -l) -ge 3 ] && wait -n; done; wait
echo ADARKO_OK
