#!/usr/bin/env bash
# Step 2b: mpileup quantification (project quantifier, rna-editing/1.0 container) of the HEK293T ADAR1-KO / WT libraries
# (GSE99249) at the reassessment candidate sites. Mirrors src/recovered/adar1ko_quantify.sh. Run from the repo root.
set -euo pipefail
D=data; W=scratch/reassessment_2026-11-18/ko; P=$PWD
cd $W && for s in GSE99249_HEK_WT_mock1 GSE99249_HEK_WT_mock2 GSE99249_HEK_WT_mock3 GSE99249_HEK_ADAR1KO_mock1 GSE99249_HEK_ADAR1KO_mock2 GSE99249_HEK_ADAR1KO_mock3; do apptainer exec -B ${EDITING_BIND:-$PWD} ${EDITING_CONTAINER:?set EDITING_CONTAINER} $P/src/sa1/bin/quantify_mpileup.sh $s $D/intermediate/sa1_controls/align/$s.bam $W/sites.bed $D/reference/genome/GRCh38.gencode_v50.primary.fa 2 $W/q_$s & [ $(jobs -rp | wc -l) -ge 3 ] && wait -n; done; wait
echo ADARKO_OK
