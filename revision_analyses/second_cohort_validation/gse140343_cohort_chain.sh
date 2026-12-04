#!/usr/bin/env bash
# D-061 GSE140343 cohort stage: copy of gate3b_cohort_chain.sh up to the expression/covariate step (networks, rewiring and
# hub stability are not part of D-061). Per-sample QC spectrum (evidence -> candidates, used ONLY for QC metrics) ->
# mpileup quantification at the DISCOVERY union -> matrix -> QC report / verdict (same gates) -> expression + covariates.
set -u
P="${REPO:-$PWD}"; L="${EDITING_DATA_ROOT:?set EDITING_DATA_ROOT}/logs"
D="${EDITING_DATA_ROOT:?set EDITING_DATA_ROOT}"; G=$D/intermediate/gse140343_persample; O=$D/intermediate/gse140343_cohort; R=$D/processed
PY="${PYTHON:-python}"; SIF="${EDITING_CONTAINER:?set EDITING_CONTAINER}"
UNION=$D/intermediate/discovery_cohort/candidates/hc_ag_sites.bed; SHEET=$P/metadata/gse140343_samples.tsv
until command grep -q "GSE140343_PERSAMPLE_DONE" $L/gse140343_rolling.log 2>/dev/null; do sleep 600; done
mkdir -p $O/evidence $O/candidates $O/quant $O/matrix; cd "${SUBMIT_DIR:-.}"
tail -n +2 $SHEET | cut -f1 > $D/intermediate/gse140343_ids.txt; IDS=$D/intermediate/gse140343_ids.txt; N=$(wc -l < $IDS)
echo "gse140343 cohort start N=$N $(date)" >> $L/gse140343_cohort_chain.log
sbatch --wait --array=1-${N}%16 -J editing-ev140 -p analysis -c 2 --mem=10G -t 3:00:00 -o $L/gse140343_ev_%A_%a.log \
  --wrap "s=\$(sed -n \${SLURM_ARRAY_TASK_ID}p $IDS); [ -s $O/evidence/\$s.evidence.parquet ] || $PY $P/workflow/bin/candidates_sample.py --params $P/config/editing_params.json --sample \$s --discovery $G/discover/\$s.reditools.txt.gz --out $O/evidence"
{ printf 'sample\tdiscovery\tsj\tjacusa\n'; for s in $(cat $IDS); do printf '%s\t%s\t%s\t%s\n' $s $G/discover/$s.reditools.txt.gz $G/align/$s.SJ.out.tab $G/jacusa/$s.jacusa2.out.gz; done; } > $O/cand_samples.tsv
srun -J editing-cand140 -p analysis -c 4 --mem=120G -t 48:00:00 $PY $P/workflow/bin/candidates.py --params $P/config/editing_params.json --samples $O/cand_samples.tsv --out $O/candidates --evidence_dir $O/evidence >> $L/gse140343_cohort_chain.log 2>&1
echo "qc spectrum done $(date)" >> $L/gse140343_cohort_chain.log
sbatch --wait --array=1-${N}%12 -J editing-q140 -p analysis -c 4 --mem=8G -t 6:00:00 -o $L/gse140343_q_%A_%a.log \
  --wrap "s=\$(sed -n \${SLURM_ARRAY_TASK_ID}p $IDS); [ -s $O/quant/\$s.quant.txt.gz ] || { W=${EDITING_SCRATCH:-scratch}/q140_\$s; apptainer exec -B ${EDITING_BIND:-$PWD} $SIF $P/workflow/bin/quantify_mpileup.sh \$s $G/align/\$s.bam $UNION $D/reference/genome/GRCh38.gencode_v50.primary.fa 4 \$W && mv \$W/\$s.quant.txt.gz $O/quant/ && rm -rf \$W; }"
{ printf 'sample\tquant\n'; for s in $(cat $IDS); do printf '%s\t%s\n' $s $O/quant/$s.quant.txt.gz; done; } > $O/quant_samples.tsv
srun -J editing-matrix140 -p analysis -c 2 --mem=120G -t 12:00:00 $PY $P/workflow/bin/build_matrix.py --params $P/config/editing_params.json --sites $UNION --quant $O/quant_samples.tsv --out $O/matrix >> $L/gse140343_cohort_chain.log 2>&1
cd $P && $PY workflow/bin/qc_report.py --sa1_dir $G --cohort_dir $O --sheet $SHEET --out results/qc/gse140343 >> $L/gse140343_cohort_chain.log 2>&1
$PY workflow/bin/gate_verdict.py --qc_dir results/qc/gse140343 --sheet $SHEET --out results/qc/gse140343 >> $L/gse140343_cohort_chain.log 2>&1
echo "gse140343 verdict $(head -1 results/qc/gse140343/verdict.txt) $(date)" >> $L/gse140343_cohort_chain.log
cd "${SUBMIT_DIR:-.}"
srun -J editing-expr140 -p analysis -c 2 --mem=32G -t 4:00:00 $PY $P/analysis/expression/build_expression.py --sa1_dir $G --sheet $SHEET --exclusions $P/results/qc/gse140343/exclusions.tsv --out $R/gse140343/expression >> $L/gse140343_cohort_chain.log 2>&1
echo "GSE140343_COHORT_DONE $(date)" >> $L/gse140343_cohort_chain.log
