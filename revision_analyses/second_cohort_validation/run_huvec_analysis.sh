#!/usr/bin/env bash
# D-061 A2: GSE60217 HUVEC analysis with the unchanged D-052 scripts (recipe of revision_analyses/adar2_perturbation_binding/),
# cohort "huvec". Run as a Slurm job on the compute node (per-library outputs are node-local there).
set -euo pipefail
PY="${PYTHON:-python}"
cd ./revision_analyses/adar2_perturbation_binding
c=huvec
$PY x01_matrix_qc.py $c
$PY x03_site_stats.py $c stranded 10 2 0.05 primary --glm
$PY x03_site_stats.py $c stranded 10 2 0.02 base002
$PY x03_site_stats.py $c stranded 10 2 0.10 base010
$PY x03_site_stats.py $c stranded 20 3 0.05 cov20all3     # needs 3 libraries per arm: knockdown arms have 2, so no site is testable (recorded, not a change)
$PY x03_site_stats.py $c agnostic 10 2 0.05 agnostic
$PY x04_sets.py $c
$PY x08_positive_control.py $c
echo HUVEC_ANALYSIS_DONE
