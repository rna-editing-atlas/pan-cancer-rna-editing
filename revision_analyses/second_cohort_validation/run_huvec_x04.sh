#!/usr/bin/env bash
# D-061 A4: rerun of x04/x08 for huvec after the empty-contrast guard (x01/x03 outputs from job 9231 reused unchanged).
set -euo pipefail
PY="${PYTHON:-python}"
cd ./revision_analyses/adar2_perturbation_binding
$PY x04_sets.py huvec
$PY x08_positive_control.py huvec
echo HUVEC_X04_X08_DONE
