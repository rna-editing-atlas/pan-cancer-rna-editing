#!/usr/bin/env bash
# RNA Biology package: reproduce representative steps from the committed release candidate and report whether outputs change.
# Runs scripts in the release worktree with the project runtime; afterwards `git status --porcelain` lists every changed output.
# Usage: r01_release_repro.sh <release_worktree> <python>
set -u
WS="$1"; PY="$2"; cd "$WS" || exit 2
export MPLBACKEND=Agg
run() { echo "=== $*"; "$@" > /tmp/r01_$$.log 2>&1; rc=$?; tail -3 /tmp/r01_$$.log; echo "exit $rc"; }
run $PY analysis/audit/estimator_discordance.py                                   # base: REPRODUCE.md level 1 example
(cd revision_analyses/adar_regulator_screen && run $PY f05_tf_rank.py)             # TF screen ranking from shipped f01-f04 tables
(cd revision_analyses/adar_regulator_screen && run $PY f10_report_tables.py)       # TF candidate report table
(cd revision_analyses/adar_regulator_screen && run $PY f08_table_tf.py)            # Table S23 workbook
run $PY revision_analyses/submission_checks/s03_figures.py                         # corrected Fig. 6 and Fig. 7 from shipped tables
echo "=== changed files (git status --porcelain)"; git status --porcelain
echo "=== tabular changes (git diff --stat, text files)"; git diff --stat -- '*.tsv' '*.md' '*.json' | tail -20
