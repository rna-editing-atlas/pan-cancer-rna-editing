# Smoke test (2026-11-26)

Light checks only (no cluster jobs; about 10 s CPU in total). Interpreter: the project Python 3.12.13 environment with
the versions pinned in `uv.lock` (numpy 2.5.3, pandas 2.3.3, scipy 1.18.1, statsmodels 0.15.0, pyarrow 25.0.1, ...).
`uv lock --check --offline` on `pyproject.toml` + `uv.lock`: "Resolved 42 packages" (lock consistent).

## 1. Compile, import and static import resolution

```bash
EDITING_DATA_ROOT=<real data root> python -B -I release_audit/tools/smoke_test.py
```

Result: `SUMMARY python_files=155 compiled=155 libraries_imported=9/9 scripts_imports_resolved=146/146 shell_ok=25/25 failures=0`

- All 155 Python files compile.
- The nine shared library modules import in a fresh `python -B -I` interpreter with `EDITING_DATA_ROOT` set to the real
  data root: `figures/figstyle.py`, `analysis/networks/network_common.py`, `replication_audit/fu_lib.py`,
  `luad_robustness/qlib.py`, `adar2_perturbation_binding/xlib.py`, `adar1_perturbation_binding/ylib.py`,
  `adar_regulator_screen/flib.py`, `second_cohort_validation/vlib.py`, `robustness_characterisation/nlib.py`.
- Analysis scripts execute their analysis at import time, so they are not imported; instead every top-level import of
  the other 146 files was resolved statically (standard library, installed distribution, or sibling/library module).
- All 25 shell scripts pass `bash -n`.

Defect found and fixed: in the previous release candidate `luad_robustness/qlib.py` (and every script depending on it,
on `fu_lib` output paths, or on `xlib`/`ylib`) could not be imported (`ModuleNotFoundError: No module named 'fu_lib'`),
because the renaming rules had produced a non-existent directory `reproducible_editing_revision_followup`. Corrected by
`release_audit/tools/fix_rc_paths.py` (15 files; path strings only; rows in `provenance/mapping_commsbio.tsv`).

## 2. Representative steps

### D-062 n00 frozen-set gate (shipped tables only)

```bash
cd revision_analyses/robustness_characterisation
EDITING_DATA_ROOT=<real data root> python -B -I -c "import sys; sys.path.insert(0,'.'); import runpy; runpy.run_path('n00_sets.py', run_name='__main__')"
```

Output: `counts = {"D591": 591, "R420": 420, "R172": 172, "R395_GSE140343": 395, "R196_GSE87340": 196}`;
`same_sign_three_cohorts_R420 = 257`; exit 0; 1 s.
`n00_log.json` byte-identical to the shipped file; `n00_candidate_sets.tsv.gz` identical after decompression (the gzip
header time stamp differs; the shipped byte-identical copy was restored).

### D-061 v00 gate (cohort matrices; matrix-level code must reproduce GSE87340 exactly)

The real data root uses the internal directory names; the published code expects the published layout (README, "Input-data
requirements"). A symlink view was made in a temporary directory and passed as `EDITING_DATA_ROOT`:
`intermediate/validation_cohort`, `intermediate/gse140343_cohort`, `processed/validation/expression`,
`processed/gse140343/expression` → the corresponding real directories (read-only).

```bash
cd revision_analyses/second_cohort_validation
EDITING_DATA_ROOT=<symlink view> python -B -I -c "import sys; sys.path.insert(0,'.'); import runpy; runpy.run_path('v00_gate.py', run_name='__main__')"
```

Output: 27 pairs, 0 excluded; M0 196/318 replicated, PD1 166/318, M1 189/318, identical to the frozen-table path;
universe mismatches 0; max |Δeffect| ≤ 1.3e-6 (float32 rounding; float32 recomputation gives 2.2e-16);
`GATE_V0 = "PASS"`; exit 0; 4 s. `v00_gate.tsv` and `v00_log.json` byte-identical to the shipped files.

Run ledgers written by these runs (`provenance/run_ledger.tsv`) were removed afterwards.

## Not run

`v01`–`v04`, `n01`–`n07` (n01/n01b read 100–154 BAMs), the HUVEC and GSE140343 cluster chains, and the base workflow.
Their shipped outputs are those produced in the analysis repository by the same code (provenance mapping).

## Addendum: functional characterisation (D-063) and manuscript assets

```bash
EDITING_DATA_ROOT=<real data root> VIENNARNA_SITE=<ViennaRNA 2.8.0 site dir> python -B -I release_audit/tools/smoke_test.py
```

Result: `SUMMARY python_files=170 compiled=170 libraries_imported=10/10 scripts_imports_resolved=160/160 shell_ok=25/25 failures=0`
(`dlib.py` added to the imported libraries; `import RNA` resolves to ViennaRNA 2.8.0 through `VIENNARNA_SITE`). Without
`VIENNARNA_SITE` the only failures are the expected unresolved `RNA` imports of `c01_structure.py` and `c01b_tests_clusters.py`.

- **e01 integrated candidate table** (`revision_analyses/functional_characterisation/e01_candidates.py`, shipped tables only):
  exit 0, 1 s; convergent evidence COPA, FLNB, COG3; `e01_integrated_candidates_R172.tsv` and `e01_log.json` byte-identical
  to the shipped files.
- **Fig. 1** (`revision_analyses/manuscript_assets/fig1_design_d063.py`, through the published-layout symlink view, which now
  also maps `intermediate/discovery_cohort`): exit 0, 3 s; "discovery libs 716 pairs 358 | validation libs 214 pairs 107";
  PNG byte-identical; PDF identical apart from creation/modification dates; SVG differs only in its date and generated
  clip-path identifiers. The shipped files were restored.
- Not run: a00–d01, e00 (10,000-draw resampling), f01–f03, m01.
