# Release audit (Communications Biology release candidate)

| File | Content |
|---|---|
| `scan_report.md` | machine-path, identity, credential and internal-ID scan with commands and final evidence |
| `redistribution_review.md` | third-party data redistribution assessment; institutional IP item |
| `smoke_test.md` | compile/import/static checks and two representative gates (n00, v00) |
| `pi_items.md` | decisions reserved for the PI (licence, IP, push, DOI, affiliation) — earlier candidate |
| `release_review_d069.md` | **D-069 release review**: destination, version, licences, record metadata, files and sizes, exclusions, checks, blockers |
| `pi_items_d069.md` | **D-069 decisions reserved for the PI** (blocking and non-blocking) |
| `redistribution_review_d069.md` | D-069 licence check of every third-party resource (2026-12-04) and redaction decisions |
| `scan_report_d069.md` | D-069 sensitive-content scan of the exported public snapshot and the staged deposit; history check |
| `number_trace_d069.tsv` | 29 principal manuscript numbers traced to release tables (`tools/trace_d069_numbers.py`) |
| `tools/build_d069_figures.py`, `tools/redact_d069.py`, `tools/stage_deposit_d069.py`, `tools/trace_d069_numbers.py` | D-069 assembly, redaction, deposit staging, number trace |
| `tools/build_commsbio_additions.py` | integrates the post-D-059 modules from the analysis repository (machine locations as arguments) |
| `tools/build_d063_additions.py` | integrates the functional analysis and manuscript assets (reuses the first builder's rules) |
| `tools/fix_rc_paths.py` | path corrections to inherited code |
| `tools/sanitize_workbooks.py` | removes node paths from documentation cells of two workbooks |
| `tools/build_deposit_manifest.py` | writes `deposit/MANIFEST.tsv` |
| `tools/smoke_test.py` | the smoke test |

Order used: build_commsbio_additions → fix_rc_paths → sanitize_workbooks → build_d063_additions → build_deposit_manifest → smoke_test.
Re-running the first two on a fresh export of `release-candidate-rnabiology` reproduces the integrated files exactly.
