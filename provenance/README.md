# Provenance

`mapping.tsv` lists every published file with the path it had in the original analysis repository, the source commit
(scientific freeze or release tooling, as prefixed), the SHA-256 of the original and published bytes, and the
transformation applied. Code files differ from the originals only in machine-specific paths (replaced by environment
variables with repository-relative defaults), internal stage/milestone names in paths and file names, and comments;
algorithms, parameters and statistics are unchanged. Data tables are byte-identical copies under renamed paths.

`mapping_revision.tsv` / `excluded_revision.tsv` cover the first post-freeze modules. `mapping_commsbio.tsv` /
`excluded_commsbio.tsv` cover the Communications Biology release candidate: the second-cohort validation and
robustness/characterisation modules, the HUVEC additions, the functional characterisation and manuscript assets, path corrections of inherited code (rows marked
"release-candidate path correction") and two workbooks whose documentation cells were sanitised. They are produced by
the tools in `release_audit/tools/`. `gse140343_sample_verification.tsv` holds the per-library ENA verification of the
second cohort; `run_ledger.tsv` is created here when scripts run.
