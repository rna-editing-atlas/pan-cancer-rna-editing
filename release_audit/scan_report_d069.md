# Sensitive-content, licence and history audit of the D-069 release (2026-12-04)

Scope: the **exported public snapshot** (`git archive` of branch `public-d069`, extracted outside the repository; 1,367
files) and the **staged data deposit** (24 data-root files and `data_root.tar.gz`). Commands as in `scan_report.md`
(`command grep`; patterns written with character classes so this report does not match itself).

## Snapshot (exact files that would be published)

| Check | First pass | After fixes | Notes |
|---|---|---|---|
| A. machine paths, host and user names, internal project codes (text) | 2 | **0** | an internal project code in a `figstyle.py` docstring (removed by the builder) and another project's code and tag in `pi_items.md` (reworded) |
| B. e-mail addresses | 0 | **0** | |
| C. credentials | 1 | 1, false positive | `docs/REPRODUCE.md` ("token-level comparison") |
| D. raw bytes of binary files | 6 | false positives only | random byte matches inside compressed data (gzip contents are clean, below); the two text hits of A |
| D. gzip contents (175 files) | 0 | **0** | |
| D. workbook XML (11 workbooks, cells and properties) | 1 | **0** | title cell of the Source Data workbook carried the internal project code (cell rewritten; values unchanged; `provenance/mapping_d069.tsv`) |
| Redacted columns (`provenance/redactions_d069.tsv`) present anywhere | — | **0** | every TSV/CSV/gzip header and every worksheet header re-scanned |
| Internal handoffs, prompt / AI-use records, credentials, publisher files (`mmc*`, `MOESM*`, article PDFs), node-local intermediates | — | **none** | PDFs present are the project's own figures |
| Files > 50 MB | — | **none** | largest repository file < 50 MB; cohort matrices are in the deposit |

## Data deposit (staged; not uploaded)
- 24 files, 1.30 GB (archive 0.94 GB): text, gzip contents and parquet key–value metadata scanned with patterns A/B: **0** hits.
- `data_root.tar.gz`: 24 regular files, every SHA-256 equal to `DATA_MANIFEST.tsv`; no absolute or parent paths; owner
  and group cleared; fixed mtime (deterministic).
- No column from a redacted source (site annotation table checked for `L*`, TargetScan, TRRUST/CollecTRI columns: none).

## Git history
- The public snapshot is **one root commit** (`public-d069`) whose tree is identical to the audited candidate commit; it
  carries the configured human identity and no AI co-author or "Generated with" trailer.
- The earlier local history (`main` 1ba0d46 → release candidates) contains the third-party values removed here in every
  commit from 4d0059a on, and three commits (1ba0d46, 4d0059a, 1d88790) carry an AI co-author trailer. **None of it has
  been pushed** (the GitHub repository has no refs, checked with `git ls-remote` on 2026-12-04), so no published history
  is rewritten; the earlier branches stay local and unchanged.

## Links and accessions (snapshot text, 2026-12-04)
- 308 distinct URLs: 288 resolve (HTTP 200, or 206 to a one-byte range request where the server refuses HEAD, e.g. ENCODE
  file downloads), 17 more resolve after correcting a parsing artefact of the check (tab-separated manifest fields). Not
  resolving, as expected: the GitHub repository and its future tag (private, empty, 404) and the Europe PMC REST base URL
  cited without a query (400).
- 35 accessions (32 GEO series via NCBI E-utilities; PRJNA589320, PRJNA591860, SRP229747 via the ENA portal API): all found.

## Licences
- `LICENSE` (MIT, code), `LICENSE-DATA.md` (CC BY 4.0, original derived data, figures, documentation), `LICENSING.md`
  (scope and basis), `THIRD_PARTY_NOTICES.md` (terms and attribution); `CITATION.cff` lists MIT and CC-BY-4.0, parses
  (PyYAML) with the required keys and the canonical affiliation; not validated against the CFF JSON schema (no validator
  installed on the build host).

## Final pass on the release files (D-071, 2026-12-04; snapshot exported with `git archive`, run outside the project)
| Check | Result |
|---|---|
| Figures (`figures_d069/render_d069.py`, deposit data root from the extracted `data_root.tar.gz`) | 20/20 byte-identical |
| Principal numbers (`tools/trace_d069_numbers.py`) | 29/29 |
| Pattern A (paths, hosts, internal project codes) | 1 → 0 (an internal code in `pi_items_d069.md`, reworded) |
| Patterns B (e-mail), C (credentials incl. bearer tokens) | 0, 0 |
| gzip contents (175 files), workbook XML (11 workbooks) | 0, 0 |
| Removed third-party columns; Xu 2020 variables in GSE140343 tables; printed tables in cells; CuCLIP file | 0; 0; 0; absent |
| TRRUST content in the restored columns | `trrust` True for 0 pairs; `trrust_mode`, `pmids` empty |
| Deposit `data_root.tar.gz`, `DATA_MANIFEST.tsv` | SHA-256 unchanged and verified |
| URLs (308) | 304 resolve; not resolving as expected: the release DOI (resolves only after publication; verified after publishing, see project record), the GitHub repository (private), the Europe PMC REST base URL (400), and a placeholder in a superseded review text (since rewritten) |
| Files > 50 MB; handoffs, prompt/AI records, publisher files | none |
