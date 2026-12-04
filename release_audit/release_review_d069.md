# Release review: release 1.0.0-d069 (2026-12-04)

Prepared on 2026-12-04 (D-070) and released under the PI instruction of the same day (D-071). This file is part of the
archived snapshot, so it describes the configuration and the checks run on the exact files before release; the commit,
tag, record and DOI verification after publication are recorded in the private project record.

## 1. Scientific baseline
D-069 Communications Biology candidate (main Figs 1–7, Supplementary Figs 1–13, Supplementary Tables S1–S28). Figures
removed in D-069 (representative increases, TF screen, network, single-cell data panels) are not presented as active.
The journal Supplementary Data carry the same third-party removals in manuscript version D-071.

## 2. GitHub
| Item | Value |
|---|---|
| Repository | `github.com/rna-editing-atlas/pan-cancer-rna-editing` |
| Content | one root commit (single-commit snapshot of the audited candidate); earlier development history is not published |
| Tag | `v1.0.0-d069` (annotated) |
| Visibility | unchanged by this release; the public archive is the Zenodo record |
| GitHub–Zenodo integration | not used (manual deposit) |

## 3. Licences
Code: MIT License (`LICENSE`). Original derived data, figures, figure source data and documentation: CC BY 4.0
(`LICENSE-DATA.md`). Third-party content keeps its terms and attribution (`THIRD_PARTY_NOTICES.md`); summary and basis in
`LICENSING.md`. Copyright holder: Hongseok Ha. Institutional approval: not required (PI, 2026-12-04); no restricting
contract, funding term or policy found (`pi_items_d069.md`).

## 4. Zenodo record (`deposit/zenodo_metadata_d069.json`)
Open dataset, CC BY 4.0, version 1.0.0-d069, version DOI 10.5281/zenodo.24835606; creator Ha, Hongseok (ORCID
0000-0002-0923-9187; Department of Genomic Medicine, Biomedical Research Institute, Seoul National University Hospital,
Seoul, Republic of Korea).

| File | Size | Content |
|---|---|---|
| `pan-cancer-rna-editing-1.0.0-d069.zip` | ≈ 332 MB (363 MB unpacked, 1,367 files) | `git archive` of tag `v1.0.0-d069` |
| `data_root.tar.gz` | 0.94 GB (1.30 GB unpacked, 24 files) | cohort matrices (discovery, validation, GSE140343) and processed renderer inputs; SHA-256 7b5013eccda9727f7c739f025706fc61f6aeffb0fa38bd618f8d0a32593bf087 |
| `DATA_MANIFEST.tsv` | 3 KB | path, original path, size, SHA-256 of each data-root file (SHA-256 bc4a0a315d0c6e52d2f418e8575bf5298215e110ef3bddc82342f27948513b81) |
| `SHA256SUMS` | < 1 KB | checksums of the uploaded files |

## 5. Exclusions
- Copied third-party values without established redistribution rights (`provenance/redactions_d069.tsv`;
  `redistribution_review_d069.md`): Sharpnack et al. 2018 per-site statistics, CAeditome per-site values, Xu et al. 2020
  Table S1 clinical variables, the Wang et al. 2026 CuCLIP cluster file, TargetScan conservation classes; README cells that
  described or printed these values were corrected.
- By policy (`provenance/excluded*.tsv`): manuscript builders and documents, number audits, AI-use and prompt records,
  run logs, internal handoffs, credentials, publisher files, the Xu 2020 source table, GEO series records with submitter
  e-mail, node-local intermediates other than the deposited data root, files > 50 MB.

## 6. Checks on the exact files (exported snapshot zip + extracted `data_root.tar.gz`, run outside the project)
| Check | Result |
|---|---|
| Active D-069 figures re-rendered (`figures_d069/render_d069.py`) | 20/20 byte-identical |
| Principal manuscript numbers (`tools/trace_d069_numbers.py`) against the D-069 manuscript and supplement | 29/29 |
| Removed third-party columns, Xu 2020 variables, printed tables in cells, removed file | 0 / 0 / 0 / absent |
| Sensitive content (paths, hosts, internal codes, e-mail, credentials; text, gzip, workbook XML) | 0 findings (`scan_report_d069.md`) |
| Deposit archive | 24/24 members match `DATA_MANIFEST.tsv`; archive and manifest checksums as above |
| Licence files | `LICENSE`, `LICENSE-DATA.md`, `LICENSING.md`, `THIRD_PARTY_NOTICES.md`; `CITATION.cff` lists MIT and CC-BY-4.0 |
| Links and accessions | see `scan_report_d069.md` |

Not reproducible from the release alone: raw reads → matrices (cluster workflow, ~10 TB transient; the deposit holds
its outputs); the Xu 2020-based clinical association (needs the publisher's Table S1); the value-level comparisons with
Sharpnack 2018 and CAeditome (flags and counts shipped); byte identity needs the pinned environment and Arial.

## 7. Manuscript availability statements (manuscript version D-071)
Data and Code Availability cite the Zenodo version DOI; the RNA-seq data are cited by accession.
