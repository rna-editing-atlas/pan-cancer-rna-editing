# Licensing

| Content | Licence | File |
|---|---|---|
| Original analysis code (Python, R, shell, Nextflow/Snakemake workflow files, configuration written for this study) | MIT License | [LICENSE](LICENSE) |
| Original derived result tables, figures, figure source data and documentation created by the author | CC BY 4.0 | [LICENSE-DATA.md](LICENSE-DATA.md) |
| Third-party data, annotations and published values that remain in derived tables | original terms of each source; attribution required | [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) |
| The published article | the publisher's terms | — |

Copyright holder: Hongseok Ha (2026). Licences applied on 2026-12-04 (decision D-071) for release 1.0.0-d069
(Zenodo, https://doi.org/10.5281/zenodo.24835606).

## Basis
- The work analyses public data (GEO/SRA/ENA, TCGA/GDC open access, ENCODE and other public resources) with publicly
  available software; the author confirmed on 2026-12-04 that no separate institutional approval is required for this
  release. No contract, funding term or institutional policy restricting this release was found on record
  (`release_audit/pi_items_d069.md`). Funding: SNUH Research Fund, grant no. 0420260260 (acknowledged).
- Values copied from third-party resources whose terms do not permit redistribution under CC BY were removed
  (Sharpnack et al. 2018 per-site statistics, CC BY-NC-ND; CAeditome per-site values, copyright / CC BY-NC-ND; Xu et al.
  2020 Table S1 clinical variables, Elsevier user licence; Wang et al. 2026 CuCLIP clusters, CC BY-NC-ND; TargetScan
  conservation classes, terms not verifiable). Every change is listed with SHA-256 in `provenance/redactions_d069.tsv`;
  the item-level assessment is `release_audit/redistribution_review_d069.md`.
- Statistics, flags, site identifiers and overlaps computed in this study are original results and are covered by CC BY 4.0
  even where their inputs are third-party data; the inputs themselves are not relicensed.
- No third-party code is vendored; external tools are invoked, not redistributed (versions in `uv.lock` and the workflow
  environment files).
