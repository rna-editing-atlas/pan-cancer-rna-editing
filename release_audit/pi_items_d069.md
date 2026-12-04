# Decisions reserved for the PI: D-069 release (2026-12-04)

Supersedes the open rows of `pi_items.md` (kept unchanged). Prepared 2026-12-04 (D-070); resolved the same day (D-071, below). The release is prepared locally (branches `release-candidate-d069` and the
single-commit public snapshot `public-d069`; deposit staged in node-local scratch) and is ready for review
(`release_audit/release_review_d069.md`).

## Resolution (PI instruction of 2026-12-04, D-071)
| # | Outcome |
|---|---|
| 1 | **Resolved; no approval document required.** The PI confirmed that the study uses public data and publicly available code and that no separate institutional approval letter is necessary. Re-assessment found no applicable contract, funding term or institutional policy restricting this release: the only funding record is the acknowledgement of SNUH Research Fund grant 0420260260 (no grant terms on record); the policy found by search (Seoul National University IP guidelines) belongs to a different institution where the author holds no appointment and concerns IP ownership, not publication; no SNUH regulation is publicly available. Affiliation or funding acknowledgement is not treated as evidence of institutional ownership of the code. Copyright holder: the author. |
| 2 | **Resolved by item-level review.** Copied third-party values removed (Sharpnack L1, CAeditome L4, Xu 2020 variables, CuCLIP clusters, TargetScan classes); TRRUST/CollecTRI columns restored (no TRRUST record present; CollecTRI only as our membership flag); README cells that described or printed removed values corrected (`redistribution_review_d069.md`). |
| 3 | **Applied** to Supplementary Data 7, 8 and 17 in a new manuscript version (D-071); Supplementary Data 20 unchanged; D-069 preserved. |
| 4 | GitHub: the single-commit snapshot is pushed as `main` with tag `v1.0.0-d069` to the prepared repository; repository visibility is not changed (prior standing instruction; it cannot be changed with the SSH access available). The public archive is the Zenodo record. |
| 5 | Zenodo: one open dataset record, CC BY 4.0, reserved DOI 10.5281/zenodo.24835606; publication state in `release_review_d069.md`. |

The table below is the pre-resolution request (kept for the record).

## Blocking (publication cannot proceed without these)

| # | Decision / document | Why it is needed | What is ready |
|---|---|---|---|
| 1 | **Institutional authority to license and publish.** A written confirmation (e-mail or letter) from Seoul National University Hospital, from the office responsible for intellectual property / technology transfer or as its policy requires, that the author may release this code under MIT and the derived data/figures under CC BY 4.0, naming the copyright holder (author or hospital), and that the funding terms allow it. Provide the document (or its reference) to be recorded in the project. | Licensing and public release of work produced at the institution; recorded as open since D-043 and in `LICENSING.md`. The PI's request to complete the release is not itself this confirmation. | `release_audit/proposed_licences/LICENSE` (MIT), `LICENSE-DATA.md` (CC BY 4.0 notice); copyright holder left as the author pending item 1 |
| 2 | **Accept the third-party redactions** in `provenance/redactions_d069.tsv` (Sharpnack 2018, CAeditome, Xu 2020, CuCLIP 2026, TRRUST/CollecTRI, TargetScan), or instead obtain written permission from the rights holders. | The sources' terms (verified 2026-12-04) do not permit redistribution under CC BY; no permission has been obtained. The release as prepared excludes them; no active figure or principal number depends on them. | redacted release; review `redistribution_review_d069.md` |
| 3 | **Journal Supplementary Data carry the same restricted values.** D-069 Tables S7 (`prior_overlap_per_site`), S8 (`LUAD_candidates_sites`), S17 (`F_scores_GSE140343`, `B_mirna_catalogue`), S20 (`1_candidates`, `6_regulatory_evidence`). Decide: redact them in a new manuscript version (proposed D-070, mechanical column removal as in the release) or obtain permission. | The journal publishes Supplementary Data under CC BY. Not changed here (outside the release scope). | column lists in `redistribution_review_d069.md` |
| 4 | **GitHub destination and visibility.** Confirm `github.com/rna-editing-atlas/pan-cancer-rna-editing` (exists, private, no refs pushed) as the home, and choose: (a) push the single-commit snapshot as `main` and make it public at publication, or (b) keep GitHub private and publish only the Zenodo archive (as in earlier releases by the author). Earlier local history (with third-party values and three commits carrying an AI co-author trailer) is **not** to be pushed under either option. | Visibility change is a PI decision; the earlier history must not become public. | `public-d069` (root commit, tree identical to `release-candidate-d069`) |
| 5 | **Zenodo record.** Approve one open-access dataset record (metadata `deposit/zenodo_metadata_d069.json`): repository snapshot zip + `data_root.tar.gz` + manifests, CC BY 4.0, version 1.0.0-d069; GitHub–Zenodo integration stays off. Then: create the draft, reserve the version DOI, write it into CITATION.cff / README, tag `v1.0.0-d069`, upload, verify, publish. | DOI minting and publication are irreversible. | staged files and checksums in `release_review_d069.md` |

## Non-blocking choices (defaults applied in the prepared release)

| # | Choice | Default in the prepared release |
|---|---|---|
| 6 | ADAR1 binding interval files lifted from GEO supplements (GSE55361, GSE230844, GSE188937; `results/adar1_perturbation_binding/y04_binding_intervals_hg38/`) | kept (NCBI places no restrictions; submitter rights caveat noted); alternative: keep per-site flags only |
| 7 | TCGA open-tier age and sex per tumour barcode (`results/adar_regulator_screen/f01_tcga_covariates.tsv`) | kept (GDC open-access policy; acknowledgement given) |
| 8 | Internal decision IDs (D-0xx) and file names such as `D062_`, `D063`, `D069` | kept, explained in `docs/GLOSSARY.md` |
| 9 | Data/Code availability wording in the manuscript | unchanged ("will be deposited … before publication"); proposed final wording in `release_review_d069.md` §7, to apply only once the DOI exists |

## Unchanged manuscript blockers (outside this release)
AI-policy conditional blocker and author items of the manuscript (D-063 onward) remain open; the manuscript is not submitted.
