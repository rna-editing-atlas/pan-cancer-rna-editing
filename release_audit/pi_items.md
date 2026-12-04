# Decisions reserved for the PI (release candidate for the Communications Biology submission)

Nothing below has been done. The candidate is a local branch (`release-candidate-commsbio`); it has not been pushed.

| # | Item | Status | Notes |
|---|---|---|---|
| 1 | **Licence** | Not applied | `LICENSING.md` unchanged: all rights reserved until a licence is added. Proposed (provisional): MIT for code, CC BY 4.0 for derived tables/figures/docs. Conflicts with item 3 must be resolved first. |
| 2 | **Institutional IP approval** (Seoul National University Hospital) | Open | IP/licensing policy for software and data produced under the funding; approval before licensing or publication. |
| 3 | **Third-party redistribution** | Open | Sharpnack 2018 (CC BY-NC-ND) and CAeditome per-site values in two files; lifted-over binding intervals from two supplements of unverified terms; TCGA open clinical fields. Options in `redistribution_review.md`. |
| 4 | **Push / visibility** | Not done | No push, no remote or visibility change. The remote repository and the previous branches are untouched. |
| 5 | **Release tag and DOI** | Not done | No tag, no Zenodo deposit, no DOI. `deposit/MANIFEST.tsv` lists what a data deposit could contain. |
| 6 | **Affiliation in `CITATION.cff`** | Resolved (2026-11-26, D-064) | Set to "Department of Genomic Medicine, Biomedical Research Institute, Seoul National University Hospital, Seoul, Republic of Korea", verbatim from the author's verified affiliation record (D-064). The author is not affiliated with Seoul National University College of Medicine; the earlier suggestion to add the College is withdrawn. Use the same wording in any deposit metadata. |
| 7 | **Functional analysis (D-063)** | Integrated | `revision_analyses/functional_characterisation/`, `manuscript_assets/`. Xu et al. 2020 Table S1 (Cell, no open licence) is not redistributed; derived per-patient clinical variables in the workbook sheet `F_scores_GSE140343` need a decision (redistribution review). |
| 8 | **Manuscript numbering** | Pending | `docs/MANUSCRIPT_MAP.md` still carries the RNA Biology numbering for older items; Communications Biology numbers to be added. |
| 9 | Internal decision IDs and `D062_` file names | Optional | Kept and explained in `docs/GLOSSARY.md`; renaming is possible but changes data file names. |
| 10 | Historical commits of this repository carry an AI co-author trailer (commits `4d0059a`, `1d88790`, base) | Information | Not rewritten (history rewriting needs a repository-specific decision). The new commit has no trailer. |
