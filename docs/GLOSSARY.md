# Glossary of labels used in code, tables and comments

## Analysis stages (code comments)
- **SA1** processing workflow (alignment → editing calls → quantification → QC); **SA2** site annotation; **SA3** networks,
  rewiring, pan-cancer site-level analysis and validation; **SA4** expression-signature associations (exploratory).
- **Gate 1** control and pilot QC; **Gate 2** first discovery batch; **Gate 3** complete discovery set; **Gate 3b**
  independent validation set. Published directories use `discovery` (Gate 3) and `validation` (Gate 3b).

## Frozen candidate sets (column `set` in validation tables)
- **S_TN** adjusted-significant tumour–normal sites (the 39-site set); **S_TN_u** unadjusted-shared sites (2,150);
  **C_cis** cis-coupling shortlist; **C_cis_all** cross-cancer cis meta-significant pairs; **H_provisional** editing-hub
  candidates; **R_c** site-level rewiring scores. Tests **V2** (tumour–normal effect, adjusted/unadjusted), **V3** (cis
  coupling in tumour/normal), **V4** (hub), **V5** (rewiring score).

## Models (`results/tables/audit`)
- **M0** unadjusted; **M1** pre-specified pooled-residual (AEI + ADAR1 + depth); **M2–M8** alternative covariate sets;
  **PD1–PD8** paired-difference analogues (see `analysis/audit/estimator_sensitivity.py`).

## Decision records cited in code comments
Dated methodological decisions made during the study (identifiers as cited in comments):

| ID | Date | Decision |
|---|---|---|
| D-003 | 2026-09-29 | TCGA raw-read access not used; tiered public-data strategy |
| D-009 | 2026-09-29 | Known-site concordance is partly circular (interpretation caution) |
| D-006, D-006a | 2026-09-29 | Germline SNP filter; dbSNP COMMON flag found over-inclusive, MAF-based filter used |
| D-007 | 2026-09-29 | No open TCGA sample × site matrix; open GEO cohorts used |
| D-008 | 2026-09-29 | Editing callers and tool stack |
| D-011 | 2026-09-29 | Uniform strand handling (unstranded counting, annotation strand) |
| D-012 | 2026-09-29 | Alu Editing Index implementation |
| D-013, D-019 | 2026-09-29/30 | Germline filtering by site class, extended to Alu sites |
| D-021 | 2026-10-01 | Control/pilot QC closed: negative control and replicate criterion |
| D-022 | 2026-10-01 | QC verdict rule and discovery scope, fixed before results |
| D-023 | 2026-10-02 | One-pass STAR for later batches after an equivalence test |
| D-024, D-025 | 2026-10-03/06 | Engineering: batch reuse; dbSNP membership via bitmap |
| D-026 | 2026-10-07 | mpileup re-quantification at established sites |
| D-029 | 2026-10-08 | Site annotation of the first discovery batch; recoding caution |
| D-030, D-032 | 2026-10-09/21 | Network implementation notes; permutation/bootstrap engine and null diagnostics |
| D-034, D-035 | 2026-10-22 | Discovery analysis executed; scientific QC and validation freeze |
| D-036 | 2026-10-26 | Exploratory expression-signature analyses; decision rule for the study direction pre-specified |
| D-037 | 2026-10-27 | Independent validation executed |
| D-040 | 2026-11-16 | Statistical audit of the activity adjustment |
| D-044 | 2026-11-17 | Genotype-dependence screen kept as a separate, evidence-gated analysis |
| D-046, D-047 | 2026-11-17 | Rewiring resolution audit; final rewiring audit and scientific freeze |

### Post-freeze decision records (cited in `revision_analyses/` and `docs/plans/`)
Analyses run after the scientific freeze (D-047). Each was specified in a dated plan before its outputs were examined;
none is a preregistration. Plans and amendment records are in `docs/plans/`.

| ID | Date | Analysis | Published module |
|---|---|---|---|
| D-049 | 2026-11-18 | Reassessment of the activity adjustment and of candidates it may have missed | `adjustment_reassessment` |
| D-050, D-051 | 2026-11-18 | Reproducible editing changes; follow-up evidence audit (replication procedure "P", `fu_lib`) | `reproducible_editing_revision`, `replication_audit` |
| D-052 | 2026-11-19/20 | External ADAR2 perturbation (A549, PASMC) and ADAR2–RNA binding evidence | `adar2_perturbation_binding` |
| D-053, D-054 | 2026-11-20 | ADAR1 perturbation and binding integration; figure restructuring | `adar1_perturbation_binding`, `figure_restructuring` |
| D-055 | 2026-11-20 | LUAD-focused review of novelty with a bounded rewiring summary | (documents only) |
| D-056 | 2026-11-20 | LUAD candidate family and coordinate-level prior-site comparison | `luad_prior_site_comparison` |
| D-057 | 2026-11-20 | LUAD robustness and alternative explanations (incl. corrected LOCO estimator, q09) | `luad_robustness` |
| D-058 | 2026-11-21 | Public single-cell data and the LUAD decreases | `luad_single_cell` |
| D-059 | 2026-11-22 | ADAR regulator (transcription factor) screen | `adar_regulator_screen` |
| D-060 | 2026-11-22 | Independent re-derivation of the corrected LOCO models; figure corrections | `submission_checks` |
| D-061 | 2026-11-23/25 | Second independent LUAD cohort (GSE140343) with the frozen 591-site decrease set; endothelial ADAR2 knockdown (GSE60217, HUVEC) | `second_cohort_validation`; HUVEC in `adar2_perturbation_binding` |
| D-062 | 2026-11-26 | GSE140343 technical robustness (library batch, fragment length, sensitivity analyses), annotation/ADAR evidence, GO enrichment, candidate ranking, prior-site overlap | `robustness_characterisation` |
| D-063 | 2026-11-26 | Functional characterisation of the replicated decreases against matched background: editing–expression coupling (A), predicted microRNA site changes (B), RNA structure with ViennaRNA (C), ENCODE eCLIP overlap (D), gene-weighted sensitivity and integrated candidate table (E), exploratory clinical associations in GSE40419 and GSE140343 (F); new Fig. 1 and supplementary workbooks | `functional_characterisation`, `manuscript_assets` |

Frozen LUAD site sets used from D-061 on: **D591** the 591 discovery decreases; **R420** decreases replicated in the
pooled two-cohort validation (GSE87340 + GSE140343); **R172** decreases replicated in each validation cohort separately.
