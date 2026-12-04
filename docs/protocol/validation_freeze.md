# Gate 3b — independent validation freeze (protocol amendment v0.7; written 2026-10-22, BEFORE any validation sample was analysed)

Discovery/validation split by study (protocol v0.1 §6). Validation cohorts acquired 2026-10-22 (sheet
`metadata/validation_samples.tsv`, 107 pairs): LIHC GSE94660 (21 pairs) · HNSC GSE130605 (49 pairs; patient 106 excluded —
used in the pilot) · LUAD GSE87340 (27 pairs, 2×50 bp) · KIRC GSE102101 (10 pairs). THCA GSE153659 has no adjacent-normal
samples (excluded from paired validation); **STAD and BRCA have no open paired validation cohort** (ENA/GEO search
2026-10-22: largest open STAD T/N RNA-seq sets are ≤ 6 pairs) → STAD/THCA/BRCA candidates are "not validated — no cohort".

## 1. Frozen candidate sets (from the discovery set only; never modified after validation data are seen)
| Set | Definition | n | File |
|---|---|---|---|
| H_robust | stable hubs classified *robust* by the hub audit | 18 (STAD 14, THCA 4) | `results/tables/discovery/hub_audit.tsv` |
| H_prov | stable hubs classified *provisional* | 52 (HNSC 8, LIHC 2, LUAD 3, STAD 37, THCA 2) | idem |
| H_tq | stable hubs *technically questionable* (reported, not validated) | 5 (STAD) | idem |
| S_TN | pan-cancer **shared** tumour−normal editing differences after AEI/ADAR1/depth adjustment | 39 (22 up, 17 down) | `pancancer_editing_tn_adjusted_shared.tsv` |
| S_TN_u | unadjusted shared T−N sites (global-activity face; set-level test only) | 2,150 | `pancancer_editing_tn_unadjusted_shared.tsv` |
| R_c | shared rewiring sites after centring | 29 | `pancancer_rewiring_centered_shared.tsv` |
| C_cis | cis host-coupling shortlist (k ≥ 3 cancers, I² < 50, no abundance flag) | 17 (12 tumour, 5 normal) | `cis_host_coupling_shortlist.tsv` |
| C_cis_all | cross-cancer host-coupling meta FDR < 0.05 (secondary) | 113 | `cis_host_coupling_meta_fdr05.tsv` |
| Controls | FLNA Q2341R chrX:154351582 (activity-independent, down in tumour); AZIN1 S367G chr8:102829408 (unadjusted up, adjusted null) | 2 | — |
Edge-level rewiring: **no candidate edges** (primary test and functional universe F both negative) — nothing to validate.

## 2. Frozen pipeline (identical to discovery)
SA1 per-sample one-pass STAR (sa1-v4 container `rna-editing/1.0`, D-023) → **quantification only at the discovery union**
(`intermediate/discovery_cohort/candidates/hc_ag_sites.bed`, 1,745,311 sites; no new discovery) with `quantify_mpileup.sh`
→ wide matrix → expression (`build_expression.py`) → `build_networks.py` v0.4 (same thresholds, n_min = 10, ≥ 20 reads,
edited ≥ 0.01 in ≥ n_min) per validation cancer → `rewiring.py` (1,000 perms, same universe rules) →
`hub_stability.py` (200 boots) → `validate.py` (tests below). QC gates Q01–Q17 and the D-022 exclusion rule apply.

## 3. Frozen tests and success criteria (one-sided in the discovery direction; α = 0.05 per candidate; set-level binomial sign test)
| Question | Set | Statistic in the validation cohort | Candidate success | Set success |
|---|---|---|---|---|
| V1 measurability | all | measurable (≥ 20 reads) in ≥ 10 pairs, both groups | — | report fraction |
| V2 T−N direction (adjusted) | S_TN, Controls | paired difference of pooled-fit residuals (same model as pan-cancer v0.5), per cancer | same sign AND one-sided p < 0.05 | sign agreement > 50 % (binomial p < 0.05) AND ≥ 50 % of measurable candidates replicate |
| V2u T−N direction (unadjusted) | S_TN_u | paired difference of logit levels | same sign | sign agreement > 50 % (binomial) |
| V3 cis host coupling | C_cis (matching group), C_cis_all | masked Pearson r of residuals (v0.4) | same sign AND one-sided p < 0.05 | as V2 |
| V4 hub replication | H_robust / H_prov in LIHC, HNSC, LUAD, KIRC | universe degree percentile and rewiring z (1,000 perms) | z ≥ 1.64 AND degree ≥ 80th percentile among eligible sites | report per hub; no set test (n small) |
| V5 rewiring-effect replication | R_c | D_s − μ_null, z | z ≥ 1.64 | sign agreement > 50 % (binomial) |
| V6 heterogeneity | S_TN, C_cis | discovery vs validation effect: Cochran Q (2 estimates) | — | report I² distribution |
Interpretation rules: a candidate that is not measurable in a validation cohort is **"not testable"**, never "failed";
a cohort without a matching cancer cannot test cancer-specific candidates (STAD/THCA/BRCA → "no validation cohort").
Replication claims are made only for candidates passing the candidate criterion in ≥ 1 independent cohort of the same cancer
(S_TN/C_cis: same cancer not required — pan-cancer claims are tested in every validation cancer).

## 4. What each cohort can / cannot answer
| Cohort | Can | Cannot |
|---|---|---|
| GSE94660 LIHC (21 pairs, HBV-HCC, unstranded polyA, 2×100) | V1–V3, V5 (pan-cancer sets); V4 for the 2 LIHC hubs | STAD/THCA/HNSC/LUAD hubs; aetiology differs from GSE77314 (mixed) |
| GSE130605 HNSC (49 pairs, laryngeal, 2×150) | V1–V5; V4 for the 8 HNSC hubs | oral/pharyngeal generalisation |
| GSE87340 LUAD (27 pairs, 2×50) | V1–V3, V5; V4 for the 3 LUAD hubs; survival exists (SA4 exploratory) | lower measurability expected (50-bp reads) |
| GSE102101 KIRC (10 pairs, 2×75) | V1, V2/V2u (sign only), V3 (sign only) | powered tests (n = 10) |
No cohort: STAD (56 hubs), THCA (6), BRCA.

## 5. Power (reported with results; pre-specified formulae)
Paired t-test on logit differences: minimum detectable effect at 80 % power, α = 0.05 one-sided: d = (t_{1−α} + t_{0.8})/√n ×
SD; with SD_logit ≈ 0.5 (discovery), MDE ≈ 0.28 (n = 21), 0.18 (n = 49), 0.24 (n = 27), 0.41 (n = 10). Correlation
replication (one-sided α = 0.05, 80 %): r_min ≈ 0.52 (n = 21), 0.35 (n = 49), 0.46 (n = 27), 0.72 (n = 10).
