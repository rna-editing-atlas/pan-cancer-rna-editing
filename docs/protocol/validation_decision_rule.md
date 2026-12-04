# Manuscript-direction decision rule (protocol amendment v0.8)

Written **2026-10-26, before any Gate-3b validation statistic was computed** (Gate 3b per-sample SA1 was 180/214
complete; no validation matrix, network, rewiring or `validate.py` output existed). Purpose: fix the rule that
selects the primary manuscript direction so the choice cannot be made by inspecting which option happens to look best
. The rule is applied once, to the frozen v0.7 validation output.

## 1. Inputs (all from `results/tables/validation/validation_summary.tsv` and `validation_candidates.tsv`)
- `rep(S)` = replication rate of candidate set S = (candidates meeting the v0.7 candidate criterion) / (testable candidates).
- `sign(S)`, `binom_p(S)` = sign agreement and one-sided binomial p over testable candidates.
- `test(S)` = fraction of candidates testable (measurable in ≥ 10 pairs of ≥ 1 validation cohort).

## 2. Direction criteria (evaluated in this order; a direction qualifies only if **all** its conditions hold)

**Direction A — editing-associated regulatory rewiring (original hypothesis).**
A1. ≥ 1 individual rewiring edge reaches FDR < 0.05 in the discovery set (full universe **or** functional universe F), **and**
A2. ≥ 20 % of R_c candidates replicate (`rep(R_c) ≥ 0.20`) with `binom_p(R_c) < 0.05`, **and**
A3. ≥ 5 hub candidates (H_robust ∪ H_prov) replicate their network properties (V4: z ≥ 1.64 and degree ≥ 80th pct) in a
    validation cohort of the same cancer.
*A1 is already FALSE* (D-035: 0 edges at FDR < 0.05 in the primary and in the F universe, 7/7 cancers). Direction A can
therefore only become primary if Gate 3b produces edge-level significance in a validation cohort, which A1 as written does
not permit; A is consequently retained as a **negative/methodological result**, not as a primary claim, unless A1–A3 all hold.

**Direction B — global vs site-specific editing regulation.**
B1. `sign(S_TN) > 0.5` with `binom_p(S_TN) < 0.05` and `rep(S_TN) ≥ 0.20`, **and**
B2. the activity-dependence contrast replicates: `sign(S_TN_u) ≥ sign(S_TN)` is **not** required, but the adjusted set must
    remain selective — i.e. in validation, the fraction of S_TN_u candidates with same sign must exceed 0.5 (binomial
    p < 0.05) **and** the adjusted-vs-unadjusted asymmetry seen in discovery (2,150 → 39) must be reproduced qualitatively:
    the number of validation-cohort sites with meta-FDR < 0.05 in the unadjusted analysis exceeds that in the adjusted
    analysis by ≥ 5× (computed in the validation cohorts' own pan-cancer meta over the 4 validation cancers), **and**
B3. ≥ 1 named activity-independent site (FLNA or another S_TN member) replicates in ≥ 2 validation cohorts.

**Direction C — functionally prioritised editing events.**
C1. ≥ 5 candidates from (S_TN ∪ C_cis ∪ H_robust) replicate (candidate criterion) in ≥ 1 validation cohort, **and**
C2. ≥ 3 of those carry independent functional annotation (recoding, splice ≤ 8 nt, 3'UTR seed change, pre-miRNA) **and**
C3. for ≥ 2 of them the cis/trans expression relationship replicates in the same direction (V3) **or** an ADAR-isoform
    association (ΔADARB1/ΔADAR1 coupling) is reproduced in validation.

## 3. Selection
1. If exactly one direction qualifies → it is primary.
2. If several qualify → primary is the one with the larger **validated evidence mass** V = (number of independently
   replicated candidates) + 2 × (number of replicated candidates carrying independent functional annotation);
   ties broken by `test(S)` (breadth of testability), then by lower reliance on a single cohort.
3. If none qualifies → **no primary biological direction is claimed.** The manuscript then becomes the
   *resource + methodological decomposition* paper (working title "An open-cohort pan-cancer map of A-to-I editing
   separates global ADAR activity from site-specific differences, and bounds what correlation networks can resolve"),
   whose claims are: (i) the open-data resource and validated quantification, (ii) the quantified global-vs-site-specific
   decomposition, (iii) the permutation-calibrated negative result on edge rewiring, (iv) the abundance-dependence caveat
   for editing–expression coupling. A focused recovery plan is written instead of biological over-claiming.
4. Whatever is selected, the other directions are reported as secondary/exploratory sections with their own evidence labels.

## 4. Reporting commitments (independent of the outcome)
- Every claim carries one of: implemented · executed · statistically supported · independently replicated · mechanistically
  supported. "Independently replicated" requires the v0.7 candidate criterion met in a cohort not used for discovery.
- FLNA and AZIN1 are labelled **known** editing events used as positive controls (literature in
  `docs/reports/literature-novelty-2026-10-26.md`); they are never presented as discoveries.
- Cancer types without a validation cohort (STAD, THCA, BRCA, COAD, LUSC, PRAD) are reported as "not validated — no open
  paired cohort available", never as validated.
- Non-replication in an underpowered cohort (KIRC n = 10; MDE 0.41 logit) is reported as inconclusive, not as refutation.
