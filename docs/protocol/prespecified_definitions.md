# SA3/SA4 pre-specified definitions — v0.1 (written 2026-09-29, BEFORE any network result exists)

Purpose: fix the operational definitions of "editing-associated edge", "rewiring", "editing hub" and
"shared / cancer-specific" before data are inspected (study protocol §14–§17, §28). Later changes get a
new version number and a decision-log entry stating what was seen before the change.

## 0. Inputs and notation
- Sites *s*: SA1 high-confidence A>G sites (`newly_called`) measurable (edited+ref ≥ 10 reads) in
  ≥ `n_min` = 10 samples of the group analysed. Levels `e_si` ∈ [0,1]; never imputed.
- Samples *i* in cancer *c*, group *k* ∈ {T (tumour), N (matched adjacent normal)}.
- Genes *g*: expression log2(CPM+1) from the same RNA-seq, genes with CPM ≥ 1 in ≥ 20% of samples.
- Global covariates per sample: own AEI (SA1), ADAR (ADAR1) and ADARB1 log2 CPM, log10 usable read pairs,
  purity (tumour; ESTIMATE-type proxy where ABSOLUTE is unavailable), cohort/batch.

## 1. Covariate-adjusted editing
`y_si = logit((e_si + 0.01)/1.02)`; within (c,k): `y_si = a_s + b_s·AEI_i + c_s·ADAR1_i + d_s·depth_i
[+ purity_i] [+ cohort_i] + r_si` fitted per site on measurable samples. **Primary analyses use the
residuals `r_si`** ("global-activity-adjusted editing"); every result is also reported on unadjusted
`y_si` so the effect of adjustment is visible (§11: if co-editing vanishes after adjustment, that is the
result).

## 2. Edge layers (typed; never merged into one untyped graph)
| Layer | Edge | Statistic | Edge call |
|---|---|---|---|
| L1 cis | site *s* → host gene / genes whose TSS is within ±500 kb | β from `expr_g ~ r_s + covariates` (robust SE) | BH-FDR < 0.05 within (c,k) |
| L1 trans | site *s* → any expressed gene | same | BH-FDR < 0.01 within (c,k), |standardised β| ≥ 0.2 |
| L2 co-editing | site *s* — site *t* | Spearman ρ on residuals, pairwise-complete (≥ n_min shared) | BH-FDR < 0.05 and |ρ| ≥ 0.3 |
| L3 sequence consequence | site → miRNA target gain/loss, RBP (eCLIP) overlap, recoding, splice | SA2 evidence tier | static (not group-specific) |
Terminology: L1 = **editing–expression association** (not "edQTL"); L2 = **co-editing association**.
Sensitivity: L2 recomputed with graphical lasso (partial correlations) on sites measurable in ≥ 80% of samples.

## 3. Rewiring (tumour vs matched normal, within cancer)
For an L1/L2 edge *(s,x)*: `z_k = atanh(ρ_k)` (L2) or standardised β_k (L1).
`Δ_sx = z_T − z_N`. Null: 1,000 permutations swapping T/N labels **within patient** (paired design);
edge-level p = permutation p; BH across edges tested.
Edge classes: **gain** (FDR_T < 0.05, FDR_N ≥ 0.2, Δ significant), **loss** (reverse), **sign reversal**
(both significant, opposite sign), **magnitude change** (same sign, Δ significant).
**Site rewiring score** `D_s = mean_x |Δ_sx|` over all x tested with *s*; reported as the permutation
z-score `(D_s − mean(D_s^perm)) / sd(D_s^perm)`. No weighted sums of heterogeneous quantities.
Stability: 200 bootstrap resamples of patients; module membership (igraph Leiden on L2, resolution
grid 0.5/1/2) change between T and N via adjusted Rand index vs permutation null.

## 4. Editing-hub dimensions (kept separate)
prevalence (fraction of measurable samples with level ≥ 0.01) · variability (MAD of r) ·
L1 degree · L2 degree · rewiring z (D_s) · functional evidence tier (SA2) · cross-cohort
reproducibility · cancer specificity (§5) · clinical association (SA4).
**Hub call (primary):** site in the top 10% for L1+L2 degree **and** rewiring z ≥ 3, with both
properties retained in ≥ 70% of bootstrap resamples; reported for top 5/10/20% to show the call is not
threshold-driven. A composite E-hub score is only introduced if the dimensions are shown to be
concordant (Kendall W > 0.5); otherwise the multidimensional profile is the product.

## 5. Pan-cancer design
Per cancer estimate (β, ρ or Δ with SE) → random-effects meta-analysis (REML), τ², I².
- **shared:** meta FDR < 0.05, I² < 50%, same sign in ≥ 70% of cancers where measurable;
- **partially shared:** meta FDR < 0.05 and I² ≥ 50%, or same sign in 40–70%;
- **cancer-enriched:** interaction test (c vs rest) FDR < 0.05 with larger |effect| in c;
- **cancer-specific:** significant in c, and in every other cancer the site is measurable in ≥ n_min
  samples **and** the 95% CI excludes c's effect. A site that is simply unmeasurable or underpowered
  elsewhere is labelled **"undetermined specificity"**, never "specific".
Leave-one-cancer-out re-estimation for every shared call.

## 6. Leakage control
Discovery and validation are separated **by study**: where a cancer has ≥ 2 open cohorts, hubs are
discovered in one and tested in the other (LIHC GSE77314 → GSE94660; HNSC GSE127165 → GSE130605;
LUAD GSE40419 → GSE81089/GSE87340; THCA GSE213647 → GSE153659; KIRC GSE126964 → GSE102101).
Thresholds, covariates and filters are frozen before the validation cohort is analysed. Seeds: 20260929.

## 7. Clinical (SA4)
Continuous covariate-adjusted editing (or hub/module scores) in multivariable Cox models
(age, sex, stage, purity, cohort), Schoenfeld tests for proportional hazards, BH-FDR, HR per SD with
95% CI. No cut-point optimisation. TCGA-scale clinical analyses use only Tier-1 global indices unless
site-level TCGA data become available (D-007).

---
## Amendment v0.2 (2026-10-09, before the final SA3 run; motivated by the Gate-2 dry run, not by results)
§3 **Rewiring tested universe.** Edge-level rewiring tests, edge classes and the site score D_s are computed
on an **outcome-independent universe of edges**, never on edges pre-selected for significance in one group
(the dry run showed that selecting on observed significance and then permuting labels yields D_s z-scores
that are positive for essentially every site — a selection artefact). Universe: L1 cis = all cis pairs tested
in both groups; L1 trans = a fixed, seeded random set of 200 expressed genes per site; L2 = a fixed, seeded
random set of 100 partner sites per site. The L1/L2 *network layers* themselves (§2) are unchanged and are
reported separately. Gain/loss classes require FDR < threshold in one group and FDR ≥ 0.2 in the other (as
written in §3); edges meeting neither pattern but with significant Δ are "ambiguous". The D_s null is the
per-site mean |Δ| under the same within-patient label permutations (1,000).

## Amendment v0.3 (2026-10-21, before the Gate-3 SA3 run; no Gate-3 network/rewiring result had been inspected)
Computational restatement only — definitions unchanged:
- The permutation (§3) and bootstrap (§4) statistics are computed exactly, for all 1,000 permutations / 200
  resamples at once, from per-edge row quantities (mask, A, B, A², B², AB) combined with row-weight matrices
  (label-swap indicators; resample multiplicities). This is algebraically identical to recomputing the masked
  pairwise-complete Pearson correlations on the relabelled / resampled rows.
- L1 expression values entering rewiring and bootstrap are the **covariate residuals of expression** (the same
  quantities used for the L1 layer in §2), not raw log2 CPM; the Gate-2 dry-run code had used raw CPM here.
- Bootstrap degree (§4 stability) is the degree within the outcome-independent universe of §3 (all cis pairs,
  200 seeded genes/site, 100 seeded partners/site) with the §2 layer thresholds applied within the universe; the
  observed hub call keeps the full-network degree. Documented as an approximation alongside D-030.
- Hub dimensions prevalence (fraction of measurable samples with level ≥ 0.01) and variability (MAD of
  residuals) are now computed from editing levels / residuals in `sa3_networks` (`sites_used.tsv`); the dry-run
  code had evaluated prevalence on residuals (a bug, fixed before any Gate-3 result).

## Amendment v0.4 (2026-10-22, after the first Gate-3 `sa3_networks` run was inspected; before any rewiring/hub/meta result)
What had been seen (recorded for transparency): per-group edge counts only (`summary.tsv`), the p/FDR distributions
of two groups (THCA normal, KIRC normal), the identities of the three most-connected trans sites in THCA normal.
No rewiring, hub, bootstrap or pan-cancer result existed.
1. **Site eligibility (§0)**: a site enters the network layers only if it is measurable (≥ 20 reads) in ≥ n_min
   samples **and edited (level ≥ 0.01) in ≥ n_min of those samples**. Reason: the union contains sites edited in
   few samples of a given group (median mean level < 0.01); their logit vectors are near-constant, and two such
   sites with the same sparsity pattern have identical covariate residuals (ρ = 1), which produced tens of
   millions of degenerate L2 "edges" in the 10–11-sample groups (KIRC, COAD). Degenerate, not biological.
2. **Test df (§2)**: correlation t-tests between residual vectors use df = n − q − 1 (q = design columns incl.
   intercept; q = 4–5 here), not n − 2 — the residualisation removes q − 1 further degrees of freedom; material
   for the 10–16-sample groups.
3. **Bug fix**: cis p-values that are undefined (zero-variance gene over a site's measurable samples) were passed
   to BH, which returned NaN for every cis edge → "0 cis edges" in every large group. Undefined tests are now
   excluded from the cis list before BH.
All thresholds, layers, rewiring definitions and the hub call are unchanged.

## Amendment v0.6 (2026-10-22, SA3 QC; defined before the restricted p-values were inspected)
§3 **Secondary rewiring universe F (pre-specified, functionally defined).** Edge-level rewiring is additionally tested
within F = host-gene cis edges (site → its host gene) whose site carries independent SA2 functional evidence
(3'UTR miRNA-seed target gain/loss, protein recoding, splice region ≤ 8 nt, pre-miRNA/seed overlap). F is defined from
SA2 annotation only — never from rewiring statistics. The same permutation p-values are used; BH is applied within F
per cancer; primary threshold FDR < 0.05 (FDR < 0.10 reported as suggestive). The primary (full-universe) test and its
result (0 edges) remain the primary result. A parametric Fisher-z Δ test is reported as an exploratory sensitivity
analysis only, with its calibration against the permutation p.
