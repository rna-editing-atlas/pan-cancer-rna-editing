# Analysis plan: robustness and alternative explanations of the LUAD decreases (D-057, 2026-11-20)

**Status.** Written and committed before any analysis in this plan was run. It is **not a preregistration**: the
author of this plan knows every D-056 result (196/318 replicated; 189 PR, 166 PD; 26/27 patients; ADARB1 and endothelial
associations; the Sharpnack comparison). Its purpose is to fix questions, inclusion rules, estimators, multiplicity
families and decision rules before the new numbers are seen, and to make later changes visible.

**Review basis.** D-056 (`docs/manuscript/luad_revision_2026-11-20/`, commit a73f79e) stays unchanged. All new work goes
in:
- `docs/manuscript/luad_robustness_2026-11-20/` for the plan, ledger, reports and revised manuscript;
- `revision_analyses/luad_robustness/` for code;
- `results/luad_robustness/` for outputs.

**Frozen objects (never redefined from new results).**
- *Decrease set.* The 591 LUAD cancer-level decreases: `r01_C2_site_cancer.tsv`, LUAD rows with negative effect.
- *Validation outcome.* D-056/D-051 primary procedure "P" (`fu_lib.replication_table`): one-cohort one-sided t-test,
  df n−1 (n−4 under PD), BH over all testable LUAD cancer-level candidates (increases and decreases), testable at
  ≥10 pairs with ≥20 reads in both samples, frozen per-model site universe.
- *Validation cohort.* GSE87340 (27 pairs). *Discovery cohort.* GSE40419 (58 pairs).
- *Covariates.* Alu Editing Index (AEI_pct), ADAR1 log2 CPM, log10 usable pairs (COVCOLS); PR = Eq. 2; PD = Eq. 3.
- *Seeds.* 20261120 for all new resampling; 20260929 is kept wherever an existing function is reused unchanged.

**Evidence labels used in the ledger and results matrix.**
- **P**: pre-specified in this plan as a primary check of its family.
- **S**: pre-specified sensitivity analysis. Reported whatever its result, but never used to redefine the primary result.
- **X**: exploratory. Hypothesis-generating only.
- **D**: descriptive (no test).

The manuscript-level evidence levels C/R/E/S of D-056 are unchanged. All analyses here sit at manuscript level "S"
(dated specification after earlier results) or "E".

**Multiplicity.**
- Within each site-level analysis, BH is applied over the family defined in this plan.
- Per-patient association analyses: BH across the variables listed for that analysis within each cohort.
- Families are not merged, split or redefined after results are seen. Counts under sensitivity specifications use
  the same BH family construction as the primary procedure.

---

## Family 1: checks of the central LUAD replication claim

| ID | Question | Data and inclusion | Comparison and estimator | Expected limitation | Label |
|---|---|---|---|---|---|
| R1 | Do library-level recomputations reproduce D-056 exactly? | GSE87340, 591 decreases | 196/318 (M0), 189 (PR), 166 (PD) by `fu_lib` from library data | none; gate | P (gate) |
| R2 | How uncertain is the replication count and the effect retention? | GSE87340, 27 pairs | patient bootstrap (2,000 resamples of pairs; resampled pairs keep their identity as distinct pseudo-patients), recomputing per-site t-tests, testability and BH over the full LUAD family each time. Outputs: replicated decreases (count, fraction of testable), direction agreement, median validation/discovery effect ratio, slope through origin. Exact Clopper–Pearson intervals for 196/318 and 296/318 are reported alongside, flagged as treating sites as independent | sites are correlated; the bootstrap of 27 pairs is itself coarse | P |
| R3 | How stable is replication to patient removal beyond leave-one-out? | GSE87340 | all 351 leave-two-out subsets; random subsets of k = 10, 15, 20, 24 pairs (200 each, seed 20261120); replicated decreases, testable decreases, direction agreement | subsets overlap; this is a power curve, not independent replication | S |
| R4 | Why are 273 of the 591 not testable, and does the testable subset differ from the rest? | 591 decreases | reason per site (not in validation frozen universe; <10 pairs with ≥20 reads); compare testable vs untestable on discovery effect, discovery Δ level, median discovery coverage, region, repeat class (Mann–Whitney/χ², BH over the comparisons) | validation reads are 2×50 vs 2×101 in discovery | D/S |
| R5 | Is breadth within patients robust to measurement thresholds and site dependence? | 591 decreases; both cohorts | per patient: fraction lower in tumour at ≥20 reads (D-056), ≥30, ≥50 reads; non-flagged sites only; one lead site per 1-kb locus; Δ editing level scale. Per-patient 95% CI by locus-block bootstrap (1,000). Count patients with lower bound > 0.5 | the decrease set is discovery-selected; within-patient breadth in discovery is not independent evidence | S |
| R6 | Could tumour–normal technical differences within the validation cohort produce decreases? | GSE87340 libraries | paired tumour − normal differences in usable pairs, duplication, AEI SNR, measurable-site count (Wilcoxon, BH over these 4); Spearman of patient mean Δlogit with Δlog10 depth and Δmeasurable sites | 27 pairs | S |
| R7 | Is there a second independent LUAD tumour–normal cohort available without a large download? | local inventory of all BAMs, matrices and metadata; D-051 feasibility table | feasibility only; if none, document GSE140343 size, compute and the exact proposed analysis (frozen set, R1 procedure) without downloading | — | D |

**Decision rules (Family 1).** These rules concern the replication claim only.
- *Strengthened.* All of the following hold:
  - R2: the bootstrap 95% interval for the replicated fraction excludes 0.25;
  - G5: the sign-flip null 95th percentile is below 10% of the observed count;
  - R3: the median count with 20 pairs is ≥50% of 196;
  - G3: every technical sensitivity keeps ≥50% of 196.
- *Weakened.* Any of the following:
  - R2: the interval includes 0.25;
  - G3: any technical sensitivity (coverage, transform, test) falls below 50% of 196;
  - G5: the null 95th percentile reaches ≥25% of the observed count.
- *Unchanged.* Otherwise.
- *Cohort replication.* The claim stays "one validation cohort" unless R7 finds and analyses a second cohort.

## Family 2: global activity and technical explanations

| ID | Question | Data | Comparison and estimator | Expected limitation | Label |
|---|---|---|---|---|---|
| G1 | How much of each LUAD decrease effect is retained under PR and PD, and how does significance change? | discovery (58 pairs, per-cancer t) and validation (27 pairs) | per site: retention r = δadj/δunadj, SE ratio κ; attenuation- vs uncertainty-dominant losses (ln(1/r) ≥ ln κ, as in D-054); median r with locus-cluster bootstrap CI; significant counts per model. Same for the 467 LUAD increases as the internal comparison | PR removes tumour-associated variance by construction | P |
| G2 | Do conclusions depend on the choice of activity covariates? | validation; discovery | PD and PR with covariate sets (a) AEI; (b) ADAR1; (c) depth; (d) LOCO-chromosome pooled Alu index (non-overlapping with the site) + ADAR1 + depth; (e) leave-candidates-out global index (pooled editing over all non-candidate union sites measurable in the library) + ADAR1 + depth; (f) primary + log measurable-site count + duplication fraction. Replicated decreases (validation, primary BH family) and median retention | covariates are proxies; more covariates cost df with 27 pairs | S |
| G3 | Do coverage, measurability, transform or test choice drive the result? | validation | (a) per-pair inclusion at ≥50 reads; (b) PD with the site's own Δlog10 coverage as covariate; (c) exclude sites with tumour–normal measurability imbalance ≥0.25 in validation; (d) Δ editing level instead of logit; (e) one-sided Wilcoxon signed-rank instead of t; (f) REDIportal-known sites only; (g) Alu sites only. Each with BH over the correspondingly defined LUAD family | (f), (g) change the family | S |
| G4 | Could adjustment erase a real site-specific effect, or create a spurious retained effect? | validation LUAD; background = union sites testable in validation LUAD and not LUAD candidates, with discovery |effect| < 0.1 or not discovery-eligible | spike-ins (1,000 background sites per δ, δ = 0.2, 0.35, 0.5 logit subtracted from tumour logit): (i) site-specific spike → retention and nominal detection under M0, PR, PD; (ii) activity-coupled spike (tumour shift proportional to the patient's ΔAEI, scaled to mean δ) → retention under PR, PD. Compare observed LUAD-decrease retention with (i) and (ii) | spike-ins on background sites inherit their noise; real effects may be partly activity-coupled | P |
| G5 | What replication count arises with no true effect? | validation | 1,000 within-patient sign-flip replicates of the validation differences of all LUAD candidates; replicated decreases per replicate; also discovery: 100 sign-flip replicates of LUAD discovery over all LUAD-eligible sites, counting per-cancer FDR < 0.05 decreases | flips break real structure only in the sign | P |

**Interpretation rule (Family 2).**
- *Statistically separable.* The decreases are "largely retained" if, in validation, the median PD retention ≥0.7
  and ≥50% of the 196 still replicate under every G2 set.
- *Wording.* "Largely retained" applies to measured proxies only; independence from global activity is never claimed.
- *Change in significance.* A change in significance alone is not interpreted biologically. G1 and G4 are reported
  together.

## Family 3: tissue composition and ADAR explanations

**Signatures** (pre-specified; mean z-score of log2 CPM across the libraries of each cohort, as in D-051):

| Signature | Genes |
|---|---|
| endothelial | PECAM1 VWF CDH5 CLDN5 EMCN |
| capillary endothelial | CA4 HPGD |
| AT1 | AGER RTKN2 CLIC5 EMP2 |
| AT2 | SFTPC SFTPA1 SFTPA2 SFTPD LAMP3 |
| fibroblast | COL1A1 COL1A2 DCN LUM PDGFRA |
| smooth muscle / pericyte | ACTA2 MYH11 DES CNN1 RGS5 |
| macrophage | CD68 CD163 MARCO C1QA C1QB |
| lymphocyte | PTPRC CD3E MS4A1 CD79A NKG7 GZMB |
| lymphatic | PROX1 LYVE1 CCL21 |
| ciliated / club | FOXJ1 CAPS TPPP3 SCGB1A1 SCGB3A2 |
| proliferation | MKI67 TOP2A CCNB1 BIRC5 CDK1 |

The D-056 alveolar, stromal and immune signatures are kept unchanged for continuity.

| ID | Question | Data | Comparison and estimator | Expected limitation | Label |
|---|---|---|---|---|---|
| C1 | Which changes track the per-patient decrease? | discovery 58, validation 27 pairs; outcome = patient mean Δlogit over the 591 | Spearman ρ with 95% percentile bootstrap (2,000) for ΔADARB1, ΔADAR1, ΔAEI and the 11 signatures; BH across these 14 per cohort | signatures are bulk proxies; ADARB1 is expressed by endothelial and other normal cells | P |
| C2 | Are ADARB1 and composition distinguishable? | as C1 | Spearman matrix and VIF among ΔADARB1, ΔADAR1, ΔAEI and signatures; composition PC1–PC2 (PCA of the 11 Δsignatures within cohort). **Rule:** non-distinguishable if |ρ(ΔADARB1, Δsignature)| ≥0.8 or VIF ≥5 | — | P |
| C3 | Does each explanation remain after adjustment for the other? | as C1 | rank partial ρ (bootstrap CI): ΔADARB1 given each signature singly; ΔADARB1 given composition PC1+PC2; each signature given ΔADARB1. Consistency required in both cohorts for any statement | 27 pairs; wide intervals | P |
| C4 | Do the same associations hold cross-sectionally within normals and within tumours (no tumour-status contrast)? | libraries of each group separately; outcome = mean logit over the decrease sites measurable in that library | Spearman and rank partial correlations of the outcome with ADARB1 and the endothelial signature (and each given the other) | small n per group; composition varies less within normals | S |
| C5 | Are the decreases retained when composition signatures or ADARB1 enter the validation model? | validation PD; primary BH family | covariates: (a) ΔADARB1; (b) Δendothelial + ΔAT1 + ΔAT2; (c) composition PC1+PC2; (d) primary covariates + Δendothelial; (e) primary + ΔADARB1. Replicated decreases and median retention; the 467 increases as comparison | over-adjustment: ADARB1 and composition may be on the causal path; df loss with 27 pairs | S |
| C6 | Are decrease sites more ADARB1-tracking than comparable sites, site by site? | discovery LUAD; candidate sites vs background (LUAD-eligible non-candidates, ≥20 pairs measurable) | per site Spearman of Δy with ΔADARB1 and with Δendothelial; difference of medians (decreases − background) with locus-cluster bootstrap CI; within-site partial ρ for ADARB1 given endothelial | site selection on the tumour–normal effect induces association with any tumour-associated variable; the background comparison mitigates but does not remove this | X |
| C7 | Across normal human tissues (GTEx), do decrease sites track ADARB1 more than background? | Tan 2017 per-tissue site levels (hg19 → GRCh38, already lifted in `data/processed/tier1`), tissue median ADAR/ADARB1 RPKM from the same supplement | per site Spearman across tissues of editing level with tissue median ADARB1 and ADAR (sites with ≥20 tissues); decreases vs LUAD-tested background, stratified by Alu | between-tissue variation is itself composition; GTEx is normal tissue only | X |
| C8 | What do published cell-type and ADAR-overexpression data show at overlapping sites? | Gabay 2022 Supp. Data 6–8 (CDS sites; Tabula Sapiens cell populations; ADAR1-OE vs ADAR2-OE vs WT) | descriptive values at any of the 591 decreases present | CDS sites only; overlap expected to be a handful | D |
| C9 | Is the replication concentrated in a few genes, loci, contexts or patients? | validation | (a) leave-one-gene-out: range of replicated count over genes; (b) excluding the 10 genes with most decrease sites; (c) replication by region and repeat class with exact CIs; (d) excluding the 3 patients with the most negative and, separately, the 3 with the least negative mean Δlogit; (e) share of the summed negative Δ level from the top 10% of sites (D-051 metric) | — | S |
| C10 | ADAR1 iCLIP/perturbation and ADAR2 knockdown | existing D-052/D-053 results only | no new test; restated with tissue and assay limits | cell lines; sparse overlap | D |

**Interpretation rules (Family 3).**
- *Composition explains the decrease.* Supported if, in both cohorts, the rank partial ρ of ΔADARB1 given
  composition PC1+PC2 has a 95% CI including 0 while a composition variable given ΔADARB1 excludes 0.
- *ADARB1 is distinguishable.* The reverse pattern.
- *Unresolved.* Both, neither, or inconsistent between cohorts.
- *Retention under composition adjustment (C5).* Reported as "not accounted for by the measured signatures" only. It
  never establishes malignant-cell origin.

## Family 4: specificity and external evidence

| ID | Question | Data | Comparison and estimator | Expected limitation | Label |
|---|---|---|---|---|---|
| S1 | With equal sample size, do other cancers show as many per-cancer decreases as LUAD? | discovery cancers with ≥11 pairs (STAD 59, LUAD 58, HNSC 58, THCA 55, LIHC 50, BRCA 14, KIRC 11) | subsample each to n = 11 (all seven) and n = 50 (five), 100 subsamples (seed 20261120); per-cancer t over sites eligible in the subsample; FDR < 0.05 decreases, increases, and decrease fraction; median and 95% subsampling interval. **Rule:** "observed most clearly in LUAD" if LUAD's median decrease count exceeds the upper 95% limit of every other cancer at both n | one study per cancer (study and cancer confounded); eligible-site counts differ | P |
| S2 | Do cancer-level decreases of other cancers replicate in their own validation cohorts as LUAD's do? | D-051 same-cancer replication (HNSC, KIRC, LIHC) | replicated/testable decreases per cancer with exact CI; descriptive comparison only (cohort sizes differ) | different power | D |
| S3 | Do the LUAD decrease sites decrease in other cohorts? | D-051 cross-cancer table | unchanged; reported with selection caveat | discovery selection | D |
| S4 | Can further published LUAD coordinate lists be obtained and mapped? | bounded search (≤45 min) of open supplementary files with LUAD tumour–normal site statistics (e.g. Peng et al. 2018 Cancer Cell recoding sites) | only if downloadable openly, ≤50 MB, with coordinates, assembly and direction; then the D-056 specification (liftover, base gate, control gate, exact match) unchanged; otherwise recorded as not obtained | — | S |
| S5 | Network rewiring | — | not re-run: no new data or resolution gain is available (permutation floor and cohort sizes unchanged). Recorded in the ledger | — | D |

## Outputs and change control

- `run_ledger.tsv`: every attempted analysis, including failed, infeasible and null results. Fields: ID, label, start
  and end time (KST), script, inputs, outputs, status, one-line result, deviations.
- `input_manifest.tsv`: sha256 of every input table and matrix used.
- **Changes to this plan.** Each change is appended below with its time and reason. The original text above is
  never edited after the commit.

## Amendments

(none at commit)

**A1 (2026-11-20 17:54 KST, after Families 1 and 2 had run; post hoc).** G2 gave 93 replicated decreases under PD with
specification (e) and 114 under PR with (d), against 166 and 189 under the primary covariates. These results are below
the plan's 50% threshold for (e)/PD. **Added (label X, post hoc diagnostic):** for each G2 specification in validation,
compute:
- the median SE ratio against the unadjusted model;
- the attenuation- vs uncertainty-dominant split of the lost sites (as in G1);
- the correlation of each covariate's within-patient difference with the primary covariates' differences;
- the R² of tumour status on the covariate set.

The purpose is to explain the losses, not to replace the rule. The pre-specified Family 2 rule is applied as written:
it is **not met**, because (e)/PD keeps 93 of 196 (47%).

**A2 (2026-11-20 17:54 KST, before C7 was run).** Added a C7 sensitivity analysis excluding the 13 GTEx brain tissues.
Brain tissues have the highest ADARB1 expression and distinct editing, and could dominate a cross-tissue correlation.
Label S within C7.

**A3 (2026-11-20 17:57 KST; defect correction).** The A1 diagnostic showed a pooled Alu index of about −30%, which is
impossible.
- *Cause.* `edited_wide`/`er_wide` encode "not covered" as −1 (`src/sa1/bin/build_matrix.py`). The LOCO-chromosome
  index summed those −1 values.
- *Scope in D-057.* G2 specification (d), PD and PR, in the first q02 run, and the (d) rows of the first q02b run. All
  other uses apply a ≥20-read threshold and are unaffected; that includes specification (e), which uses measurable
  sites only.
- *Fix.* The sentinel is clipped to 0, and q02 and q02b are rerun. The first-run outputs are superseded (ledger rows
  kept).
- *Pre-existing scope.* `src/audit/estimator_sensitivity.py` (D-040) has the same defect, so models M6, M7 and PD6 in
  `results/tables/audit/*` (Table S11 and the alternative-covariate panels of Fig. S8B/S9B) used a corrupted index.
  The original files are not modified. A corrected copy (`q09_d040_adjustment_sensitivity_sentinel_fixed.py`, single
  change) writes to `results/luad_robustness/q09_d040_sentinel_fixed/`, and its effect is reported.

**A4 (2026-11-20 17:58 KST; implementation correction after inspection of C5).** In C5(c), the composition PC scores
were computed from mean-centred Δsignatures. A paired-difference intercept is the effect at ΔX = 0. With centred
scores, ΔX = 0 is the average patient's composition change, not "no change", so C5(c) did not adjust the mean (result
195, invalid).
- *Fix.* Loadings come from the centred and scaled Δsignatures as before. Scores are projections of the **uncentred**,
  scaled Δsignatures, so ΔX = 0 means no change in any signature.
- *Unaffected.* C3, because correlations are invariant to centring.
- *Added diagnostic (label X, post hoc).* For every C5 model: the SE ratio, and the number of patients with ΔX above
  and below 0 for each covariate. This reports how far the intercept extrapolates beyond the observed covariate range.
