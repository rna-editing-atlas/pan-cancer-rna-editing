# D-061 plan amendments

Each amendment is committed before the output it affects is computed, unless it is marked post hoc.

| ID | Date | Change | Reason | Before any affected outcome? |
|---|---|---|---|---|
| A0 | 2026-11-23 | Gate V0 effect/SE tolerance: 1e-5 instead of "exact" (counts, universes and *n* still must be identical) | First V0 run: every count identical (196/318 M0, 166 PD1, 189 M1; universe and *n* mismatches 0), max effect difference 1.3e-6. A float32 recomputation matched the frozen table to 2.2e-16: the frozen table was computed from float32 levels | Yes. No GSE140343 data existed |
| A1 | 2026-11-23 | T5 pairing markers: genotype-like sites selected **within each cohort**, blind to tissue labels and to all 1,058 candidates. A marker is measurable (≥20 reads) in ≥80% of paired libraries and has level ≥0.9 in 10–90% of measurable libraries. This replaces the four D-044 sites | In the GSE87340 dry run the D-044 sites gave only 2 usable markers. The new rule gave 58 markers, and the own normal was the best match for 27/27 patients | Yes. Dry run on GSE87340 only; no GSE140343 data existed |
| A2 | 2026-11-23 | New family P2 (ADAR2 perturbation measurability), §A2 below | The PI brief of 2026-11-23 asks whether existing ADARB1 perturbation data measure editing at the relevant sites with enough baseline ADARB1 and depth | Yes. No GSE60217 data downloaded or inspected beyond GEO/ENA metadata |
| A3 | 2026-11-23 | C1 model (c) uses **uncentred** composition PC scores (0 = no change), oriented to the endothelial signature. This is the corrected D-057 form (amendment A4, `q03b_c5_corrected.py`), not the invalid centred form of D-057 C5 | The GSE87340 dry run with centred scores gave 61% replicated, against the corrected D-057 value of 4 sites. A centred covariate leaves the paired-difference intercept unadjusted (known D-057 defect) | Yes. Dry run on GSE87340 only |
| A4 | 2026-11-24 | `x04_sets.py`: a contrast with no testable sites is recorded as empty (n = 0, D = NA) instead of being bootstrapped | HUVEC has no siADAR1+ADAR2 arm, so contrast A12 has no sites and the unchanged D-052 code stopped with an IndexError after computing H1. Execution fix only: no threshold, set or statistic changes, and outputs for cohorts with all arms are unaffected (the branch is never taken there) | After the x03 HUVEC outputs and the measurability counts were seen (11 informative flag-free decrease sites, below the pre-stated 30); before any x04 output was read |

## A2. ADAR2 knockdown in endothelial cells (GSE60217): measurability first, then the D-052 test unchanged

**Why this dataset.**
- Decrease-site editing is highest in endothelial cells and fibroblasts (D-058).
- GSE60217 (Stellos et al., *Nat Med* 2016) contains HUVEC poly(A) RNA-seq after ADAR1 or ADAR2 siRNA knockdown:
  - Huvec_scrambled1/2_rep1/2 (4 control libraries);
  - Huvec_Adar1kd_rep1/2;
  - Huvec_Adar2kd_rep1/2.
  - Single-end 52 nt, 32–45 M reads per library, about 13 GB in total.

**Other datasets assessed but not processed.**

| Dataset | Content | Why not processed |
|---|---|---|
| GSE309947 | HepaRG siADARB1 | Hepatic line; one of the three siADARB1 runs has no reads in ENA |
| GSE87198 | HEK293 ADAR2 overexpression | Kidney-derived line, overexpression tests capacity rather than dependence; about 70 GB |
| GSE130770 | HEK293T ADAR2-overexpressing background | Same reasons as GSE87198 |
| GSE114970 | SH-SY5Y ADAR2 overexpression | Same reasons as GSE87198 |
| GSE38233 | B-cell ADAR2 knockdown | One library |
| GSE147487 / GSE228133 | A549 / PASMC knockdowns | Already analysed in D-052 |

**Limitations stated in advance.**
- Two replicates per knockdown arm.
- 52-nt single-end reads (measurability will be lower than in GSE87340).
- Umbilical-vein endothelium is not lung.
- Rep1/rep2 batch pairing is not modelled by the D-052 cell-means model.

**Step 1: measurability.** Descriptive, reported in all cases.
- ADARB1 and ADAR log2CPM in the controls.
- Knockdown efficiency (siADAR2 vs control ADARB1 CPM; siADAR1 vs control ADAR CPM).
- Denominators 591 → in pileup → testable (both knockdown libraries and ≥2 of 4 controls measurable at ≥10 reads) →
  informative (baseline ≥0.05; baseline = mean of the three arm means, D-052 rule A3) → flag-free.
  The same denominators are given for the 196 GSE87340-replicated decreases.

**Step 2: positive control (as D-052 A6).**
- Number of universe sites with siADAR2 − control FDR <0.10 in each direction, against siADAR1.
- Levels at canonical ADAR2 substrates (FLNA, AZIN1, COG3, BLCAP, COPA).

**Step 3: primary test (D-052 H1, unchanged code).**
- D = mean Δlogit(siADAR2 − control) over informative, flag-free decrease sites, minus the stratum-weighted mean over
  informative, flag-free background B1.
- Gene-clustered bootstrap, 2,000 resamples.

**Pre-stated interpretation.**
- *Uninformative.* H1 is read as uninformative (neither for nor against ADAR2 dependence) if any of these holds:
  - siADAR2 reduces ADARB1 by less than 50%;
  - the positive control shows no excess of decreases over increases at FDR <0.10 (siADAR2);
  - fewer than 30 decrease sites are informative.
- *Consistent with ADAR2 contribution in endothelial cells.* D <0 with P <0.05 and the measurability criteria met.
- *Never.* The result is never described as ADAR2 causality in lung tissue.

**Execution.**
- D-052 per-library pipeline (`run_sample.sh`, project SA1 align/filter; one-pass vs two-pass as in D-052: two-pass
  Basic), then `x01`→`x03`→`x04` with cohort `huvec`.
- The only code change is the sample-sheet entry for the new cohort.
- Download starts only after the GSE140343 download has finished, so that the aggregate rate stays under the standing
  cap.
