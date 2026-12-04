# D-059 analysis plan: final integration, ADAR regulator screen and submission readiness (2026-11-22)

Written 2026-11-22 16:35 KST, before any transcription-factor (TF) or regulator–editing outcome was computed. To be
committed before the first TF script runs. This is a dated analysis plan, not a preregistration. Amendments are appended
below with times and reasons; nothing above the amendment line is edited after the commit.

**Basis.** D-058 (`../luad_singlecell_2026-11-20/`) is the candidate review version; D-057 and earlier packages, and the
master (`the manuscript master, not included`), are read-only. Nothing here is promoted without PI approval.

**Directories (kept flat).** Documents `docs/manuscript/final_2026-11-22/`; code `revision_analyses/adar_regulator_screen/`; results
`results/adar_regulator_screen/`; small external downloads `data/external/tf_regulation_2026-11-22/` (sha256 in
`data/external/DOWNLOAD_LOG.tsv`). Every step is a row in `run_ledger.tsv` (including failures and stops).

## Phase 1: consolidation (documents; no new statistics)

1.1 Version audit of the master and D-050–D-058: which numbers each carries, which are superseded.
1.2 **D-040 LOCO correction register.** The D-040 audit summed the −1 "not covered" sentinel into the
leave-one-chromosome-out (LOCO) Alu index (found in D-057, amendment A3). Corrected values come from the existing
D-057 rerun (`results/luad_robustness/q09b_d040_original_vs_fixed.tsv`); no new computation. The register
lists every place each version carries an uncorrected value (master main text "84 sites"; master Fig. S7B PD6
147/39; Table S11 rows M6, M7, PD6; Fig. 3C source-data rows; the same figure and table in D-050–D-056) with original and
corrected value. Original files are not edited. The candidate revision carries the corrected values.
1.3 D-057/D-058 reconciliation: the D-058 candidate already contains D-057; record which interpretations are
confirmed, exploratory, or awaiting PI approval.
1.4 Claim evidence matrix for every major manuscript claim, with evidence class kept separate: activity adjustment
(statistical), measured gene expression, direct editing measurement, binding, perturbation. Expression of ADAR or ADARB1
is never described as enzymatic activity.

## Phase 2: TF screen for ADAR (ADAR1), ADARB1 (ADAR2) and ADARB2 (ADAR3)

### Data and roles (fixed now)

| Role | Data | Unit of analysis |
|---|---|---|
| Discovery | TCGA-LUAD STAR counts (Xena GDC), primary tumours (one aliquot per patient, `-01A`), ABSOLUTE purity | patient |
| Discovery, tumour vs normal direction | TCGA-LUAD tumour–normal pairs (`-11A` with matching `-01A`) | patient pair |
| Validation V1 | GSE40419 (study discovery editing cohort; expression only here) | patient / pair |
| Validation V2 | GSE87340 (study validation editing cohort; expression only here) | patient / pair |
| Cell-type validation V3 | GSE308103 per-sample, per-cell-type pseudobulk (23 Normal–LUAD pairs) | sample within cell type |
| Cell-type validation V4 | GSE131907 per-sample pseudobulk (10 pairs; ADARB1 sparse) | sample within cell type |
| Cell-type editing link | Maynard Smart-seq2 Tier 1 (3 patients), per-cell-type pseudobulk gene counts and site counts from D-058 | cell-type group |

Discovery uses no editing data and no study cohort, so TF selection cannot be circular with the editing outcomes of
Phase 3.

### Universe and expression

- TFs: Lambert et al. 2018 human TF list ("Is TF? = Yes"), protein-coding, expressed in TCGA-LUAD tumours (CPM ≥ 1 in
  ≥ 20% of tumours). Targets ADAR, ADARB1, ADARB2; a target is screened only if CPM ≥ 1 in ≥ 20% of tumours (otherwise
  reported as not informative).
- Expression: counts recovered from Xena log2(count+1); log2(CPM+1) on protein-coding library size.
- Composition: the 11 marker-mean signatures of D-057 (`q03_composition_adar.py`: endothelial, capillary endothelial,
  AT1, AT2, fibroblast, smooth muscle/pericyte, macrophage, lymphocyte, lymphatic, ciliated/club, proliferation),
  z-scored within cohort. A TF that is itself a signature marker keeps that signature in the model (no exception).

### Discovery model (D1, primary)

For each target g and TF t in TCGA-LUAD tumours: OLS of z(log2CPM g) on z(log2CPM t) + purity + 11 composition scores +
log10 library size + sex + age, complete cases, HC3 standard errors. Statistic: standardised coefficient β_t and P.
BH FDR within target over all TFs. **Discovery candidate:** FDR < 0.05 and |β_t| ≥ 0.10.
- D1-s1 (sensitivity): rank-based partial Spearman with the same covariates.
- D1-s2 (sensitivity): without composition scores (purity only), to show how much composition drives the association.
- D2 (direction): TCGA tumour–normal pairs, paired log2 fold change of each TF (Wilcoxon signed rank, BH).

### Validation (V1, V2)

Tumour-level model as D1 without purity, age and sex (not available uniformly): target ~ TF + 11 composition scores +
log10 library size. Paired-change model: ΔTarget ~ ΔTF + uncentred composition PC1–2 of Δsignatures (D-057 A4 rule).
Fixed-effect meta-analysis of the V1 and V2 tumour-level standardised coefficients. **Replicated:** BH q < 0.05 (over
discovery candidates for that target) for the meta-analysis, and the same sign as discovery in both cohorts.

### Cell-type validation (V3, V4)

For each cell type with ≥ 20 nuclei in ≥ 80% of samples: log2(CPM+1) of the pseudobulk; partial Spearman of target and TF
across samples given tumour status and log library size; and Spearman of paired Δ (tumour − normal). Sparse-detection
rule: the target needs ≥ 10 counts in ≥ 80% of samples of that cell type; the test is repeated after excluding samples
below 10 counts. A cell type **supports** a candidate if the partial correlation has the discovery sign and P < 0.05.
BH within cell type over candidates is reported.

### Regulatory evidence (independent of expression)

- R1 database: TF→target edge in CollecTRI (OmniPath) or TRRUST v2.
- R2 ChIP-seq: an ENCODE TF ChIP-seq cluster (UCSC `encRegTfbsClustered`, hg38) for t overlapping a promoter window of
  g (−1,000/+500 bp around any GENCODE v50 TSS of a protein-coding transcript of g). Context reported: the fraction of
  all protein-coding promoters bound by t (a ubiquitously bound TF counts, but is flagged).
- R3 motif: a JASPAR 2024 CORE vertebrate non-redundant motif for t with a log-odds match at P < 1e-4 (per-position
  background from the window's base composition) in a promoter window of g. Motif alone is weak evidence.
- R4 regulon activity: univariate linear-model (ULM) activity of t from its CollecTRI targets with **ADAR, ADARB1 and
  ADARB2 removed from every regulon**, ≥ 10 expressed targets; association of activity with g under the D1 model.

### Ranking (fixed now)

- **Tier 1, supported:** discovery candidate + bulk replication + R4 concordant (P < 0.05, same sign) + at least one of
  R1/R2.
- **Tier 2, reproducible association:** discovery candidate + bulk replication, but not Tier 1.
- **Tier 3, exploratory:** discovery candidate without replication, or regulatory evidence without expression support.
- Within tier: number of evidence types (R1–R4, V3/V4 cell-type support), then cell-type consistency, then |β_t|. Nominal
  P values do not rank.
- **Interferon set for ADAR (biologically motivated, not presumed positive):** IRF1, IRF2, IRF3, IRF7, IRF9, STAT1,
  STAT2 are reported in full whatever their tier.
- ADARB1 is screened without a prior candidate list.

## Phase 3: regulators and editing

Applied to Tier 1–2 candidates (at most 10 per target, by rank) plus the interferon set. ADAR and ADARB1 candidates are
evaluated separately.

| Link | Outcome | Data | Note |
|---|---|---|---|
| L1 | global editing (AEI) | TCGA-LUAD REDIportal AEI (tumours); study AEI in V1, V2 | model as D1 / V; association with and without the target gene as covariate (descriptive, not mediation) |
| L2 | ADAR1-associated editing | per-sample editing index over the 1,203 replicated pan-cancer increases (D-053 S1) in LUAD, V1 and V2 | ΣG/Σ(A+G), ≥ 20 reads |
| L3 | LUAD decreases | per-pair change of the editing index over the 196 replicated decreases | **V2 (GSE87340) is the only out-of-sample test**; V1 is in-sample and labelled so |
| L4 | frozen ADARB1-associated set | the 591 decrease sites with GTEx ρ(ADARB1) ≥ 0.5 in D-057 C7 (all mapped tissues), frozen now; index change as L3 | GTEx-defined, independent of LUAD outcomes |
| L5 | within type vs composition | Maynard: TF expression vs decrease-site editing across cell-type groups (exploratory, 3 patients); GSE308103: within-type ΔTF vs ΔADARB1 | no editing in GSE308103 |

No mediation or causal claim is made. A candidate without bulk replication stays exploratory whatever Phase 3 shows.

## Phase 4: targeted analyses (stop/go)

| Item | Decision now | Reason |
|---|---|---|
| T1 numerical consistency across D-057/D-058 estimators and the candidate text | go | needed for submission |
| T2 GEO recheck for an open LUAD tumour–normal bulk cohort ≤ 100 GB not yet used | go, bounded to metadata (≤ 1 h) | only a second cohort can change the replication claim; download only if ≤ 100 GB, and recorded first |
| T3 GSE140343 (≈603 GB) | **stop** | needs separate PI approval |
| T4 new composition or deconvolution analyses | stop | D-057/D-058 already showed non-identifiability in bulk; no new data |
| T5 Maynard Tier 2 | stop | B9 in D-058; tumour-only cells cannot test within-patient change |

## Phase 5–7: manuscript, readiness, release

- Candidate manuscript built from the D-058 builder on the canonical template
  (`the author's manuscript template, not included`), with the D-040 correction,
  the TF findings placed by the rule below, and a full number audit and rendered-page inspection.
- **TF placement rule:** a main figure only if at least one Tier 1 candidate for ADARB1 or ADAR replicates within a
  cell type (V3) **and** connects to the out-of-sample editing link (L3 or L4, P < 0.05). Otherwise Supplementary (Tier
  1–2 present) or a Methods/Discussion sentence (none).
- Readiness checklist (statistics, numbering, references, Zotero, AI-use provenance, data/code availability, authorship,
  funding, ethics, originality, competing interests, reproducibility), journal suitability note (RNA Biology, BMC
  Genomics, others), local release candidate (no push, no DOI).
</content>
</invoke>

---

## Amendments (appended after the commit; text above is unchanged)

**Clock note.** The header says "16:35 KST"; the plan commit is 2807315 at 16:34:13 KST. The header time was typed by hand
before the commit and is approximate.

**C1 (2026-11-22 16:50 KST; post-discovery diagnostic; validation not yet run).** The first D1 run (`superseded_f01_run1/`)
flagged 846/1,308 TFs for ADAR, 755 for ADARB1 and 466 for ADARB2 at FDR < 0.05 and |β| ≥ 0.10. Without the composition
scores the counts were 843, 909 and 709, so composition explains little of it. The strongest associations were
ubiquitous chromatin and RNA-processing regulators (ASH1L, BPTF, KMT2A, SON, SPEN). This pattern indicates a shared
sample-level expression axis (library quality, RNA integrity or global transcriptional state), not specific regulation;
under the plan's rule the screen has no specificity.
- *Fix (D1).* Add the first K principal components of the tumour expression matrix (log2CPM of protein-coding genes with
  CPM ≥ 1 in ≥ 20% of tumours, each gene z-scored) as covariates. K = 10 is primary; K = 5 and K = 20 are sensitivity
  analyses. The original model (K = 0) is kept as a reported sensitivity analysis.
- *Fix (validation, applied before any validation output).* The 11 composition scores are replaced by the first three
  principal components of the 11 scores, and expression PCs are added: K = 5 in V1 (60 tumours) and K = 3 in V2
  (27 tumours), about one per ten tumours. Model: target ~ TF + 3 composition PCs + K expression PCs + log10 library
  size.
- *Cell-type validation (V3, V4)* is unchanged (pseudobulk within one cell type; partial correlation given status and
  library size), plus a sensitivity analysis with the first three expression PCs of that cell type's pseudobulk.
- *Known cost.* Expression PCs can absorb real biological programs, for example an interferon program that drives ADAR.
  The interferon set is therefore reported under both K = 0 and K = 10.
- *Diagnostic (label X, post hoc).* The number of discovery candidates for each K (0, 5, 10, 20) is reported.

**Clock note to C1.** The C1 heading says "16:50 KST", typed in error; C1 was committed as d69a6f9 at 16:39:29 KST, before
the C1 discovery rerun and before any validation output.

**C2 (2026-11-22 16:42 KST; after bulk validation, before any cell-type output).** Bulk validation replicated 31/147
ADAR candidates, 0/13 ADARB1 candidates and 0/1 ADARB2 candidate. Bulk ADARB1 variation is dominated by composition
(D-057), so an unbiased within-cell-type screen is added as exploration (label X2).
- *Discovery.* GSE308103 fibroblast and endothelial pseudobulk, the cell types where ADARB1 is expressed. For every TF
  expressed in that cell type: the partial Spearman correlation with ADARB1 across samples, given tumour status and log
  library size, and the Spearman correlation of paired Δ. BH within cell type.
- *Check.* Hits at BH < 0.05 on both statistics are checked in GSE131907 in the same cell type, if ADARB1 counts allow.
- *Status.* X2 results are exploratory. Under the plan they cannot reach Tier 1 or 2, and are reported only as
  hypotheses.
