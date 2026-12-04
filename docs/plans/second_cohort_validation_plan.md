# Analysis plan: second independent LUAD validation in GSE140343 (D-061, 2026-11-23)

**Status.** This plan was written and committed on 2026-11-23, **before any GSE140343 sequence data were downloaded**,
so no editing value from the cohort has been seen. It is **not a preregistration**. Its author knows every earlier result:
- discovery in GSE40419;
- 196/318 replicated in GSE87340;
- the D-057 robustness, adjustment and composition results;
- the D-058 single-cell results;
- the D-059 TF screen.

The test set, the procedure and the decision rule below were all fixed before this cohort was seen. They were defined
earlier (D-051/D-056 procedure "P"; D-057 R7 proposal, `docs/manuscript/luad_robustness_2026-11-20/analysis/second_cohort_proposal_GSE140343.md`)
and are applied here **without retuning**. In the manuscript this analysis is described as a post hoc (after D-056)
but outcome-blind external validation, never as prospectively preregistered.

**Authorisation.** The PI's instruction of 2026-11-23 asks for GSE140343 to be processed if resources allow. This
replaces the earlier "needs PI approval" stops (D-057 R7; D-059 plan T3). The feasibility check, run 2026-11-23 on the compute node,
found:
- *Disk:* 2.8 TB free.
- *Compute:* Slurm analysis partition idle.
- *Network:* no other transfer active. The download runs under the standing `~/.curlrc` per-process cap: 7 streams of
  about 1.5 MB/s each, roughly 10.7 MB/s in total, below the environment-wide operating target of about 12.5 MB/s.
  The cap is not raised.
- *Cost:* there is no monetary cost.

## 1. Cohort (verified from GEO and ENA before download)
| Item | Value | Source |
|---|---|---|
| Series | GSE140343 / PRJNA589320; Xu et al., *Cell* 2020 (PMID 32649877); Shanghai Institute of Materia Medica, China | GEO series record |
| Samples | 51 LUAD tumours, 49 adjacent non-cancerous lung tissues, 1 run each (100 runs) | GEO GSM records, ENA filereport (`ena_runs.tsv`, `gsm_table.tsv`) |
| Pairing | 49 pairs by sample number (`RNA-seq_LADC<n>` ↔ `RNA-seq_normal<n>`); age identical within all 49 pairs; tumours 43 and 58 have no normal | `gse140343_sample_verification.tsv` |
| Library | poly-A selection, NEBNext Ultra (non-directional), paired 2 × 150, HiSeq X Ten | GSM extract protocol, ENA |
| Depth | 32.5–73.3 M read pairs (median 35.5 M); tumours median 35.0 M, normals 41.1 M | ENA |
| Size | 603.4 GB FASTQ (gz); NCBI ODP `.sra` about 4.7 GB per run | ENA, NCBI SDL |
| Treatment status | **Not verified.** GEO says only "clinical LUAD tissue" from surgery; the full text (Cell) could not be read from this host | — |
| Independence | Different country, institution and submitter from GSE40419 (Seoul) and GSE87340 (Mayo); no overlap expected. Not genotype-verified | inference |
| **Technical confound** | All 51 tumours were submitted in Nov 2019 (SRR104…, GSM4159498–548); all 49 normals were added later (SRR113…, GSM4423295–344). Tissue status and submission batch are **completely confounded**; sequencing-batch information is not given | GEO, ENA |

The confound cannot be removed by any analysis. The cohort can still show whether the frozen decrease set moves in
the frozen direction, but a batch effect that lowers editing at these sites cannot be excluded. Checks T1–T4 (§5) test
for its expected signatures, and the result is reported with this caveat whatever it is.

## 2. Processing (frozen pipeline; no change)
- **Per sample.** SA1 `src/sa1/main.nf` at the committed version used for GSE87340 (last change to `src/sa1` is 6d2b115,
  Gate 3b QC PASS; `config/editing_params.json` and `config/qc_gates.tsv` unchanged).
  - One-pass STAR (`TWOPASS=None`, as in the Gate 3b validation; D-023).
  - Strand inference, REDItools3 discovery and JACUSA2 (both used only for the QC spectrum), and AEI.
  - Acquisition: `src/pipeline/acquire_batch.sh` (dataset-acquisition odp-fetch, MD5-verified), FASTQ deleted after a
    sample's outputs exist.
  - Driver: `src/pipeline/gse140343_chain.sh` (copy of `gate3b_chain.sh`, new sheet and output directory only).
- **Cohort.**
  - Quantify with mpileup **at the discovery union only** (`intermediate/discovery_cohort/candidates/hc_ag_sites.bed`);
    there is no site discovery in the new cohort.
  - `build_matrix.py`; library QC with `qc_report.py` and `gate_verdict.py` (same gates; exclusions listed with reasons);
    `src/discovery/build_expression.py` for the covariates (AEI_pct, ADAR_log2cpm, ADARB1_log2cpm, log10_pairs).
  - Outputs go to `${EDITING_DATA_ROOT}/intermediate/gse140343_persample{,_cohort}/` and
    `processed/gse140343/expression/`.
  - Nothing in the discovery or GSE87340 directories is modified.

## 3. Frozen objects
- **Candidate family.** The 1,058 LUAD cancer-level candidates of `results/adjustment_reassessment/r01_C2_site_cancer.tsv`
  (sha256 b0597bb0…c634): 591 decreases and 467 increases, with discovery-defined directions.
- **Site universe rule** (sa3_networks v0.4, applied within GSE140343). A site is eligible if, within tumours and within
  normals separately, it is:
  - measurable (≥20 reads) in ≥10 non-excluded libraries; and
  - edited (level ≥0.01) in ≥10 measurable libraries.

  The universe is the intersection of the two groups. All non-excluded libraries of a group count, including the two
  unpaired tumours.
- **Primary outcome** (procedure P, `fu_lib.replication_table`):
  - per-site one-sided t-test of the within-patient Δlogit in the discovery direction;
  - testable means ≥10 pairs with ≥20 reads in both samples;
  - BH over all testable candidates (increases and decreases);
  - replicated = class `fdr`/`strong` (q < 0.05).
- **Logit, thresholds and seed.** `fu_lib.logit`; `MIN_READS` 20 and `N_MIN` 10. New resampling uses seed 20261123.
- **Gate (V0).** Before GSE140343 is analysed, the new implementation must reproduce GSE87340 **exactly** from library
  data: 196 replicated of 318 testable decreases, and the per-site effects of `per_cancer_effects_validation.tsv.gz`. If
  it does not, the GSE140343 analysis stops until the difference is explained.

## 4. Primary analysis (V1, label P)
GSE140343 alone. Report:
- the testable denominator of the 591 decreases (and untestable by reason);
- replicated decreases (count, fraction of testable, exact binomial CI, flagged as treating sites as independent);
- sites in the frozen direction among the testable;
- the median effect (Δlogit) and its ratio to the discovery effect;
- the same quantities for the 467 increases;
- per-site results in a supplementary table.

**Pre-stated reading** (unchanged from the D-057 R7 proposal):

| Reading | Criterion |
|---|---|
| Supports generalisation | Replicated ≥50% of testable decreases **and** the patient-bootstrap 95% interval of that fraction excludes 25% |
| Indicates cohort dependence | Replicated <25% of testable decreases |
| Partial | Anything in between |

Every reading carries the §1 batch caveat.

## 5. Pre-specified secondary and sensitivity analyses (label S unless stated)
| ID | Question | Method |
|---|---|---|
| V2 | Uncertainty | Patient bootstrap, 2,000 resamples of pairs. The whole procedure (testability, t-tests, BH over the family) is recomputed each time. Report the interval for the replicated count and fraction, and for direction agreement |
| V3 | Patient dependence | Leave-one-patient-out (49 runs): replicated decreases, minimum to maximum |
| V4 | Per-patient breadth | Fraction of testable decrease sites lower in tumour per patient (`fu_lib.patient_direction_summary`, ≥20 reads); patients >0.5; one-sided sign test across patients |
| V5 | Activity adjustment | PD1 (ΔAEI + ΔADAR1 + Δdepth) and M1 (pooled residual), frozen per-model universes. Effect-size retention (median adjusted/unadjusted effect) is reported **separately** from significance retention (replicated count) |
| V6 | Concordance | Spearman between GSE140343 effects and discovery effects, and GSE87340 effects, over sites testable in both; slope through the origin |
| V7 | Two-cohort pooled validation | GSE87340 + GSE140343, procedure P (fixed-effect inverse-variance Wald, k = 2; one-cohort t for k = 1), BH over the family. Replicated count, and sites replicated in both cohorts individually. Supplementary |
| T1 | Batch / global shift | Δlogit distribution at the decrease sites against all other testable union sites (non-candidate background: same universe rule, ≥10 pairs), and against the 467 increases. A global batch effect would shift background and increases as well. Report the median Δ of each set and the decrease-vs-background Mann–Whitney test |
| T2 | Library technical differences | Paired T − N differences in usable pairs, duplication, AEI SNR and measurable-site count (Wilcoxon, BH over the 4). Spearman of patient mean Δlogit at decrease sites with Δlog10 depth and Δmeasurable sites (as D-057 R6) |
| T3 | Coverage threshold | Replicated decreases at ≥30 reads (same rule otherwise) |
| T4 | Flagged sites | Replicated decreases excluding the 137 mapping-ambiguous or technically flagged candidates (`qlib.FLAG`) |
| T5 | Pairing check | Report only: within-pair vs between-pair correlation at the D-044 genotype-dependent sites (COA7, PRPF4, RSPH3, NEAT1) where measurable. A pair with a lower within-pair correlation than the median between-pair correlation is flagged. The primary analysis keeps GEO pairing; a sensitivity without flagged pairs is reported if any are flagged |
| C1 | ADARB1 and composition (X, exploratory) | Paired Δ of ADARB1 log2CPM and of the D-057 marker signatures (endothelial, capillary endothelial, AT1, AT2, fibroblast and so on; `q03_composition_adar.SIG`). Count of patients with lower ADARB1/endothelial/AT1 in tumour. PD models (a) ΔADARB1, (b) Δendothelial + ΔAT1 + ΔAT2, (c) composition PC1 + PC2, (e) primary + ΔADARB1 as in D-057 C5. VIF of ΔADARB1 against the signatures. **Expression-only evidence, kept separate from measured editing; it cannot separate the explanations** |

**Multiplicity.**
- The primary family is the 1,058 candidates (BH).
- T2 uses BH over its 4 tests.
- Exploratory C1 is reported descriptively, with nominal intervals only.

**What this analysis will not settle.** ADARB1/ADAR2 causality; within-cell-type change versus composition; LUAD
specificity.

## 6. Records
- **Run ledger:** `provenance/run_ledger.tsv`. Every run is appended with its start and
  finish times, script, status, result and any deviation.
- **Code:** `revision_analyses/second_cohort_validation/`. **Outputs:** `results/second_cohort_validation/`.
- **Deviations** from this plan are recorded as dated amendments in this directory, committed before the affected output
  is computed, or labelled post hoc if they are not.
- If acquisition or processing cannot finish, a partial cohort is **not** analysed as validation. The bottleneck is
  documented, and the D-057 R3 power curve (12 pairs would give well under half the full count) is cited.
