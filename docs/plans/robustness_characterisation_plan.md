# D-062 analysis plan: novelty assessment and final scientific refinement

**Date:** 2026-11-26.
- **Status:** written and committed before any new D-062 statistic was computed. It was written with full knowledge of every result up to D-061, so it is **not a preregistration**.
- **Baseline:** D-061 is frozen. No discovery, candidate, eligibility, testability, replication or FDR rule changes. Every manuscript version, including rev1123, stays unchanged.
- **Amendments** are appended to `amendments.md` with a timestamp, before the affected output is examined.

## 0. Audit of existing work (done before this plan)

| Request (D-062 prompt) | Already done | Where | D-062 action |
|---|---|---|---|
| Coordinate-level comparison with published LUAD sites | Sharpnack 2018 Table S3 (L1) against the 591 decreases and the 196 GSE87340-replicated sites; gates passed (6,048/6,048 reference bases; COPA and COG3 controls) | D-056, `results/luad_prior_site_comparison/prior_sites/` | Re-tabulate for the 172 and 420 sets from the existing lifted table (no re-lift). Add new lists only if the literature search finds usable ones (§2.3) |
| Novelty comparison (editorial) | Five prior studies credited | D-055, `docs/manuscript/novelty_2026-11-20/editorial/novelty_comparison.md` | Systematic extension (Workstream A) |
| Site annotation (gene, region, VEP, recoding, repeat, REDIportal, dbSNP, HEK293 ADAR1-KO class, flags) | For all 1,058 candidates | `results/adjustment_reassessment/candidate_assessment_C2_cancer_specific.tsv.gz` | Reuse; summarise for the 172 and 420 against a defined background |
| ADAR2 perturbation | A549 siADAR2 inert; PASMC 5 sites; HUVEC uninformative (A2 criteria failed) | D-052, D-061, `results/adar2_perturbation_binding/x03_*`, `x08_*` | Reuse per site; the HUVEC verdict is not reinterpreted |
| ADAR2 binding (CU-CLIP) and ADAR1 binding (iCLIP, CITS) | Set-level enrichment | D-052 x02/x04, D-053 y04/y05 | Reuse per site for classification |
| ADAR1 dependence | HEK293 ADAR1 KO class per site; p110/p150 overexpression lists (GSE188937) | r05_assemble, D-053 | Reuse |
| ADAR2 vs ADAR1 overexpression (Gabay 2022) | 4/4 CDS sites (C8) | D-057 q04 | Reuse |
| Cross-tissue ADARB1 tracking (GTEx, Tan 2017) | Decreases ρ 0.68 vs background 0.17 | D-057 C7, `q04_C7_gtex_sites.tsv.gz` | Reuse per site as **indirect** evidence |
| Single-cell context | Cell-type editing differences, within-type rule not met | D-058 | Reuse in interpretation only |
| GSE140343 technical checks | T1 background shift, T2 library metrics, T3 ≥30 reads, T4 unflagged, T5 pairing, LOPO, bootstrap | D-061 v01 | Reuse. New analyses only for the gaps listed in §3 |
| Functional / GO enrichment | **Not done** in any milestone (the code search found only binding and set tests) | none | New (§4.3) |
| Targeted panel | 15 sites plus controls | D-061 v03 | Review; not changed without a recorded reason |

## 1. Frozen set definitions (verified from code before this plan)

- **D591:** rows of `results/adjustment_reassessment/r01_C2_site_cancer.tsv` with cancer = LUAD and effect < 0 (`vlib.DEC`).
- **R420 (pooled):** decreases with `replicated = True` in `fu.replication_table(CAND, {GSE87340, GSE140343}, "P")`.
  - Method: fixed-effect inverse-variance Wald z when both cohorts are testable, otherwise the single cohort's t test.
  - Multiplicity: BH over all testable members of the 1,058.
  - Rule: FDR < 0.05 in the discovery direction.
  - Source: `V7_two_cohort_site_results.tsv.gz`.
- **R172 (both):** decreases replicated in GSE87340 alone (its own BH over 1,058) **and** in GSE140343 alone. Computed in v01 as `rep87 & repn`.
  - The site list is recovered from `V1_site_results.tsv.gz` (GSE140343) and the D-057 GSE87340 table (`fu.table_stats` M0 → `rep`).
  - Gate: the count must equal 172 exactly, otherwise D-062 stops.
- **Background (BG):** the LUAD-eligible discovery universe, minus the 1,058 candidates. Source: `r01_per_cancer_tests.tsv.gz`, cancer = LUAD, as in D-056/D-057.
  - For comparisons that need validation coverage, use the **testable background**: sites in the GSE140343 cohort universe that are not candidates (`T1_background_effects.tsv.gz`).

## 2. Workstream A: literature and novelty

1. **Search.** PubMed, Europe PMC and publisher pages. Queries are logged, along with screening and the source level of each extracted field. References are verified by PMID or DOI. Nothing is inferred from titles.
2. **Dataset-overlap check.**
   - For each prior study, record whether it uses TCGA LUAD (our discovery), GSE87340 or GSE140343.
   - Agreement from a study that reuses the same patients is labelled **non-independent**.
   - Sharpnack 2018 used TCGA LUAD, so its agreement with our discovery direction is non-independent by construction. This label applies to the D-056 result.
3. **Site-level overlap (new lists).**
   - Applies to any downloaded site-level table: tumour–normal differential lists, or human ADAR1/ADAR2-dependence lists.
   - Use the D-056 harmonisation rules unchanged (`prior_site_comparison_specification.md` §4):
     - lift hg19 to GRCh38;
     - reference-base gate of ≥95%;
     - positive controls where available;
     - exact chromosome, position and strand match;
     - list-specific significance as defined by its authors.
   - A list that fails its gate is reported and **not interpreted**.
4. **Categories reported per site** (descriptive; no new multiplicity family):
   - (a) catalogued in REDIportal v3;
   - (b) reported as tumour–normal differential in any cancer;
   - (c) reported as decreased in LUAD;
   - (d) replicated here in two independent cohorts.

   Category (d) is the only new claim this study can make. Absence from (a)–(c) is never called novel.
5. **Outputs:**
   - literature matrix;
   - verified bibliography;
   - site overlap table;
   - ranked novelty assessment;
   - defensible and unsupported novelty statements.

## 3. Workstream B: GSE140343 technical robustness

**B1 (records).**
- Sources: GEO series and sample records, the SRA run table and the original publication (Xu et al. 2020, Cell, PMID 32649877).
- Report what is documented and what is not. The prompt's distinction applies: submission date ≠ sequencing batch.

**B2 (existing covariates).**
- Tumour − normal paired differences, by Wilcoxon signed-rank with BH within B2:
  - input pairs, usable pairs, unique-mapping %, multi-mapping %, mismatch rate, duplicate fraction;
  - antisense fraction (strand behaviour);
  - AEI and its signal-to-noise ratio;
  - measurable sites;
  - median coverage at testable decreases.
- RNA-quality proxies from the existing STAR `ReadsPerGene` files:
  - fraction of reads with no feature (intronic/intergenic; nuclear or pre-mRNA proxy);
  - mitochondrial-gene fraction.
- Insert size: median TLEN of the first 2,000,000 properly paired primary alignments per BAM (pysam). This is read-only, on the compute node where the BAMs are, as one small Slurm job.
- No BAM is moved, copied or rewritten.

**B3 (targeted sensitivity analyses).** These use the existing editing matrices and the frozen procedure P. Each reports testable n, replicated n and fraction, same-direction n, and median Δlogit.
- **B3a, coverage-matched.** At each site and pair, thin the higher-coverage library's reads binomially to the lower coverage, without replacement (hypergeometric on edited/total). Seed 20261126; 20 replicate thinnings; report the median and range. The ≥20-read rule is then applied to the thinned counts.
- **B3b, consistently measurable sites.** Restrict to testable decreases measurable (≥20 reads in both samples) in ≥80% of pairs (≥40 of 49). The BH family is restricted accordingly.
- **B3c, stricter read support.** ≥50 reads (T3 ≥30 already done).
- **B3d, flagged sites.** T4 is reused, not recomputed.
- **B3e, duplicate fraction.**
  - (i) Patient-level Spearman correlation of the mean Δlogit at testable decreases with Δduplicate fraction, Δunique-mapping %, Δmismatch rate, Δno-feature fraction, Δmito fraction, Δinsert size, Δlog10 depth and Δmeasurable sites, with BH within B3e.
  - (ii) Replication restricted to the half of the pairs with the smallest |Δduplicate fraction| (25 pairs), with its own BH. It is compared with 2,000 random 25-pair subsets; report the percentile.
  - (iii) Replication excluding the four patients whose normal library failed Q03.
- **B3f, matched background.**
  - Matching: each testable decrease is matched, without replacement, to up to 5 testable background sites with the same repeat class (Alu vs non-Alu) and region class (CDS / UTR3 / intron / other), in the same normal-sample editing-level decile and the same median-coverage decile.
  - Primary statistic: per patient, mean Δlogit at decreases minus mean Δlogit at the matched background. Wilcoxon signed-rank across patients, plus the count of patients below zero.
  - Secondary: the site-level difference in median Δlogit, with a patient-bootstrap 95% CI (B = 2,000).
  - Repeated for the background matched to R420 and to R172.
- **B3g, influence.** LOPO is reused (V3). New: leave-two-out over all 1,176 patient pairs: minimum and median replicated count.
- **B3h, three-cohort concordance.** For decreases testable in all three cohorts: sign agreement in all three, pairwise Spearman ρ of effects, and the fraction of R420 with a negative effect in each cohort.
- **B3i, bias-strength sensitivity (sensitivity analysis, not evidence).**
  - Add a uniform site-selective shift b (Δlogit units, towards zero) to every testable decrease's GSE140343 effect, keeping its SE, and recompute P and BH.
  - Report b50, b25 and b0 (the smallest b at which the fraction replicated falls below 0.50, below 0.25 and to 0).
  - Report them alongside the matched-background median shift from B3f and the T1 background shift.
  - Repeat with a shift proportional to the site's normal level.

**Reading (fixed).**
- A technical explanation is **weakened** when, under the relevant sensitivity:
  - the fraction replicated stays ≥ 0.50;
  - the same-direction fraction stays ≥ 0.90;
  - (B3f) ≥ 80% of patients show decreases below the matched background.
- It **remains plausible** when any of these fails.
- A site-selective artefact perfectly confounded with tissue is **not resolvable computationally** and is reported as such whatever the results.

## 4. Workstream C: biological characterisation of R172 and R420

- **C1 (annotation).**
  - Region, repeat class, recoding and amino-acid change, REDIportal status, normal-level and effect distributions, and three-cohort concordance.
  - Compared with the 591 and with the testable background: Fisher tests for each category, BH within C1.
  - Gene and transcript identity from the existing VEP annotation (GENCODE v50, GRCh38).
  - Sites whose gene or strand assignment is ambiguous are listed and not interpreted.
  - Conservation: not computed. No conservation track is on disk; downloading phyloP for a descriptive column is not justified.
- **C2 (ADAR substrate evidence).** Each site is classified from existing resources only:
  - **ADAR2-experimental:** a significant decrease after ADAR2 knockdown in PASMC (D-052 x03 primary, FDR < 0.10), or higher editing under ADAR2 than ADAR1 overexpression (Gabay C8).
    - PASMC caveat: its siADAR2 positive control was weak (1 transcriptome-wide decrease at FDR < 0.10, x08). Any PASMC-only assignment is therefore labelled "weak".
  - **ADAR1-experimental:** lost in HEK293 ADAR1 KO (`hek_ko_class == ADAR1_dependent`), or significant in the GSE188937 p110/p150 lists.
  - **Both:** both of the above.
  - **Binding only:** an ADAR2 CU-CLIP cluster or ADAR1 iCLIP within 50 nt, with no perturbation evidence.
  - **Indirect only:** GTEx ADARB1 ρ ≥ 0.5 (Tan 2017 / C7).
  - **Unknown.**
  - Not admitted as evidence:
    - A549 knockdown, which is inert at ADAR2 (D-052) and is listed only as "inert";
    - HUVEC, which was uninformative (A2) and is not used.
  - Test: fractions of R172 and R420 against the testable background, by Fisher test with BH within C2, descriptive. Enzyme specificity is never inferred from ADARB1 correlation alone.
- **C3 (functional enrichment).**
  - Gene level. Universe: genes hosting ≥1 site in the GSE140343 testable universe (candidates plus testable background). A gene is positive if it hosts ≥1 R420 site; the primary set is R420 and R172 is secondary.
  - Annotation: GO biological process and molecular function (GOA human GAF and go-basic.obo, downloaded; small) with true-path propagation; terms with 10–500 universe genes.
  - Primary test: a matched-permutation test controlling for site-level biases.
    - 10,000 draws of a site set the same size as R420 from the testable universe, stratified by the bins used in B3f (repeat × region × normal-level decile × coverage decile).
    - Each draw is mapped to genes, which preserves the per-gene site-count structure (a gene with many sites is drawn more often).
    - Empirical P is one-sided enrichment, (k + 1)/(10,000 + 1); BH within each ontology.
  - Secondary: Fisher test at gene level (descriptive; shows the inflation without matching).
  - Cell-type context: are R420 host genes over-represented among endothelial-, AT1-, AT2- and fibroblast-enriched genes? Marker lists are those already used in D-057 and D-058, under the same permutation. Descriptive.
  - Negative results are reported. No narrative is built on terms with BH ≥ 0.05.
- **C4 (prioritised candidates).**
  - Eligibility:
    - in R172;
    - not flagged (T4/qlib);
    - not a common dbSNP site;
    - median coverage ≥ 30 in both validation cohorts.
  - Score: the mean of percentile ranks of:
    - (i) the median |Δlogit| across the three cohorts;
    - (ii) the minimum, across the validation cohorts, of the fraction of pairs lower in tumour;
    - (iii) the median normal-sample level (dynamic range);
    - (iv) the minimum median coverage (assay feasibility).
  - Annotated after scoring, without changing the score: recoding consequence, ADAR evidence class (C2), REDIportal and lung-cell-type context.
  - Top 20 reported. Each of the 15 D-061 panel sites is reported with its D-062 rank. The panel is changed only with a recorded reason (no change is planned).

## 5. Integration
- Updated evidence-and-gap matrix.
- Structured manuscript-change proposal (no rewrite).
- Figure and table recommendations (main, supplementary or internal).
- Journal-readiness assessment for Communications Biology and BMC Genomics, with no acceptance probabilities.
- Verified reference inventory.
- QA and reproducibility report.
- AI-use record addendum for D-061 and D-062. The original record is preserved.

## 6. Execution and resources
- **Where things run:** everything runs on the compute node, where the GSE140343 matrices and BAMs are (246 GB; not moved).
  - B2 insert size and the matrix-based B3/C jobs run as Slurm jobs (`--constraint=analysis_data`), at most 8 CPUs each and ≤ 1 concurrent BAM-reading job.
  - These are read-heavy and write little, within EXECUTION_POLICY §4e.
- **Downloads:** literature, GO annotation (small) and small supplementary tables only. No RNA-seq download.
- **Stop rule:** stop when §2–§5 are delivered. No new endpoints are added after outputs are seen except by recorded amendment.

## 7. Locations
- Code: `revision_analyses/robustness_characterisation/`.
- Results: `results/robustness_characterisation/`.
- Reports: `docs/novelty_d062_2026-11-26/`.
- External files: `${EDITING_DATA_ROOT}/external/{prior_sites_2026-11-26,go_2026-11-26}/` with sha256.
