# Methods and statistical assumptions (summary)

Full methods are in the accompanying manuscript. This summary states what the code implements.

## Processing
- Reads trimmed with fastp, aligned with STAR 2.7.11b to GRCh38/GENCODE v50, uniquely mapped reads (NH = 1) after
  duplicate marking. **STAR mode:** two-pass (`--twopassMode Basic`) for the first 202 discovery libraries; one-pass for
  the remaining 514 discovery and all 214 validation libraries, adopted after a pre-specified equivalence test on one
  library (high-confidence A>G site Jaccard 0.998; editing-level Pearson 0.9998).
- Discovery with REDItools3 (base quality ≥ 25, coverage ≥ 5, 5 nt read ends ignored), cross-check with JACUSA2; filters
  against common dbSNP variants (with REDIportal rescue), simple repeats, homopolymers, splice proximity and hypervariable
  immunoglobulin/HLA loci. Re-quantification of every library at a fixed union of 1,745,311 high-confidence A>G sites with
  samtools mpileup (base quality ≥ 25, mapping quality 255).
- QC gates with PASS/WARN/FAIL thresholds (`config/qc_gates.tsv`); failing libraries excluded (33 of 716 discovery, 0 of 214 validation).

## Quantities
- Editing level e = G/(A + G) reads on the transcribed strand (a per-site proportion, never a molecule count); missing
  below 20 reads, never imputed. y = logit[(e + 0.01)/1.02]. (Equation 1)
- Alu Editing Index per library over genic strand-unique Alu elements; ADAR1/ADARB1 expression as log2 CPM.

## Site-level tumour–normal analysis
- Eligibility per cancer × group: ≥ 20 reads in ≥ 10 libraries and level ≥ 0.01 in ≥ 10 of them.
- Track 1: mean within-patient difference of y per cancer; DerSimonian–Laird random-effects meta-analysis across cancers
  with I², leave-one-cancer-out and interaction tests; Benjamini–Hochberg FDR.
- Track 2, pre-specified **pooled-residual** estimator: y_si = α_s + γ_s·X_i + ε_si fitted over tumour and normal
  libraries of a cancer (X = Alu Editing Index, ADAR1 log2 CPM, log10 usable pairs, cohort); effect = mean within-patient
  difference of residuals (Equation 2). Shrinks a genuine tumour effect by about the R² of tumour status on X.
- Track 2, **paired-difference** estimator: Δy_sj = δ_s + β_s·ΔX_j + u_sj (OLS); effect = intercept δ_s (Equation 3).
- Audit (sensitivity analyses added after the frozen tests): 16 covariate specifications, leave-one-chromosome-out
  editing index, spike-in recovery (δ = 0.2, 0.3, 0.5 logit at 2,000 null-like sites), 100 sign-flip null replicates,
  collinearity, and a genotype screen (within-patient tumour–normal correlation r ≥ 0.9).

## Networks and rewiring
- Editing and expression residualised within cancer × group on X; cis edges (host gene or TSS ±500 kb; Pearson of
  residuals, FDR < 0.05), trans edges (FDR < 0.01 with |r| ≥ 0.2) and co-editing edges (sites in ≥ 80% of samples;
  Spearman of residuals, FDR < 0.05 with |ρ| ≥ 0.3); t-tests with n − q − 1 df.
- Rewiring on an outcome-independent universe: Δ_e = atanh(r_T) − atanh(r_N) (Pearson correlations of residuals);
  p_e = (1 + N_e)/(1 + B_e), B_e = permutations (of B = 1,000 within-patient label swaps) in which edge e was testable
  (Equation 4); BH within cancer × layer; FDR < 0.05.
- **Limitations (final audit):** p ≥ 1/1001, so ≥ 2% of a family's edges must sit at the floor for any discovery
  (observed 0–0.34%); KIRC (11 pairs) has 1,024 distinct label configurations; minimum detectable |Δz| for one BH
  discovery 1.4–2.2 in the five larger cohorts. An exploratory parametric test found 139 edges at FDR < 0.05 among
  38.9 million outside KIRC, clustered (31 in one TMT1A Alu cluster) and essentially unreplicated (6 testable in
  validation; effects 15–75% of discovery). No validated network rewiring is claimed.

## Validation
- Validation libraries processed identically and quantified only at the discovery union; candidate sets, models,
  directions and one-sided criteria (α = 0.05) frozen in advance (`docs/protocol/`); set-level one-sided binomial tests;
  per-site inverse-variance pooled sign test; no sample, patient or run shared with discovery.

## Annotation (supporting only)
- ADAR1-knockout HEK293T (GSE99249): testable with ≥ 20 reads in ≥ 2 libraries per genotype and wild-type level ≥ 0.02;
  ADAR1-dependent if knockout level ≤ 20% of wild type.
- ENCODE eCLIP merged-replicate peaks (K562, HepG2; 250 experiments; `config/downloads/encode_eclip_peaks.tsv`); overlap
  is annotation, not evidence of altered binding.
