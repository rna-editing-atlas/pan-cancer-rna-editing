# D-063 analysis plan: functional associations of the reproducible LUAD editing decreases

**Status:**
- Frozen before any D-063 statistic is computed. Committed as the first D-063 commit.
- Amendments go to `amendments.md`, timestamped before the affected output.

**Baselines:** D-061 (aa21d39) and D-062 (7e4f8f3) are frozen. Nothing in either is recomputed or changed.

**Question:** do the reproducible LUAD editing decreases show detectable associations with post-transcriptional regulation, molecular properties or clinical phenotypes? The aim is to strengthen interpretation, not to manufacture mechanism. Every workstream reports its result whatever its direction.

## 0. Audit (performed before this plan; reused, not repeated)

| Earlier work | Content | Status for D-063 |
|---|---|---|
| D-034/D-035/D-037 SA3 cis host coupling | Pan-cancer discovery sites; FAM118A 3′UTR r ≈ −0.85 (3 cancers); APOL1 3′UTR cluster replicated in 3 cohorts; 47/62 discovery edges abundance-dependent | Different site family (SA3 networks, not D591). Reported as prior exploratory work; overlap with D591/R172 to be listed in A1 |
| D-029 SA2 annotation | 3′UTR seed gain/loss against MirGeneDB for the full union (45,196 / 59,283) | Reused as a cross-check only; B recomputes with transcript-oriented windows, site types and expressed miRNAs |
| D-040 ENCODE eCLIP | 39% vs 12% of 3′UTR sites (39-site set) in a peak; background not expression-matched | Different set; D carries out the expression-matched test for R172/R420 |
| D-036 SA4 | ISG/proliferation associations; FLNA editing vs proliferation; no survival | Pan-cancer candidate family; not repeated |
| D-035/D-037 | TCGA Tier-1 AEI Cox negative; survival only GSE87340 (n = 27) | F does not repeat the TCGA global-index analysis |
| D-052/D-053/D-057/D-061/D-062 | ADAR perturbation and binding, HUVEC ADAR2 knockdown (uninformative), GTEx ADARB1, composition models, annotation (C1), GO (negative), C4 ranking | Reused in E as evidence columns; not recomputed |

Facts verified for this plan:
- **Frozen sets:** `revision_analyses/robustness_characterisation/nlib.frozen_sets()` asserts D591 = 591, R420 = 420, R172 = 172, R395 = 395, R196 = 196. D-063 imports the same function.
- **Build:** GRCh38 / GENCODE v50 primary. Genome FASTA `reference/genome/GRCh38.gencode_v50.primary.fa`.
- **Site identifier** `chr:pos:strand:REF>ALT`:
  - `+:A>G` = A-to-I on the plus strand;
  - `-:T>C` = A-to-I on a minus-strand transcript.
  - All sequences are reverse-complemented to transcript orientation for `-` sites. Gate: the reference base in the oriented sequence must be A at 100% of sites.
- **Region and repeat annotation:** SA2 (`processed/annotation/discovery_sites.annot.tsv.gz`).
- **Discovery cohort:** GSE40419 (discovery matrix, 60 pairs before exclusions). Validation cohorts: GSE87340 (27 pairs) and GSE140343 (49 pairs).
- **Expression:** `processed/{discovery,validation,gse140343}_expression` (log2CPM, the same as earlier work).
- **Clinical:** GEO characteristics give GSE40419 age, sex, smoking and stage, and GSE87340 stage, grade and survival (n = 27). There are no site-level TCGA editing matrices; TCGA has only global indices.

## 1. Sets and background
- **Primary set:** R172 (replicated in both cohorts separately). **Secondary set:** R420 (pooled). D591 is reported descriptively.
- **Background pool:** the D-062 background, i.e. GSE140343-testable non-candidate sites (T1, n ≥ 10).
- **Matched background:** for each set site, 20 draws without replacement from its stratum, defined by:
  - region (3′UTR / CDS / intron / ncRNA exon / other);
  - Alu (yes/no);
  - normal-tissue editing level tertile (GSE140343 normals, as D-062);
  - host-gene normal expression tertile (GSE140343 normals, log2CPM).
  Strata with fewer than 20 pool sites are merged by dropping the expression stratum, then the level stratum.
- **Set test:** the observed proportion or mean against 10,000 matched resamples (one background site per set site per resample). Two-sided empirical p. Seed 20261126.

## 2. Workstream A: editing–expression coupling (highest priority)
- **A1:** list prior coupling candidates (APOL1, FAM118A and the SA3 shortlist) and their membership in D591/R172/R420. These are not new results.
- **A2 (discovery, GSE40419), gene level (primary inference unit):**
  - For each gene hosting at least one R172 site, compute the per-patient Δediting_g: the mean T−N Δlogit over that gene's R172 sites measurable (≥ 20 reads) in both libraries of the pair.
  - Compute Δexpr_g = T−N log2CPM of the host gene.
  - **Primary statistic:** Spearman ρ(Δediting_g, Δexpr_g) across patients with ≥ 1 measurable site, requiring ≥ 15 patients.
  - BH across genes within the cohort.
  - **Set-level test:** median ρ of R172 genes against matched-background genes, matched as in §1 on the gene's lead site.
- **Sensitivity (labelled):**
  - (s1) partial Spearman adjusting for ΔAEI, ΔADARB1 and composition PC1;
  - (s2) adding Δlog10 usable pairs;
  - (s3) restricted to patients with ≥ 50 reads at the gene's sites in both libraries (expression-dependent measurability);
  - (s4) site level: each R172 site separately, reported descriptively; site-level BH is not used for claims.
- **Mathematical coupling note:** editing level is a ratio (edited/total), so expression enters only through measurability and precision; s3 addresses that. No causal reading is permitted.
- **A3 (replication):**
  - Genes with discovery BH < 0.05 are tested one-sided, in the discovery direction, in GSE87340 and GSE140343. Replicated = p < 0.05 in that cohort.
  - Gene-set replication = BH within the discovery-selected genes across both cohorts.
  - The set-level concordance of gene ρ between cohorts (Spearman of ρ across genes) is reported.
  - Validation-only associations are listed but never called validated.
- **Also reported:** the T−N host-gene expression difference of R172/R420 host genes against matched background genes in each cohort (Wilcoxon on paired Δexpr medians).
- **Stopping rule:** if no gene replicates in at least one validation cohort and the set-level ρ does not differ from background, A is reported as negative and stops. Nothing further is attempted.

## 3. Workstream B: miRNA target-site changes
- **Eligible sites:**
  - 3′UTR sites (SA2 region), at least 10 nt from an annotated exon boundary;
  - otherwise flagged and reported with the caveat that isoform structure is unknown.
  - Expression of the specific 3′UTR isoform in LUAD is not assumed; host-gene expression in the cohorts is reported alongside.
- **Sequence:** a transcript-oriented 21-nt window centred on the site.
  - Unedited = reference.
  - Edited = A→G at the site. **Inosine approximated as G, a stated limitation.**
- **miRNAs:**
  - MirGeneDB 2.1 human mature sequences, seed = nt 2–8. Already local, with sha256.
  - **Expressed** = median ≥ 10 reads per million in TCGA-LUAD tumour or normal miRNA-seq (precursor level, UCSC Xena GDC hub; a small processed table). If the table is unavailable, all MirGeneDB miRNAs are used and the analysis is labelled "not expression-filtered".
- **Site types:**
  - TargetScan canonical types 8mer, 7mer-m8 and 7mer-A1. 6mer is reported only.
  - **Gain** = the edited window has a site overlapping the edited position that the reference lacks; **loss** = the reverse.
  - Site type is used as the affinity proxy. A biochemical affinity model is not run, which is a stated limitation.
- **Conservation:** TargetScan 8 miR family conservation class (small table). Interactions are not called conserved without it.
- **Experimental support:**
  - miRTarBase strong-evidence MTIs (reporter assay / western blot / qPCR) for the host gene and the miRNA, if a small strong-evidence table is downloadable.
  - AGO CLIP is used only if a small processed peak file is legitimately available; otherwise it is recorded as not done.
- **Test:** the fraction of eligible sites with any gain or loss of an expressed miRNA site in R172/R420 against matched background (§1).
- **Interpretation:** predictions only. If enrichment is null and no candidate has experimental MTI support, B stays supplementary or internal.

## 4. Workstream C: local RNA structure (ViennaRNA)
- **Tool:** ViennaRNA Python bindings (PyPI wheel), installed as a separate runtime (`VIENNARNA_SITE`); the version is recorded.
- **Windows:** transcript-oriented genomic windows of ±50, ±100 and ±200 nt.
  - Genomic contiguity is assumed.
  - Exonic sites within the window distance of an exon boundary are flagged and analysed in a sensitivity analysis excluding them.
- **Per site and window, unedited and edited (A→G):**
  - MFE;
  - ensemble free energy;
  - probability that the site is paired, P_paired, from the partition function;
  - RNAplfold unpaired probability at the site (W = 150, L = 100, u = 1; ±200 window);
  - MFE partner identity of the site in the unedited fold (A–U pair, A–C mismatch, other mismatch, unpaired).
- **Primary structural comparisons (R172, then R420, against matched background):**
  1. unedited P_paired at ±100;
  2. the fraction of sites whose MFE partner is C (A–C mismatch, the known favourable ADAR context);
  3. ΔΔG_ens (edited − unedited).
  Robustness = the same direction at all three windows.
- **Long-range duplex:** an inverted Alu (opposite repeat-strand orientation, the same transcript strand) within 2,000 nt of an Alu-embedded site (RepeatMasker hg38, local). This is a fraction, reported against matched background. It is distinguished from local folding.
- **Clusters:**
  - Genes with ≥ 3 R172 sites within 500 nt are folded over the cluster span ±100 nt.
  - Compared: unedited, fully edited (upper bound), and 200 stochastic edit states drawn from observed per-site normal levels in GSE140343 (independent editing assumed, a stated limitation; co-editing is not modelled because read-level phase data are not in the matrices).
  - Reported as ΔG_ens distributions. No structure illustration unless a candidate has ≥ 2 independent evidence types (E).
- **Limitation:** A→G does not reproduce I·U/I·C thermodynamics exactly.

## 5. Workstream D: RBP binding
- **Data:** ENCODE eCLIP IDR peaks already local (253 files; manifest with target and cell line), strand-aware.
- **Overlap:** the site lies within a peak; also within ±50 nt (sensitivity).
- **Statistics:**
  - Any-RBP overlap fraction and per-RBP overlap for R172/R420 against the §1 matched background. The matched background includes the host-gene expression tertile, addressing the D-040 caveat.
  - Per-RBP: Fisher test against the matched draws pooled; BH over RBPs with ≥ 3 overlapping set sites.
- **RBP expression:** expressed in lung if median log2CPM ≥ 3 in GSE40419 normals and tumours; reported per RBP.
- **Ambiguous mapping:** Alu sites carry multi-mapping risk in CLIP. Overlap is reported separately for Alu and non-Alu sites.
- **Not done (bounded scope):**
  - de novo motif gain/loss scanning (Alu-dense context; eCLIP gives direct binding evidence);
  - RNA-stability datasets (none local).
  Both are recorded as limitations.
- **Interpretation:** overlap ≠ editing-dependent binding; no stability claim.

## 6. Workstream E: integrated candidate prioritisation
- **Inputs:**
  - the D-062 C4 ranking (163 eligible R172 sites) plus A–D flags;
  - recoding sites COPA I164V, FLNB Q/R, COG3 I/V and GIPC1 T/A;
  - non-coding candidates reviewed: FMOD, SRP9, NIBAN1, CFD, EIF2AK2.
- **Evidence classes:**
  1. direct experimental;
  2. independently replicated observational;
  3. computational prediction;
  4. biological hypothesis;
  5. unsupported.
- **Convergent** = ≥ 2 independent evidence types, at least one in class 1 or 2. If no candidate qualifies, "functional consequences unresolved" is stated.
- **Targeted panel:** the GTF2H3/MDM4 replacement is documented as a proposal (PI decision), and the SRP9 region annotation is checked against GENCODE v50 and VEP.

## 7. Workstream F: conditional clinical analysis
- **TCGA:** no site-level matrices are local and no acquisition is authorised, so TCGA site-level analysis is **skipped** (reason recorded).
- **Exploratory only, on existing matrices:**
  - Tumour hypoediting score = the mean tumour logit editing over R172 sites with ≥ 20 reads. It requires ≥ 50% of R172 sites measurable in that tumour.
  - The score is defined here, before any outcome look. There is no outcome-driven site selection and no cutoff search.
- **Associations:**
  - GSE40419: smoking (ever vs never) and stage (I vs II–IV), by linear model adjusted for tumour AEI and log10 usable pairs. BH over the two tests.
  - GSE87340: stage only if there are ≥ 5 per group.
- **Survival:** not analysed. GSE87340 has n = 27 with few events, so the analysis would be weak (instruction: no weak survival analysis).
- **Labelling:** discovery-cohort associations are exploratory, not prognostic validation.

## 8. Multiple testing, reporting, stopping
- BH within each family:
  - A gene-level per cohort;
  - D per-RBP;
  - F two tests.
  Set-level tests are reported with their empirical p and are not further corrected (5 primary set tests: A, B, C1–C3 counted as a family of 5, Holm-adjusted and reported).
- Positive, negative and inconclusive results are all reported.
- **No new thresholds after results; no added workstreams.** Additional work goes to future work.

## 9. Resources
- Slurm on the compute node (`--constraint=analysis_data`; data are node-local on the compute node), 2–4 CPUs.
- No BAM reading is needed.
- No RNA-seq download.
- Small downloads (Xena TCGA-LUAD miRNA, TargetScan family info, miRTarBase strong MTIs) are checksummed in `sources.tsv` and DOWNLOAD_LOG.
