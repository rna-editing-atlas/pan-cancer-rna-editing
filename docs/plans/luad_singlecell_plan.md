# D-058 analysis plan: can public single-cell LUAD data separate within-cell-type editing loss from composition change?

**Written:** 2026-11-20, 22:30–22:45 KST, before any single-cell outcome was computed. To be committed before the first
alignment or expression analysis.

**Basis.** D-057 robustness revision (`docs/manuscript/luad_robustness_2026-11-20/`), unchanged.

**Already known when this plan was written** (so this is not a preregistration):
- the D-057 results;
- Stage 1 metadata facts gathered between 22:13 and 22:30:
  - accessions, sizes and access status;
  - Maynard Table S1;
  - the timing of a single-stream download test of one Maynard cell (SRR10777215, MD5 checked, not aligned).

No single-cell editing value, coverage value, expression value or cell proportion had been looked at.

**Frozen sites.**
- *File:* `results/luad_single_cell/s00_frozen_sites.tsv`, written by
  `revision_analyses/luad_single_cell/s00_freeze_sites.py` at 22:21:50 KST. Its sha256 is in `s00_freeze.json`.
- *Contents:* 1,058 LUAD candidates:
  - 591 decreases (318 testable in validation, 196 replicated);
  - 467 increases (174 testable, 60 replicated).
- *Checks:* the D-057 R1 gate (318/196) is asserted; the reference base was checked against GRCh38 for all 1,058 sites
  (A for '+' strand, T for '−' strand).
- *Coordinates:* GRCh38 (GENCODE v50), 1-based, transcribed strand. No liftover is needed, because all single-cell reads
  will be aligned to the same GRCh38 STAR index.
- *Background set (B0, defined here, before any single-cell data):* 2,000 Alu A-to-I sites drawn at random
  (seed 20261120) from the discovery high-confidence site universe (`processed/annotation/discovery_sites.annot.tsv.gz`).
  - Excluded: the 1,058 candidates and sites failing the D-057 technical flags.
  - Purpose: to separate a site-set-specific pattern from general Alu editing.

**Evidence types.** The analysis record and report distinguish four types throughout:
- **ED**: direct editing evidence (read counts at frozen sites);
- **EX**: gene expression (ADAR, ADARB1, ADARB2);
- **CP**: cell composition;
- **DC**: bulk deconvolution, which is model-based composition.

## Stage 1: dataset and feasibility audit (A1)

| Item | Content |
|---|---|
| Question | Which public datasets can answer (i) ADAR-family expression by cell type, (ii) relative composition, (iii) site-level editing at the frozen sites? |
| Datasets | PRJNA591860 (Maynard 2020; reanalysed by Chan 2023); GSE131907 (Kim 2020); GSE308103 (Cancer Cell 2026); search for others; GSE138734 (RNA Atlas, auxiliary) |
| Method | primary records (BioProject/ENA run report, BioSample, GEO SOFT, GEO file lists, publication supplements), local search |
| Output | `editorial/dataset_audit.md` and `dataset_table.tsv` |
| Decision rule | Site-level analysis needs public raw reads from a full-length or 3′-unbiased protocol. Processed matrices allow EX/CP only |

Facts already established, to be verified again in the audit table:
- **PRJNA591860** is Maynard's Smart-seq2 project.
  - 23,420 paired-end single-cell runs; 49 samples from 30 patients; ≈5.2 TB FASTQ.
  - Only 3 tumour-adjacent samples (TAT), one per patient: AZ_04 (AZ008, on osimertinib), LT_S65 (TH238, treatment
    naive, stage I resection) and LT_S78 (TH179, progressive disease on dabrafenib/trametinib).
  - Each TAT patient has a same-day lung tumour sample: AZ_05, LT_S66 and LT_S79 respectively.
- **Chan 2023** (Cancer Res 83:399, PMID 36449563) reanalysed PRJNA591860 and is **not** an independent cohort.
- **GSE131907** and **GSE308103** have no open raw reads (EGA controlled, and not submitted, respectively). They allow
  EX/CP only.
- GSE308103 uses 10x Fixed RNA (Flex), a probe-based assay that cannot measure editing even with raw reads.

## Stage 2: direct editing in Maynard Smart-seq2 (E-series, evidence type ED)

### E0: acquisition and processing (resource-bounded)

| Item | Content |
|---|---|
| Tier 1 (always) | All non-immune and unannotated cells (plus Maynard-labelled epithelial cells) of the six lung samples of the three TAT patients (AZ_04, AZ_05, LT_S65, LT_S66, LT_S78, LT_S79): 2,211 cells, about 327 GB .sra, about 7.3 h at the host aggregate cap of ≈12.5 MB/s (8 streams × 1.5 MB/s) |
| Tier 2 (conditional, see rule) | Non-immune and epithelial cells of four treatment-naive primary-lung tumour samples from three further patients (LT_S52, LT_S56, LT_S67, LT_S74): 954 cells, about 256 GB, about 5.7 h |
| Not downloaded | immune-only cells; metastatic-site samples (lymph node, pleura, liver, adrenal, brain); the remaining ≈4.5 TB |
| Route | NCBI ODP (`sra-pub-run-odp`) via SDL locate API; MD5 verified per run; fasterq-dump (registered sra-tools 3.4.1 container) |
| Storage | `scratch/luad_singlecell_2026-11-20/`, streaming. .sra and FASTQ are deleted after alignment; only small per-cell BAM slices around frozen and background sites, plus gene counts, are kept. Peak below 200 GB |
| Alignment | STAR 2.7.11b (rna-editing/1.0 container), shared GRCh38/GENCODE v50 index, STARsolo `--soloType SmartSeq` per batch (per-cell gene counts; BAM with CB tags); unique alignments only (MAPQ 255) |
| Tier 2 rule | Launch Tier 2 if, in Tier 1, at least 50 of the 591 decrease sites are measurable (≥10 reads) in at least one cell group of at least two TAT patients; otherwise stop at Tier 1 and record why |
| Cap | Not more than Tier 1 + Tier 2 (≈583 GB transfer) without reporting first |

### Cell typing

1. **Maynard labels where they exist:**
   - inferCNV cancer/non-cancer for 5,581 epithelial cells (Table S1 sheet 3);
   - normal epithelial subtypes (`NI05_norm_epi_annotations.csv`);
   - immune/non-immune lists (`data_out/S03`).
2. **Other cells:** marker scores from the STARsolo counts, to be cross-checked against the Maynard per-sample counts
   (Table S1 sheet 2). The cells concerned are the non-immune non-epithelial cells (no per-cell label is published) and
   the AZ samples.
3. **Marker sets** (fixed now):

   | Cell type | Markers |
   |---|---|
   | endothelial | PECAM1, CDH5, VWF, CLDN5 |
   | fibroblast/stromal | COL1A1, COL1A2, DCN, LUM |
   | smooth muscle/pericyte | ACTA2, MYH11, RGS5 |
   | immune | PTPRC |
   | epithelial | EPCAM, KRT8, KRT18, KRT19 |
   | AT2 | SFTPC, SFTPB, NAPSA |
   | AT1 | AGER, RTKN2, CAV1 with no PTPRC |

   A cell is assigned to the type with the highest mean z-scored log-CPM marker score if that score is >0.5 and exceeds
   the next highest by >0.25. Otherwise it is "unassigned".
4. **Analysis groups:**
   - malignant epithelial (inferCNV cancer);
   - AT2;
   - AT1;
   - other non-malignant epithelial;
   - endothelial;
   - fibroblast/stromal;
   - smooth muscle/pericyte;
   - immune (AZ samples only).

### Read-level filters (fixed now)

- Kept reads: primary, properly paired, not duplicate, MAPQ 255.
- Bases: quality ≥20; the 6 bases at each read end are ignored.
- Duplicate removal per cell (samtools markdup on the per-cell slice) is the **primary** setting. No duplicate removal is
  a sensitivity setting.
- Counting: A (reference) and G (edited) on the transcribed strand: A/G for '+' sites; T/C on the reference strand for
  '−' sites. Smart-seq2 is unstranded, so strand comes from the frozen annotation.
- Per-patient site exclusions:
  - **germline-like:** pooled alt fraction ≥0.9 in two or more cell groups, or 0.35–0.65 in every group with ≥20 reads
    including a non-epithelial group;
  - **noisy:** non-A/G mismatches >10% of reads at that site.

### E1: coverage-only feasibility (primary Stage 2 report, written before any editing fraction is computed)

| Item | Content |
|---|---|
| Question | How many of the 591 decrease sites, the 196 replicated sites, the 467 increase sites and the B0 sites can be measured in this dataset? |
| Unit | pseudobulk group = patient × tissue (tumour/TAT) × cell group |
| Group eligibility | at least 10 cells that passed QC |
| Site measurable | ≥10 filtered reads (A+G) in the group, contributed by at least 3 cells |
| Output | counts of measurable sites per group, per patient, per tissue; numbers of independent patients, cells and reads; per-cell coverage distribution |
| Blinding | E1 tables are produced by a script that reads only A+G totals; edited counts are not loaded until E1 is written and logged |

### E2: editing comparisons (only where E1 shows measurability)

**Estimator.**
- For each group and site set, the **site-set editing index** is ΣG / Σ(A+G) over sites measurable in **both** groups
  being compared. Comparisons are always on a shared site set.
- A per-site median difference is a secondary estimator.
- Uncertainty: a cluster bootstrap that resamples cells within each group (1,000 replicates), combined with resampling
  sites. This interval reflects cell and site sampling within one patient. It is **not** a between-patient interval.
- Inference unit: the patient. With at most 3 TAT patients (Tier 1), or at most 6 tumour-donor patients (Tier 1 + 2), no
  pooled p-value is treated as confirmatory. Patient-level estimates are shown individually, and sign agreement across
  patients is reported.

**Comparisons.**

| ID | Comparison | Patients | Purpose |
|---|---|---|---|
| E2a | within cell type, tumour vs TAT (same patient), for each cell group with ≥10 cells in both samples | the 3 TAT patients | model A (within-cell-type change) |
| E2b | malignant epithelial (tumour) vs non-malignant alveolar epithelium (AT2, and AT2+AT1) from the TAT of the same patient | the 3 TAT patients | tumour-cell vs normal-counterpart change. The cell of origin is uncertain, so this is not a pure within-cell-type test |
| E2c | baseline differences between cell groups within TAT samples (and within tumour samples for non-malignant types) | the 3 TAT patients (+ Tier 2 tumour samples) | model B prerequisite: do cell types differ in editing at the decrease sites? |
| E2d | difference in differences: each of E2a–E2c for decrease sites minus the same contrast for B0 and for increase sites | as above | site-set specificity |
| E2e | exploratory Kitagawa decomposition of the TAT-to-tumour pseudobulk difference into composition and within-type terms, using read-weighted group shares | the 3 TAT patients | descriptive only. FACS plate composition is not tissue composition |

Each comparison is run for the 591-site set and for the 196-site replicated subset where measurable. No site is selected
on its single-cell editing result.

**Multiple testing.** Per-site tests are not used for claims. If per-site tests are tabulated, BH is applied within each
patient × comparison. All denominators are reported.

**Decision rules** (fixed now; applied per cell group and stated with their denominators):

| Outcome | Rule |
|---|---|
| **Within-type loss supported** (model A, for that cell group) | in all eligible TAT patients, and at least 2 of them, the within-type tumour−TAT index difference for decreases is negative with a bootstrap 95% interval excluding 0, and the decrease-minus-B0 difference is also negative |
| **Within-type loss not supported** | the intervals include 0 in at least 2 eligible patients, or the signs disagree |
| **Contradicted** | positive with an interval excluding 0 in at least 2 patients |
| **Baseline cell-type difference supports model B's premise** | in TAT samples of at least 2 patients, the decrease-site index of at least one cell group that is depleted in tumours (from Stage 3 CP) exceeds that of the malignant/AT2 groups, with the interval excluding 0, and the gap is larger than for B0 |
| **Cannot distinguish** | fewer than 2 patients with an eligible within-type comparison, or fewer than 20 shared measurable decrease sites in a comparison |
| Scope limit | Any result covers at most 3 (Tier 1) or 6 (with Tier 2) patients with advanced or treated disease, except TH238 (stage I, treatment naive). It is exploratory and is not a validation of the 591-site set |

### E3: ADAR-family expression in Maynard (EX)

ADAR, ADARB1 and ADARB2 are reported as per-patient × cell-group pseudobulk CPM and per-cell detection rate (count >0),
together with library size per cell group.

## Stage 3: expression and composition (X-series, evidence types EX, CP, DC)

### X1: GSE131907 (processed raw UMI matrix plus the authors' annotation)

**Samples.**
- primary analysis: tLung (early, untreated tumour) and nLung (distant normal lung). Pairing is to be verified from the
  annotation;
- not used for the main contrasts: tL/B (advanced), metastases, lymph nodes and effusions.

**Annotation.** The authors' `Cell_type` / `Cell_subtype` labels are used. Malignant assignment check: the authors label
malignant epithelial cells by inferCNV. The fraction of "malignant" cells in nLung, and of AT1/AT2 in tLung, is reported
as a consistency check.

**Expression (X1a).**
- Measures: per patient × cell type, ADAR, ADARB1 and ADARB2 detection rate and pseudobulk CPM (Σ UMI / Σ library
  size × 10⁶). Library size per type is reported.
- Eligibility: types with ≥20 cells in a sample.
- Paired tLung vs nLung within type: Wilcoxon signed-rank over patients; BH within each gene across types.

**Composition (X1b).**
- Measure: per-sample proportions of the major types and alveolar/endothelial subtypes.
- Paired change: signed-rank test and median log2 ratio; BH across types.
- "ADARB1-high" populations are defined in nLung only, as types in the top third of pseudobulk ADARB1 CPM. Their
  tumour–normal change is then tested. Defining them in normal samples avoids circularity.
- **Limitation, stated with every result:** dissociation and capture bias proportions, which are not absolute tissue
  fractions.

### X2: GSE308103 (processed Flex counts; 23 patients with Normal and LUAD)

**Annotation.** No author annotation is public in GEO, and the article supplement is not openly retrievable. Cell types
are assigned with the same fixed marker scoring as E0, applied per nucleus after library-size normalisation, with
additional lineages (B, T/NK, myeloid, mast, smooth muscle, lymphatic).
- Malignant cells cannot be distinguished from AT2-like cells without CNV inference. Epithelial cells in LUAD samples are
  therefore labelled "tumour-sample AT2-like/epithelial", and no malignant label is claimed.
- Whether ADAR, ADARB1 and ADARB2 are in the Flex probe set is checked first. Absent genes are reported as not measurable.

**Analyses.** As X1a and X1b, paired Normal vs LUAD across 23 patients. AAH, AIS and MIA samples are used only
descriptively, if at all.

### X3: single-cell-referenced composition sensitivity in the D-057 bulk cohorts (DC)

**Reference.** A signature matrix is built from the GSE131907 nLung + tLung pseudobulk per major cell type (mean CPM per
type across patients):
- markers: the top 50 genes per type by specificity (ratio to the next-highest type, CPM ≥ 10), computed on the
  reference only;
- replication reference: GSE308103, built the same way.

**Deconvolution.** NNLS on linear CPM, from the D-057 log2CPM matrices (discovery = GSE40419, validation = GSE87340), restricted
to marker genes present in both. Outputs are proportions renormalised to 1.

**Compatibility checks.**

| Check | Pass criterion |
|---|---|
| marker overlap | ≥80% |
| median correlation of reconstructed vs observed marker profiles | ≥0.6 |
| agreement with the D-057 signature scores for the same types (Spearman) | ≥0.5 |
| stability between the two references for tumour–normal Δproportion (Spearman) | ≥0.5 |

**Models.**
- the D-057 C5-type PD replication model with uncentred Δproportion covariates (the A4 correction), with and without
  ΔADARB1;
- the C3-type partial Spearman correlations of the per-patient decrease index with ΔADARB1 given Δproportions, and the
  converse.
- Collinearity: VIF and condition number.

**Decision rule.**

| Outcome | Rule |
|---|---|
| **Distinguishable** | both cohorts show (VIF of ΔADARB1 <5) and (the partial ρ for one explanation has a 95% interval excluding 0 while the other's includes 0) |
| **Unresolved** | otherwise |
| **Rejected** | compatibility checks fail; X3 is then reported as not interpretable |

Deconvolution does **not** establish the cellular origin of editing. It only re-estimates composition covariates.

### X4: GSE138734 RNA Atlas (low priority, auxiliary)

**Scope.** Metadata audit only:
- which lung cancer and comparator cell lines and tissues are included;
- library types and depth;
- whether processed ADAR-family expression is public.

**Analysis.** At most a descriptive look at ADARB1, ADARB2 and ADAR expression in lung lines, if processed values are
public. No raw download, unless a specific question arises that the audit shows it can answer.
- ADARB2 (ADAR3, catalytically inactive) is kept distinct from ADARB1 (ADAR2).
- Cell-line circRNA abundance is not a test of the LUAD editing-site mechanism.

## Stage 4: integration and manuscript decision

1. An evidence matrix for model A (within-cell-type change) and model B (composition), giving for each:
   - supporting observations;
   - contradictory observations;
   - untestable elements;
   - remaining alternatives, including an ADAR1 contribution.
2. Comparison with D-057 for four claims: the replicated decrease; effect retention after adjustment; the ADARB1
   association; the cellular or enzymatic explanation. Each is rated strengthened, weakened or unchanged.
3. **Manuscript rule.** A new versioned manuscript is made only if at least one of the following holds:
   - E2 produces a "supported", "not supported" or "contradicted" verdict (not "cannot distinguish") for at least one
     cell group in at least 2 patients;
   - X3 is interpretable and gives "distinguishable";
   - X1/X2 show a paired composition or within-type ADARB1 change that materially changes the D-057 Discussion.

   Otherwise D-057 stays the manuscript basis, and the record proposes at most Discussion and limitation wording.
   A main figure is added only if the result changes the central story; otherwise a supplementary figure is used.
4. **Not claimed in any case:**
   - direct ADAR2 editing from ADARB1 expression;
   - direct ADAR1 editing from CLIP/iCLIP proximity;
   - a malignant-cell origin without site-level evidence;
   - absolute tissue fractions from dissociated or nuclear data.

## Plan changes

Any change is appended below with its time and reason. Earlier text is not edited.

### Amendment B1 (2026-11-20 22:36 KST; before any single-cell data were aligned)

**Change.** The B0 background is now **stratified by region** to match the 591 decreases (UTR3, exon_nc, intron, CDS,
UTR5), drawn at random within each stratum (seed 20261120), still from Alu sites of the discovery high-confidence universe
excluding the 1,058 candidates.

**Reasons.**
1. An unstratified draw would be dominated by intronic Alu sites. These are poorly covered in poly(A) single-cell data, so
   B0 would not be comparable with the candidates in measurability.
2. The "D-057 technical flags" exist only for the 1,058 candidates, so that exclusion cannot be applied to the background.
   It is dropped.

### Amendment B2 (2026-11-20 22:47 KST; before any Tier 1 batch was aligned)

**Change.** The plan's E1 rule ("≥10 cells that passed QC") used a cell QC that was never defined. It is now fixed. A cell
passes QC if:
- at least 500 genes are detected (STARsolo NoDedup count >0);
- at least 50,000 reads are uniquely assigned to genes;
- for Maynard-listed samples, the cell is in Maynard's published final sets (Table S1 sheet 3 epithelial cells, or the
  S03 immune/non-immune lists). For AZ samples, whose non-epithelial cells are absent from the public lists, the first
  two criteria alone apply.

**Mapping of Maynard labels to analysis groups:**

| Maynard label | Analysis group |
|---|---|
| inferCNV "cancer cell" | malignant epithelial |
| non-cancer, NI05 "alveolar type 2 cell" | AT2 |
| non-cancer, NI05 "alveolar type 1 cell" | AT1 |
| any other non-cancer epithelial label | other non-malignant epithelial |

Non-epithelial cells are assigned by the fixed marker rule.

**Reason.** The plan text omitted the definition. The thresholds are conventional Smart-seq2 values and were chosen
before any Tier 1 cell was aligned.

### Amendment B3 (2026-11-20 22:52 KST; before the GSE131907 matrix finished downloading)

**Added analysis (X1c, X2c; exploratory).** A Kitagawa decomposition of the paired tumour−normal change in pooled
("pseudo-bulk") ADARB1, and also ADAR, CPM into two terms:
- a **composition term**: Σ_c Δs_c · e_N,c;
- a **within-type term**: Σ_c s_T,c · Δe_c.

Here s_c is cell group c's share of total UMIs (or counts) in the sample, and e_c is the group's pseudobulk CPM. The
decomposition is run per patient, with the median and range across patients reported.

**Purpose.** To show whether the bulk ADARB1 decline used as a covariate in D-057 is, in these data, mainly carried by
loss of ADARB1-rich cell groups or by lower ADARB1 within groups.

**Limitation.** Dissociation and nuclear capture distort the shares, so the split is descriptive.

**Harmonised groups for X1:**

| GSE131907 label | Analysis group |
|---|---|
| Epithelial "Malignant cells" | malignant epithelial |
| AT2 | AT2 |
| AT1 | AT1 |
| Club, Ciliated, tS1–tS3 and undetermined epithelial | other non-malignant epithelial |
| any subtype ending in "ECs" | endothelial (lymphatic ECs also reported separately) |
| smooth muscle cells and pericytes | smooth muscle/pericyte |
| the other fibroblast subtypes | fibroblast/stromal |
| T, B, NK, myeloid, mast | immune groups |

### Amendment B4 (2026-11-20 22:58 KST; before any deconvolution was run or any reference profile was inspected)

The plan left four X3 details open. They are fixed as follows.

1. **Length compatibility.** The single-cell references are 3′ UMI (GSE131907) or probe counts (GSE308103), whereas the
   bulk libraries are full-length. Bulk counts are therefore converted to length-normalised TPM before NNLS. Gene length
   is the union of GENCODE v50 exon intervals from `data/reference/gencode_v50/features.bed`.
2. **Reference groups.** The X1 harmonised groups with at least 50 cells in total:
   - malignant epithelial, AT1, AT2, other non-malignant epithelial;
   - endothelial, fibroblast/stromal, smooth muscle/pericyte;
   - T, B, NK, myeloid, mast.

   Each group's profile is the mean over samples of per-sample pseudobulk CPM, using samples with at least 20 cells of
   that group (nLung and tLung pooled).
3. **Composition covariates.**
   - *Primary:* the deconvolved tumour−normal Δproportions of endothelial, AT1 and AT2, mirroring D-057 C5(b).
   - *Secondary:* the first two uncentred principal components of all deconvolved Δproportions, as in D-057 amendment A4.
   - *Model:* as D-057 `q03b`: `fu.stats_pd` on validation (GSE87340), procedure P, frozen universe.
   - *Partial correlations:* as D-057 C3 (rank partial correlation, patient bootstrap of 2,000) in both cohorts.
4. **Collinearity.** VIF of ΔADARB1 against the three primary Δproportions.

### Amendment B5 (2026-11-20 23:05 KST; correction made after the first X1 run)

**What went wrong.** Amendment B3 mapped GSE131907 "tS1–tS3" to "other non-malignant epithelial". The first X1 run (23:01)
showed no "Malignant cells" in tLung or nLung at all. A cross-tabulation of the authors' annotation explained why:
- in early tumours (tLung), all epithelial cells are labelled tS1 (3,270), tS2 (3,018), tS3 (64) or unlabelled (918);
- "Malignant cells" occur only in advanced, metastatic or bronchoscopic samples (tL/B, mLN, mBrain);
- normal lung (nLung) holds AT1, AT2, club, ciliated and undetermined.

So "tS" denotes tumour-sample epithelial states, and B3's mapping was wrong.

**Correction.** In tLung, tS1–tS3 and unlabelled epithelial cells form a separate group, **tumour-sample epithelial**.
- No malignant label is assigned to them here, because the annotation file does not mark which of them are malignant.
- "Other non-malignant epithelial" now means club, ciliated and undetermined epithelial cells, which come from nLung only.
- In the X3 reference, tumour-sample epithelial replaces "malignant epithelial".

**Records.** The first-run X1 tables are superseded. They are kept in `results/luad_single_cell/superseded_x01_run1/`
and recorded in the ledger. One first-run result was an artefact of the wrong mapping and is not used: the paired increase
of "other non-malignant epithelial" in tumours.

### Clock note (2026-11-20 23:04 KST)

The times in the B1–B5 headers were typed by hand and are approximate. The file modification times that bound them are:
- the plan was committed at 22:30:40;
- the first X1 run wrote its outputs at 22:59:49;
- B5 was saved at 23:00:42, and the corrected X1 run followed at 23:00:43;
- the first X3 run was at 23:01:44.

The ordering statements in B1–B4 still hold, each written before the run it governs: no Maynard batch had been aligned
when B1 and B2 were written; the GSE131907 matrix was still downloading at B3; and B4 preceded any deconvolution. B5 is
the post-run correction it says it is. From now on, ledger times are taken from `date` or file mtimes.

### Amendment B6 (2026-11-20 23:07 KST; before any GSE308103 expression value was computed)

**Facts already seen.** Only the file format, gene-row presence and the nucleus count of one library (P3 Normal, 2,631
nuclei) had been looked at. ADAR, ADARB1, ADARB2 and the E0 markers are all in the Flex probe set; KRT18 is absent.

**Details fixed now (X2 is otherwise unchanged):**

| Item | Rule |
|---|---|
| Libraries | per patient, the library titled "Normal" and the one titled "LUAD" (not the second sections "Normal1"/"LUAD1") form the pair |
| Nucleus QC | at least 200 genes and at least 300 counts |
| Annotation | one level, maximum mean z-scored log1p(CP10k) marker score; z computed across all QC nuclei of all paired libraries; assigned if >0.5 and exceeding the next type by >0.25, otherwise "unassigned" |
| Types and markers | endothelial (PECAM1, CDH5, VWF, CLDN5); lymphatic (PROX1, CCL21, LYVE1); fibroblast/stromal (COL1A1, COL1A2, DCN, LUM); smooth muscle/pericyte (ACTA2, MYH11, RGS5); AT1 (AGER, RTKN2, CAV1); AT2-like (SFTPC, SFTPB, NAPSA); other epithelial (EPCAM, KRT8, KRT19); T/NK (CD3E, CD2, NKG7); B (MS4A1, CD79A); myeloid (CD68, C1QB, LYZ); mast (TPSAB1, CPA3, KIT). Markers absent from the probe set are dropped and listed |
| Interpretation | in LUAD libraries, AT2-like nuclei include malignant cells. No malignant label is used |
| Analyses | as X1: pseudobulk CPM and detection for ADAR, ADARB1 and ADARB2; paired Normal vs LUAD within type (Wilcoxon signed-rank; BH within gene); composition, paired; ADARB1-high types defined in Normal only; B3 decomposition; reference profile for the X3 replication |

### Resource note R1 (2026-11-20 23:27 KST)

**Storage.** Uncompressed FASTQ for one 96-cell LT_S65 batch takes about 120 GB, more than estimated. With two concurrent
batch jobs plus the 150 GB cap on queued .sra files, transient scratch can peak at about 400 GB, rather than the "<200 GB"
stated under E0. This is on `/data` (2.7 TB free) in the project scratch class, and it is deleted after each batch.
Concurrency stays at 2 jobs × 16 CPU.

**Effect on results:** none.

### Amendment B7 (2026-11-21 00:30 KST; post hoc, exploratory)

**Motivation.** X2 found ADARB1 lower in LUAD within almost every cell type, including immune cells and unassigned
nuclei. A pattern that broad could come from a library-level technical shift (FFPE quality, probe efficiency, ambient
RNA) rather than from biology.

**Check (X2d).** For each type with at least 20 nuclei in both libraries of at least 10 patients, the paired median
log2(CPM+1) LUAD−Normal difference is computed for every gene with median CPM ≥ 10 in Normal. The percentile of ADARB1
among those genes is reported, together with ADAR and two reference genes chosen now (ACTB, GAPDH).

**Reading.** If ADARB1 sits in the lowest 10% in most types, its decline is not a generic shift. A middling percentile
would point to a technical or global explanation.

### Amendment B8 (2026-11-21 13:51 KST; post hoc, exploratory; added after E2/E3 were seen)

**Motivation.** E2c showed decrease-site editing highest in fibroblast and endothelial groups. E3 showed ADARB1 highest
in the same groups.

**Analysis (E4).** Within each patient × tissue, over cell groups with at least 10 QC cells, the Spearman correlation
between group pseudobulk ADARB1 CPM (and, separately, ADAR CPM) and the group's editing index. The index is computed on
the sites measurable in **every** group of that patient × tissue, for the 591 decreases and for B0.
- Pooled estimate: the patient-tissue-centred rank correlation, with a bootstrap of 1,000 resamples over patient-tissue
  units.
- Status: exploratory; not part of any decision rule.
- Interpretation: an association across cell types, which says nothing about ADAR2 dependence of these sites.

### Amendment B9 (2026-11-21 14:20 KST; resource decision; no Tier 2 outcome had been computed)

**What happened.** Tier 2 was launched at 07:40 under the E0 rule. By 14:19, 494 of 954 runs had been fetched, and none of
its alignment batches had finished. LT_S56 cells are very deep (2.46 billion read pairs in total), and finishing Tier 2
would have needed about 8–10 more hours of transfer and the compute node compute, with up to about 0.9 TB of transient scratch.

**Decision: Tier 2 was stopped.** The fetcher and dispatcher were halted, Slurm jobs 8918–8920 cancelled, and all Tier 2
scratch and partial outputs deleted.

**Reasons.**
1. Tier 2 has no tumour-adjacent tissue, so it cannot contribute to E2a or E2b, the comparisons that bear on within-cell-type
   change.
2. It would only add E2c contrasts within tumour samples. These are already available in two patients.

No Tier 2 site count, cell type or editing value was produced or examined. The single-cell editing results therefore rest
on Tier 1: three patients with tumour-adjacent tissue.
