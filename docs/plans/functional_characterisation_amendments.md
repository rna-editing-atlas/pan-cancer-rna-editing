# D-063 amendments

## A1 — 2026-11-26 13:32 KST: gene-weighted sensitivity for set tests (B, C, D)
- **Trigger:** D-062 showed that the replicated sites cluster within transcripts (420 sites in 147 genes). The per-site matched test treats sites in the same gene as independent. The D primary result (any-RBP overlap) was seen before this amendment. B and C primary results had not been inspected for C; B was seen (null).
- **Change:** add, as a labelled sensitivity analysis only, a gene-weighted version of each primary set test. Each set site and its matched draws are weighted 1/(number of set sites in that gene). The resampling is otherwise identical.
- **Direction:** this can only make conclusions more conservative. Primary tests and thresholds are unchanged.

## A2 — 2026-11-26 13:32 KST: sources unavailable
- **miRTarBase:** TLS handshake failure from the host, so not used.
- **TCGA-LUAD miRNA expression:** taken from the Xena legacy TCGA hub (miRNA_HiSeq_gene, mature MIMAT level, log2(RPM+1)), because the GDC hub returned 403. The expression rule is unchanged (RPM ≥ 10).

## A3 — 2026-11-26 13:44 KST: clinical annotation for GSE140343 became available (before any look at it)
- **Trigger:** Xu 2020 Table S1 (mmc1.xlsx) was downloaded legitimately from Elsevier's file server by the journal-requirements agent (sha256 in external/xu2020_d063/SHA256SUMS). It gives smoking, TNM stage, EGFR/KRAS/TP53 mutation, and pathology tumour purity, stroma and immune percentages for the 49 paired patients (LADC_nn = GSE140343 P0nn).
- **Pre-specified additions (f02, exploratory), using the unchanged §7 score and model (score ~ variable + tumour AEI + log10 usable pairs):**
  1. **Replication of the GSE40419 smoking association** (ever vs never). Replicated = same sign and two-sided p < 0.05.
  2. **Family of exploratory tests, BH within the family:**
     - stage I vs II+;
     - EGFR mutation;
     - KRAS mutation;
     - TP53 mutation;
     - tumour purity %, stroma % and immune % (continuous).
  3. **Composition check:** the per-patient mean T−N Δlogit over measurable R172 sites against tumour purity %, stroma % and immune % (Spearman; part of the same BH family).
- **Not added:** survival (n = 49, few events; the plan's no-weak-survival rule stands). No cutoffs. No site reselection.

## A4 — 2026-11-26 13:55 KST: definition of "convergent" in E (before E was computed)
- **Clarification:** every R172 site already carries the replicated decrease (class 2). Counting it would make every site "convergent" if it had any one more evidence type.
- **Rule:** "convergent functional evidence" requires ≥ 2 evidence types beyond the replicated decrease, at least one of them class 1 or 2.
- **Direction:** this is the stricter reading and makes the conclusion more conservative.

## A5 — 2026-11-26 14:50 KST: deviation recorded after output — the A–C partner metric is undefined
- **Problem:** the planned primary structural comparison 2 ("fraction of sites whose MFE partner is C") cannot be computed.
- **Why:** in the nearest-neighbour model used by ViennaRNA, A·C is not an allowed base pair, so an MFE structure never pairs A with C. The metric is 0 for every set and background site.
- **Handling:** reported as not evaluable, not as a null result. The other primary comparisons stand: paired probability, ΔΔG_ens and the inverted-Alu partner.
- **Not added:** no replacement metric (such as loop-context analysis), to respect the stopping rule.
