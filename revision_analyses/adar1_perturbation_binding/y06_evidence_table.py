#!/usr/bin/env python3
"""y06: comprehensive evidence table for every predefined candidate (spec §11): all pan-cancer candidates (C1, 2,656)
and all LUAD cancer-level candidates (467 increases, 591 decreases). Source-level binding, perturbation testability and
effects, patient effects, literature level, and selection dependencies. BH for perturbation responses is computed
within the site's reporting set (priority S1 > S1n > SA > C1d_rep > L_inc_rep > L_dec_rep > other candidates).
Output: y06_candidate_evidence_table.tsv (+ column dictionary y06_columns.tsv)."""
import json
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
from ylib import OUT, R49

U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(OUT / "y00_universe_L.tsv.gz", sep="\t", index_col=0)
BD = pd.read_csv(OUT / "y04_binding_per_site.tsv.gz", sep="\t", index_col=0)
A = pd.read_csv(OUT / "y03_a549_stranded_site_stats.tsv.gz", sep="\t", index_col=0)
H = pd.read_csv(OUT / "y03_hek_agnostic_site_stats.tsv.gz", sep="\t", index_col=0)
r05 = pd.read_csv(R49 / "r05_hek_adar1ko.tsv.gz", sep="\t", index_col=0)
REPT = pd.read_csv(OUT.parent / "revision_2026-11-18_followup/a03_representative_eligible_loci.tsv", sep="\t", index_col=0)

ids = U.index[U.C1].union(L.index[L.L_inc | L.L_dec])
T = pd.DataFrame(index=ids); T.index.name = "site_id"
annc = ["chrom", "pos", "strand", "gene_name", "gene_id", "region", "repeat_class", "recoding", "vep_Consequence", "vep_Amino_acids", "vep_Protein_position", "rediportal_known",
        "pt_n_measurable", "pt_median_cov", "pt_level_normal", "pt_level_tumour"]
ann = pd.concat([U[annc], L.loc[~L.index.isin(U.index), annc]])
T = T.join(ann)
for c in ["C1", "S1", "S1n", "SA", "REP", "C1d", "C1d_rep"]:
    T[f"set_{c}"] = U[c].reindex(T.index).fillna(False).astype(bool)
for c in ["L_inc", "L_inc_rep", "L_dec", "L_dec_rep"]:
    T[f"set_{c}"] = L[c].reindex(T.index).fillna(False).astype(bool)
T["set_C1_increase"] = T.set_C1 & (U.disc_effect.reindex(T.index) > 0)
# patient effects
for c in ["disc_effect", "disc_se", "disc_p", "disc_fdr", "val_class", "val_pooled_effect", "val_pooled_fdr1", "val_cohorts_testable", "val_cohorts_nominal"]:
    T[f"pan_{c}"] = U[c].reindex(T.index)
for c in ["luad_effect", "luad_se", "luad_pairs", "luad_fdr", "luad_val_effect", "luad_val_fdr1", "luad_val_class"]:
    T[c] = L[c].reindex(T.index)
T["technical_concern"] = U.technical_concern.reindex(T.index); T["mapping_ambiguous"] = U.mapping_ambiguous.reindex(T.index)
# reporting set for within-set BH
prio = [("S1", "set_S1"), ("S1n", "set_S1n"), ("SA", "set_SA"), ("C1d_rep", "set_C1d_rep"), ("L_inc_rep", "set_L_inc_rep"), ("L_dec_rep", "set_L_dec_rep")]
T["reporting_set"] = "other_candidate"
for nm, col in reversed(prio): T.loc[T[col], "reporting_set"] = nm
def perturb(P, pre, a, b):
    P = P.reindex(T.index)
    T[f"{pre}_class"] = P["class"].fillna("not_in_pileup")
    for c in [f"level_{a}", f"level_{b}", f"meancov_{a}", f"meancov_{b}", f"n_{a}", f"n_{b}", "baseline_pair", "delta_level", "delta_logit", "se", "p", "fdr_universe_informative"]:
        T[f"{pre}_{c}"] = P[c]
    T[f"{pre}_delta_logit_lo95"] = P.delta_logit - 1.96 * P.se; T[f"{pre}_delta_logit_hi95"] = P.delta_logit + 1.96 * P.se
    T[f"{pre}_fdr_set"] = np.nan
    for nm in T.reporting_set.unique():
        m = (T.reporting_set == nm) & (T[f"{pre}_class"] == "informative") & T[f"{pre}_p"].notna()
        if m.sum(): T.loc[m, f"{pre}_fdr_set"] = multipletests(T.loc[m, f"{pre}_p"], method="fdr_bh")[1]
    inf = T[f"{pre}_class"] == "informative"
    T[f"{pre}_response"] = np.where(~inf, T[f"{pre}_class"], np.where((T[f"{pre}_fdr_set"] < 0.10) & (T[f"{pre}_delta_logit"] < 0), "responder_decrease",
                                    np.where((T[f"{pre}_fdr_set"] < 0.10) & (T[f"{pre}_delta_logit"] > 0), "opposite_increase", "adequately_measured_nonresponse")))
perturb(A, "a549", "control", "siADAR1")
T["a549_technical_concern_strand_ambiguous"] = A.technical_concern_strand_ambiguous.reindex(T.index)
perturb(H, "hek", "WT", "KO")
T["hek_threshold_class_D049_original"] = r05.hek_ko_class.reindex(T.index)
T["hek_threshold_class_recomputed"] = H.hek_ko_class_threshold.reindex(T.index)
T["hek_threshold_ko_over_wt_D049"] = r05.hek_ko_over_wt.reindex(T.index)
# binding (source level)
bc = ["evaluable_hg19", "clip_d", "clip_category", "clip_overlap", "clip_le100", "clip_le1000", "clip_gene", "iclip_d", "iclip_category", "iclip_le10", "iclip_le50", "iclip_le200",
      "iclip_gene", "iclipGFP_le50", "iclipSMI_le50", "rip110_d", "rip110_category", "rip110_inside", "rip110_inside_le10kb", "rip110_gene", "rip150_d", "rip150_category",
      "rip150_inside", "rip150_inside_le10kb", "rip150_gene", "hpa_u87_ntpm", "hpa_hek293_ntpm", "detect_u87_gene", "host_gene_length"]
T = T.join(BD[bc])
T["hek293_detectable_site"] = H.hek_wt_pooled_cov.reindex(T.index).fillna(0) >= 10
i110 = T.rip110_inside.fillna(False).astype(bool); i150 = T.rip150_inside.fillna(False).astype(bool)
T["rip_isoform_pattern_descriptive"] = np.select([i110 & i150, i110, i150], ["inside_p110_and_p150_peaks", "inside_p110_peak_only", "inside_p150_peak_only"], "inside_neither")
T["crosslink_support_any"] = (T.clip_overlap.fillna(False).astype(bool) | T.iclip_le50.fillna(False).astype(bool))
T["crosslink_support_both"] = (T.clip_overlap.fillna(False).astype(bool) & T.iclip_le50.fillna(False).astype(bool))
# literature (spec §9): F11R, Almeric et al. 2025 (Table S3 hg19 positions lifted uniquely; RT-PCR amplicon placed by primer search)
lit = pd.read_csv(OUT / "y08_literature_F11R.tsv", sep="\t")
T["literature_level"] = ""; T["literature_note"] = ""
ex = set(lit.loc[lit.hg38_site_id.notna(), "hg38_site_id"])
for s in T.index:
    if s in ex:
        T.loc[s, "literature_level"] = "exact_same_editing_coordinate"
        T.loc[s, "literature_note"] = "Almeric 2025 (MCF7): amplicon-confirmed site (Table S3); ADAR1 knockdown lowered F11R editing (per-site values not in text); ADAR1 RIP-PCR on oligo-dT cDNA = transcript level"
amp_lo, amp_hi = 160995276, 160996904
m = (T.chrom == "chr1") & (T.pos.between(amp_lo, amp_hi)) & (T.strand == "-") & (T.literature_level == "")
T.loc[m, "literature_level"] = "overlapping_assayed_region"; T.loc[m, "literature_note"] = "inside Almeric 2025 F11R RT-PCR amplicon (GRCh38 chr1:160995276-160996904)"
m = (T.gene_name.fillna("").str.split(";").apply(lambda g: "F11R" in g)) & (T.literature_level == "")
T.loc[m, "literature_level"] = "same_gene_only"; T.loc[m, "literature_note"] = "F11R 3'UTR studied in Almeric 2025, site outside the assayed amplicon"
# selection dependencies and limitations
dep = []
for s, r in T.iterrows():
    d = []
    if r.set_REP: d.append("REP rule excluded HEK293T ADAR1-KO-persistent sites: HEK293T KO result not independent")
    if r.set_SA: d.append("Shortlist A: patient replication + technical flags + |dlevel|>=0.05 (no external data)")
    if r.set_S1: d.append("S1: patient discovery + replication only")
    if bool(r.technical_concern) is True: d.append("technical concern (genotype-suspect or measurement-coupled)")
    if bool(r.mapping_ambiguous) is True: d.append("mapping-ambiguous")
    if r.a549_technical_concern_strand_ambiguous is True: d.append("A549: overlapping antisense genes (strand-ambiguous region)")
    if r.evaluable_hg19 is False: d.append("not evaluable in hg19-based binding data (no unique liftover)")
    dep.append("; ".join(d))
T["selection_dependencies_and_limitations"] = dep
T["rep_locus_context"] = REPT.context.reindex(T.index).where(T.set_REP, "")
T.to_csv(OUT / "y06_candidate_evidence_table.tsv", sep="\t")
desc = {"set_*": "membership in predefined sets (spec §4.2)", "pan_*": "pan-cancer discovery (M0 meta) and D-051 validation", "luad_*": "LUAD per-cancer discovery and validation",
        "a549_*": "A549 siADAR1 vs control (GSE147487; transcript-strand pileup); class/response per spec §6.1; fdr_set = BH within reporting_set",
        "hek_*": "HEK293T ADAR1-KO vs WT (GSE99249); moderated contrast; threshold classes are D-049 rules, not tests",
        "clip_*": "GSE55361 ADAR1 CLIP (U87MG, endogenous; hg19->GRCh38)", "iclip_*": "GSE230844 ADAR1 iCLIP CITS (HEK293, endogenous; hg19->GRCh38); GFP/SMI = specificity checks",
        "rip110_*/rip150_*": "GSE188937 FLAG-ADAR1 p110/p150 RIP peaks (HEK293, overexpressed; GRCh38) - association, not crosslink-precise",
        "rip_isoform_pattern_descriptive": "descriptive only; no isoform-preference inference", "literature_*": "spec §9 evidence levels",
        "hpa_*": "HPA cell-line nTPM of the host gene (detectability)", "pt_*": "patient discovery libraries: measurable count, median coverage, mean levels"}
pd.Series(desc).to_csv(OUT / "y06_columns.tsv", sep="\t", header=["description"])
print(T.shape); print(T.reporting_set.value_counts().to_dict())
for pre in ("a549", "hek"):
    print(pre, pd.crosstab(T.reporting_set, T[f"{pre}_response"]).to_string())
print(T.literature_level.value_counts().to_dict())
