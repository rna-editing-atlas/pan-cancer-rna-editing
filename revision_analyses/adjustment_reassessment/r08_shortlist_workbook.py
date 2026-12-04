#!/usr/bin/env python3
"""Step 8: evidence-based shortlist (TSV) and a review workbook (XLSX) with a legend sheet."""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/adjustment_reassessment"
T = pd.read_csv(OUT / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0)
T2 = pd.read_csv(OUT / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t", index_col=0)
keep = ["shortlist", "rank", "focus_subset", "lost_after_adjustment", "gene_name", "chrom", "pos", "strand", "region", "vep_Consequence", "vep_Amino_acids",
        "vep_Protein_position", "repeat_class", "rediportal_known", "M0_k", "cancers_tested", "disc_pairs_measurable", "disc_median_cov", "disc_mean_level_tumour",
        "disc_mean_level_normal", "disc_dfrac_pooled", "M0_effect", "M0_se", "M0_p", "M0_fdr", "M0_I2", "M0_loco_max_p", "M1_effect", "M1_se", "M1_fdr_cu",
        "M1_retention", "M1_se_ratio", "M1_dominant", "PD1_effect", "PD1_se", "PD1_fdr_cu", "PD1_retention", "PD1_se_ratio", "PD1_dominant", "M5_fdr_cu",
        "PD5_fdr_cu", "M0v_val_class", "M0v_val_cohorts_testable", "M0v_val_cohorts_nominal", "M0v_val_pooled_effect", "M0v_val_pooled_p1",
        "M0v_val_pooled_fdr1", "val_dfrac_pooled", "M1v_val_class", "PD1v_val_class", "assoc_rho_dAEI", "assoc_rho_dADAR1", "assoc_rho_dADARB1",
        "assoc_rho_dIMM", "assoc_rho_dSTRO", "hek_ko_class", "hek_ko_over_wt", "flag_snp_genotype_suspect", "flag_measurement_coupled_change",
        "info_depth_attenuated", "info_low_coverage", "disc_per_cancer"]
S = T[T.shortlist.isin(["A", "B"])][keep].sort_values("rank")
S.to_csv(OUT / "shortlist_A_B_pan_cancer.tsv", sep="\t")
k2 = ["cancer", "gene_name", "chrom", "pos", "strand", "region", "vep_Consequence", "vep_Amino_acids", "repeat_class", "rediportal_known", "disc_pairs",
      "disc_mean_level_tumour", "disc_mean_level_normal", "disc_dfrac", "disc_effect", "disc_se", "disc_fdr_within_cancer", "in_meta_universe", "M0_meta_fdr",
      "val_n", "val_effect", "val_se", "val_p1", "val_fdr1", "val_class", "val_dfrac", "assoc_rho_dAEI", "assoc_rho_dADAR1", "assoc_rho_dADARB1", "assoc_rho_dSTRO",
      "hek_ko_class", "technical_concern"]
S2 = T2[T2.shortlist_C][k2].sort_values(["cancer", "val_p1"])
S2.to_csv(OUT / "shortlist_C_cancer_specific.tsv", sep="\t")
legend = pd.DataFrame({"item": [
    "Purpose", "Criteria", "C1", "C2", "shortlist A", "shortlist B", "shortlist C", "focus_subset", "M0 / M1 / PD1", "M5 / PD5", "*_fdr_cu",
    "*_retention / *_se_ratio", "*_dominant", "val_class", "assoc_rho_d*", "hek_ko_class", "flags", "dfrac", "Status"],
    "definition": [
    "Reassessment of adjustment and overlooked candidates (2026-11-18); not part of the frozen D-047 results or the master manuscript.",
    "docs/reassessment/2026-11-18_adjustment-reassessment/00_prespecified_criteria.md (committed e458c3f before outcomes).",
    "2,656 sites with unadjusted random-effects meta FDR < 0.05 (23,241 tested; 7 discovery cancers).",
    "Cancer-specific: per-cancer unadjusted FDR < 0.05, not in C1 (4,641 sites; 5,097 site–cancer rows).",
    "C1, validation strong/fdr, no technical concern, |pooled Δfraction| ≥ 0.05.",
    "C1, validation nominal only, no technical concern, |Δfraction| ≥ 0.05.",
    "C2 in HNSC/KIRC/LIHC/LUAD, matched-cohort validation FDR < 0.05, no technical concern, |Δfraction| ≥ 0.05.",
    "Shortlist A sites with common-universe FDR ≥ 0.05 under M1 or PD1 (lost after ADAR-related adjustment).",
    "Unadjusted; pooled-residual AEI+ADAR1+depth (pre-specified); paired-difference ΔAEI+ΔADAR1+Δdepth.",
    "As M1 / PD1 plus ADARB1.",
    "BH-FDR recomputed within the 23,229-site common universe.",
    "Adjusted / unadjusted meta effect; adjusted / unadjusted meta SE.",
    "Share of the loss in |z| due to effect attenuation (ln 1/r) vs SE inflation (ln κ); ≥ 0.5 → attenuation-dominant.",
    "strong: pooled one-sided FDR < 0.05 and ≥2 cohorts nominal; fdr; nominal; direction; opposite; not_testable (never a failure).",
    "Pooled (Fisher z, weight n − 3) Spearman correlation of within-patient Δediting (logit) with Δcovariate across pairs.",
    "HEK293T GSE99249: ADAR1_dependent (KO ≤ 20% of WT), persistent_in_KO, unedited_in_WT, not_covered. Cell-line annotation only.",
    "technical_concern = SNP/genotype-suspect OR (differential measurability AND coverage coupling); see criteria §7.",
    "Editing-fraction difference, tumour − normal (pair-weighted over cancers).",
    "Associations only; no causal claim; editing fraction ≠ number of edited molecules."]})
with pd.ExcelWriter(OUT / "reassessment_candidates.xlsx") as xw:
    legend.to_excel(xw, "legend", index=False)
    S.to_excel(xw, "shortlist_A_B")
    S2.to_excel(xw, "shortlist_C")
    T[keep].sort_values(["rank", "M0_p"]).to_excel(xw, "all_C1_and_adjusted")
print(len(S), len(S2))
