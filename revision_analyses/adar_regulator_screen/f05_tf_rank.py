#!/usr/bin/env python3
"""D-059 Phase 2 ranking by the pre-specified tiers (plan 'Ranking'); produces the candidate evidence table."""
import numpy as np, pandas as pd
import flib as f

t0 = f.now(); log = f.Log("f05")
D1 = pd.read_csv(f.OUT / "f01_D1_discovery_tcga.tsv.gz", sep="\t")
W = pd.read_csv(f.OUT / "f02_validation_bulk.tsv.gz", sep="\t")
V = pd.read_csv(f.OUT / "f03_celltype_validation.tsv.gz", sep="\t")
S = pd.read_csv(f.OUT / "f03_celltype_support_summary.tsv", sep="\t")
RG = pd.read_csv(f.OUT / "f04_regulatory_evidence.tsv.gz", sep="\t")
D2 = pd.read_csv(f.OUT / "f01_D2_tumour_normal_tcga.tsv", sep="\t")

V["supports_ePC3"] = (np.sign(V.prho_ePC3) == V.disc_sign) & (V.p_ePC3 < 0.05) & (V.target_frac_ge10 >= 0.8)
Se = V.groupby(["target", "tf"]).supports_ePC3.sum().rename("celltypes_support_ePC3").reset_index()
T = D1[["target", "tf", "beta", "se", "p", "fdr", "candidate", "beta_K0", "fdr_K0", "prho", "tf_TN_log2fc", "tf_TN_fdr"]].rename(
    columns={"beta": "disc_beta", "se": "disc_se", "p": "disc_p", "fdr": "disc_fdr", "candidate": "disc_candidate", "prho": "disc_prho"})
T = T.merge(W[["target", "tf", "beta_V1", "p_V1", "beta_V2", "p_V2", "meta_beta", "meta_p", "meta_q_candidates", "same_sign_both", "replicated",
               "beta_paired_V1", "p_paired_V1", "beta_paired_V2", "p_paired_V2"]], on=["target", "tf"], how="left")
T = T.merge(S, on=["target", "tf"], how="left").merge(Se, on=["target", "tf"], how="left")
T = T.merge(RG[["target", "tf", "collectri", "trrust", "R1_database", "R2_chip", "R2_assayed", "clusters", "cell_types", "frac_all_promoters_bound",
                "ubiquitous_flag", "R3_motif", "R3_has_motif", "motifs", "R4_assessable", "regulon_targets", "act_beta", "act_p", "act_fdr", "act_beta_K0", "act_p_K0"]],
            on=["target", "tf"], how="left")
for c in ("replicated", "same_sign_both", "R1_database", "R2_chip", "R3_motif", "R2_assayed", "R3_has_motif", "R4_assessable", "ubiquitous_flag"):
    T[c] = T[c].fillna(False).astype(bool)
T["celltypes_support"] = T.celltypes_support.fillna(0).astype(int)
T["R4_concordant"] = T.R4_assessable & (T.act_p < 0.05) & (np.sign(T.act_beta) == np.sign(T.disc_beta))
T["celltype_support_any"] = T.celltypes_support > 0
T["tier"] = np.select([T.disc_candidate & T.replicated & T.R4_concordant & (T.R1_database | T.R2_chip),
                       T.disc_candidate & T.replicated,
                       T.disc_candidate | T.R1_database],
                      ["Tier 1", "Tier 2", "Tier 3"], default="none")
T["evidence_types"] = T[["R1_database", "R2_chip", "R3_motif", "R4_concordant", "celltype_support_any"]].sum(1)
T["is_ifn_set"] = T.tf.isin(f.IFN_SET) & (T.target == "ADAR")
T = T.sort_values(["target", "tier", "evidence_types", "celltypes_support", "disc_beta"], ascending=[True, True, False, False, False],
                  key=lambda s: s.abs() if s.name == "disc_beta" else s)
T["rank_within_target"] = T.groupby("target").cumcount() + 1
T["direction_TN"] = np.where(T.tf_TN_log2fc > 0, "higher in tumour", "lower in tumour")
keep = T[(T.tier != "none") | T.is_ifn_set]
keep.to_csv(f.OUT / "f05_tf_candidate_table.tsv", sep="\t", index=False)
T.to_csv(f.OUT / "f05_tf_all.tsv.gz", sep="\t", index=False, compression="gzip")
summ = {g: keep[keep.target == g].tier.value_counts().to_dict() for g in f.TARGETS}
log("tiers", summ)
for g in f.TARGETS:
    log(f"top_{g}", keep[(keep.target == g) & keep.tier.isin(["Tier 1", "Tier 2"])].head(15)[
        ["tf", "tier", "disc_beta", "meta_beta", "evidence_types", "celltypes_support", "celltypes_support_ePC3", "R1_database", "R2_chip", "ubiquitous_flag", "R3_motif", "R4_concordant", "direction_TN"]].round(3).to_dict("records"))
log("IFN", keep[keep.is_ifn_set][["tf", "tier", "disc_beta", "beta_K0", "replicated", "celltypes_support", "R1_database", "R2_chip", "R4_concordant", "direction_TN"]].round(3).to_dict("records"))
log("ADARB1_tier3", keep[(keep.target == "ADARB1")][["tf", "tier", "disc_beta", "replicated", "celltypes_support", "R1_database", "R2_chip", "R4_concordant", "direction_TN"]].round(3).to_dict("records"))
log.save()
f.ledger("F05", "Phase 2 tiering (pre-specified)", "f05_tf_rank.py", "done", "; ".join(f"{g}: {summ[g]}" for g in f.TARGETS),
         "f05_tf_candidate_table.tsv; f05_tf_all.tsv.gz", started=t0)
