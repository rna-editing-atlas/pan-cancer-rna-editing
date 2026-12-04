#!/usr/bin/env python3
"""D-062 C1 (annotation summary) and C2 (ADAR substrate evidence) for R172 / R420 / D591 against the GSE140343-testable
background (plan §4, amendment A2). Existing per-site resources only; no perturbation dataset is re-analysed.
Background = GSE140343 universe sites outside the 1,058 candidates with >=10 measurable pairs (as D-061 T1)."""
import numpy as np, pandas as pd
from scipy import stats as ss
import nlib as n
from nlib import fu, CAND, DECM

log = n.Log("n03"); t0 = n.now()
R = n.ROOT / "results"
T = pd.read_csv(n.OUT / "n00_candidate_sets.tsv.gz", sep="\t", index_col=0)
BG = pd.read_csv(n.V61 / "T1_background_effects.tsv.gz", sep="\t", index_col=0).index        # testable background (n >= 10)
ANN = pd.read_csv(n.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t",
                  usecols=["site_id", "region", "repeat_class", "recoding", "rediportal_known", "gene_name", "vep_Amino_acids"]).set_index("site_id")
r140 = pd.read_csv(n.V61 / "V1_site_results.tsv.gz", sep="\t", index_col=0).reindex(CAND.index)
SETS = {"R172": T.index[T.in_R172], "R420": T.index[T.in_R420], "D591": T.index[T.in_D591],
        "D591_testable_GSE140343": T.index[T.in_D591 & (r140.testability == "testable").to_numpy()], "background_testable": BG}
log("set_sizes", {k: len(x) for k, x in SETS.items()})

# ---------------------------------------------------------------------------------------------------------- C1
def cats(ids):
    a = ANN.reindex(ids)
    reg = a.region.where(a.region.isin(["CDS", "UTR3", "UTR5", "intron"]), "other/noncoding")
    rep = np.where(a.repeat_class == "Alu", "Alu", np.where(a.repeat_class == "nonrepetitive", "non-repetitive", "other repeat"))
    return pd.DataFrame({"region": reg.to_numpy(), "repeat": rep, "recoding": a.recoding.fillna(False).astype(bool).to_numpy(),
                         "rediportal": a.rediportal_known.fillna(False).astype(bool).to_numpy(),
                         "multi_gene": a.gene_name.fillna("").str.contains(";").to_numpy(), "no_gene": a.gene_name.isna().to_numpy()}, index=ids)
C = {k: cats(x) for k, x in SETS.items()}
rows = []
for var, levels in (("region", ["CDS", "UTR3", "UTR5", "intron", "other/noncoding"]), ("repeat", ["Alu", "other repeat", "non-repetitive"]),
                    ("recoding", [True]), ("rediportal", [True]), ("multi_gene", [True]), ("no_gene", [True])):
    for lv in levels:
        b = C["background_testable"][var] == lv
        for k in ("R172", "R420", "D591"):
            s = C[k][var] == lv
            tab = [[int(s.sum()), int((~s).sum())], [int(b.sum()), int((~b).sum())]]
            orr, p = ss.fisher_exact(tab)
            rows.append({"set": k, "variable": var, "level": str(lv), "n_set": int(s.sum()), "N_set": len(s), "frac_set": s.mean(),
                         "n_background": int(b.sum()), "N_background": len(b), "frac_background": b.mean(), "odds_ratio": orr, "fisher_p": p})
C1 = pd.DataFrame(rows); C1["bh_within_C1"] = fu.bh(C1.fisher_p.to_numpy())
C1.to_csv(n.OUT / "n03_C1_annotation_enrichment.tsv", sep="\t", index=False)
log("C1", C1[C1.bh_within_C1 < 0.05][["set", "variable", "level", "frac_set", "frac_background", "odds_ratio", "bh_within_C1"]].round(4).to_dict("records"))
rec = T[T.in_R420 & T.recoding.fillna(False).astype(bool)][["gene_name", "vep_Amino_acids", "region", "in_R172", "effect_discovery", "effect_GSE87340", "effect_GSE140343"]]
rec.to_csv(n.OUT / "n03_C1_recoding_R420.tsv", sep="\t"); log("C1_recoding_R420", rec.reset_index().round(3).to_dict("records"))
amb = T[(T.in_R420) & (ANN.reindex(T.index).gene_name.fillna("").str.contains(";").to_numpy() | ANN.reindex(T.index).gene_name.isna().to_numpy())]
amb[["gene_name", "region", "strand"]].to_csv(n.OUT / "n03_C1_ambiguous_gene_R420.tsv", sep="\t"); log("C1_ambiguous_gene_R420", len(amb))

# ---------------------------------------------------------------------------------------------------------- C2
pas = pd.read_csv(R / "adar2_external_2026-11-19/x03_pasmc_primary_site_stats.tsv.gz", sep="\t", index_col="site_id")
pcol = [c for c in pas.columns if c.startswith("A2_")]
hek = pd.read_csv(R / "adar1_integration_2026-11-20/y03_hek_agnostic_site_stats.tsv.gz", sep="\t", index_col="site_id")
b2 = pd.read_csv(R / "adar2_external_2026-11-19/x02_binding_per_site.tsv.gz", sep="\t", index_col="site_id")
b1 = pd.read_csv(R / "adar1_integration_2026-11-20/y04_binding_per_site.tsv.gz", sep="\t", index_col="site_id")
c7 = pd.read_csv(R / "luad_robustness_2026-11-20/q04_C7_gtex_sites.tsv.gz", sep="\t").drop_duplicates("site_id").set_index("site_id")
c8 = pd.read_csv(R / "luad_robustness_2026-11-20/q04_C8_gabay_adar_overexpression.tsv", sep="\t").set_index("site_id")
log("resource_columns", {"pasmc_A2": pcol, "hek_class_values": hek["class"].value_counts().to_dict()})
U = pd.Index(sorted(set().union(*[set(x) for x in SETS.values()])))
E = pd.DataFrame(index=U)
E["pasmc_A2_dlogit"] = pas.reindex(U)["A2_dlogit"]
E["pasmc_A2_fdr"] = pas.reindex(U)["A2_fdr_univ"]                       # universe-wide FDR (defined for background sites too)
E["adar2_exp_pasmc_weak"] = (E.pasmc_A2_fdr < 0.10) & (E.pasmc_A2_dlogit < 0)
E["gabay_ADAR2_gt_ADAR1"] = c8.reindex(U).eval("level_ADAR2_OE > level_ADAR1_OE")
E["adar2_experimental"] = E.adar2_exp_pasmc_weak | E.gabay_ADAR2_gt_ADAR1.fillna(False).astype(bool)
E["hek_class"] = hek.reindex(U)["class"]
H = hek.reindex(U)
E["hek_evaluable"] = E.hek_class.eq("informative")
E["adar1_experimental"] = E.hek_evaluable & (H.fdr_universe_informative < 0.05) & (H.delta_logit < 0)   # D-053 'responder_decrease' rule
E["adar2_binding"] = b2.reindex(U).binding_category.isin(["overlap", "proximal"])
B1 = b1.reindex(U)[["iclip_le50", "rip110_inside", "rip150_inside"]].astype("boolean").fillna(False).astype(bool)
E["adar1_binding"] = B1.any(axis=1)
E["gtex_rho_ADARB1"] = c7.reindex(U)["rho_ADARB1__all mapped tissues"]
E["indirect_ADARB1"] = E.gtex_rho_ADARB1 >= 0.5
cls = np.where(E.adar2_experimental & E.adar1_experimental, "both (experimental)",
      np.where(E.adar2_experimental, "ADAR2 experimental", np.where(E.adar1_experimental, "ADAR1 experimental",
      np.where(E.adar2_binding | E.adar1_binding, "binding only", np.where(E.indirect_ADARB1, "indirect only (GTEx ADARB1)", "unknown")))))
E["evidence_class"] = cls
E.to_csv(n.OUT / "n03_C2_site_evidence.tsv.gz", sep="\t", compression="gzip")
rows = []
# "adar2_experimental" (composite) is NOT tested against background: the Gabay C8 comparison exists only for candidate CDS sites (ascertainment)
for flag in ("adar2_exp_pasmc_weak", "adar1_experimental", "adar2_binding", "adar1_binding", "indirect_ADARB1"):
    for k in ("R172", "R420", "D591"):
        s = E.loc[SETS[k], flag].fillna(False).astype(bool); b = E.loc[SETS["background_testable"], flag].fillna(False).astype(bool)
        orr, p = ss.fisher_exact([[int(s.sum()), int((~s).sum())], [int(b.sum()), int((~b).sum())]])
        rows.append({"set": k, "evidence": flag, "n_set": int(s.sum()), "N_set": len(s), "n_background": int(b.sum()), "N_background": len(b),
                     "frac_set": s.mean(), "frac_background": b.mean(), "odds_ratio": orr, "fisher_p": p})
# evaluable-only view for HEK ADAR1 KO (most sites are not evaluable in HEK293)
for k in ("R172", "R420", "D591", "background_testable"):
    ev = E.loc[SETS[k], "hek_evaluable"]; rs = E.loc[SETS[k], "adar1_experimental"]
    rows.append({"set": k, "evidence": "HEK_ADAR1KO_responder_among_evaluable", "n_set": int(rs.sum()), "N_set": int(ev.sum()), "frac_set": rs.sum() / max(ev.sum(), 1)})
C2 = pd.DataFrame(rows); C2["bh_within_C2"] = np.nan; mk = C2.fisher_p.notna(); C2.loc[mk, "bh_within_C2"] = fu.bh(C2.loc[mk, "fisher_p"].to_numpy())
C2.to_csv(n.OUT / "n03_C2_evidence_enrichment.tsv", sep="\t", index=False)
dist = pd.DataFrame({k: E.loc[SETS[k], "evidence_class"].value_counts() for k in ("R172", "R420", "D591", "background_testable")}).fillna(0).astype(int)
dist.to_csv(n.OUT / "n03_C2_class_distribution.tsv", sep="\t")
log("C2", C2.round(4).to_dict("records")); log("C2_classes", dist.to_dict())
y6 = pd.read_csv(R / "adar1_integration_2026-11-20/y06_candidate_evidence_table.tsv", sep="\t", index_col="site_id")
cc = E.index.intersection(y6.index)
log("check_hek_rule_vs_D053", {"sites": len(cc), "agree": int((E.loc[cc, "adar1_experimental"] == y6.loc[cc, "hek_response"].eq("responder_decrease")).sum())})
log.save(); n.ledger("N03", "C1/C2", "n03_c1c2_annotation_adar.py", "done",
                     f"C1 BH<0.05 rows {int((C1.bh_within_C1 < 0.05).sum())}; R420 recoding {len(rec)}; C2 classes R420 {dist['R420'].to_dict()}",
                     "n03_*", started=t0)
