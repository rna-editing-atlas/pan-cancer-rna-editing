#!/usr/bin/env python3
"""D-062 C4: pre-specified ranking of R172 sites for discussion and targeted validation (plan §4 C4).
Eligibility: R172; not flagged (technical_concern, SNP-genotype or measurement-coupled flags, qlib FLAG); not a common dbSNP site;
median pair coverage >= 30 in both validation cohorts. Score = mean percentile rank of (i) median |effect| over discovery, GSE87340,
GSE140343; (ii) min over validation cohorts of the fraction of measurable pairs lower in tumour; (iii) median normal level over the
validation cohorts; (iv) min median coverage. Annotation (recoding, ADAR evidence class, REDIportal) is added after scoring.
The D-061 15-site panel is reported with D-062 ranks; it is not changed here."""
import sys
import numpy as np, pandas as pd
import nlib as n
from nlib import v, CAND

log = n.Log("n05"); t0 = n.now()
T = pd.read_csv(n.OUT / "n00_candidate_sets.tsv.gz", sep="\t", index_col=0)
sys.path.insert(0, str(n.ROOT / "revision_analyses/luad_robustness")); import qlib  # noqa: E402
FLAG = qlib.FLAG.reindex(CAND.index).fillna(False).astype(bool)
per = {}
for coh in ("GSE87340", "GSE140343"):
    co = v.CohortData(coh, sites=list(CAND.index))
    both = co.mt & co.mn; dy = co.dy()
    cov = np.where(both, (co.ct + co.cn) / 2, np.nan)
    per[coh] = pd.DataFrame({f"median_cov_{coh}": np.nanmedian(cov, 1), f"pairs_measurable_{coh}": both.sum(1),
                             f"frac_pairs_lower_{coh}": np.where(both.sum(1) > 0, (np.where(both, dy, np.nan) < 0).sum(1) / np.maximum(both.sum(1), 1), np.nan),
                             f"mean_level_N_{coh}": np.nanmean(np.where(co.mn, co.ln, np.nan), 1),
                             f"mean_level_T_{coh}": np.nanmean(np.where(co.mt, co.lt, np.nan), 1)}, index=co.sites)
P = T.join(per["GSE87340"]).join(per["GSE140343"])
P["flag_any"] = FLAG | P.technical_concern.fillna(False).astype(bool) | P.flag_snp_genotype_suspect.fillna(False).astype(bool) | P.flag_measurement_coupled_change.fillna(False).astype(bool)
P["eligible"] = P.in_R172 & ~P.flag_any & ~P.dbsnp157_common_maf001.fillna(False).astype(bool) & (P.median_cov_GSE87340 >= 30) & (P.median_cov_GSE140343 >= 30)
E = P[P.eligible].copy()
E["s_effect"] = E[["effect_discovery", "effect_GSE87340", "effect_GSE140343"]].abs().median(1)
E["s_consistency"] = E[["frac_pairs_lower_GSE87340", "frac_pairs_lower_GSE140343"]].min(1)
E["s_level"] = E[["mean_level_N_GSE87340", "mean_level_N_GSE140343"]].median(1)
E["s_coverage"] = E[["median_cov_GSE87340", "median_cov_GSE140343"]].min(1)
for c in ("s_effect", "s_consistency", "s_level", "s_coverage"): E["r_" + c[2:]] = E[c].rank(pct=True)
E["score"] = E[["r_effect", "r_consistency", "r_level", "r_coverage"]].mean(1); E = E.sort_values("score", ascending=False); E["rank"] = np.arange(1, len(E) + 1)
EV = pd.read_csv(n.OUT / "n03_C2_site_evidence.tsv.gz", sep="\t", index_col=0)
E = E.join(EV[["evidence_class", "gtex_rho_ADARB1", "adar1_experimental", "adar2_binding", "adar1_binding"]])
panel = pd.read_csv(n.ROOT / "results/second_cohort_validation/v03_targeted_panel.tsv", sep="\t").set_index("site_id")
E["in_D061_panel"] = E.index.isin(panel.index)
cols = ["rank", "score", "gene_name", "region", "vep_Amino_acids", "recoding", "repeat_class", "rediportal_known", "effect_discovery", "effect_GSE87340",
        "effect_GSE140343", "frac_pairs_lower_GSE87340", "frac_pairs_lower_GSE140343", "mean_level_N_GSE87340", "mean_level_N_GSE140343",
        "mean_level_T_GSE140343", "median_cov_GSE87340", "median_cov_GSE140343", "evidence_class", "gtex_rho_ADARB1", "in_D061_panel"]
E[cols].to_csv(n.OUT / "n05_C4_ranked_R172_eligible.tsv", sep="\t")
pr = pd.DataFrame({"gene": panel.gene_name, "role": panel.role, "in_R172": panel.index.isin(T.index[T.in_R172]),
                   "eligible_D062": panel.index.isin(E.index), "D062_rank": E["rank"].reindex(panel.index)})
pr.to_csv(n.OUT / "n05_C4_D061_panel_vs_D062.tsv", sep="\t")
log("eligibility", {"R172": int(P.in_R172.sum()), "flagged": int((P.in_R172 & P.flag_any).sum()),
                    "common_dbsnp": int((P.in_R172 & P.dbsnp157_common_maf001.fillna(False).astype(bool)).sum()),
                    "low_coverage": int((P.in_R172 & ~((P.median_cov_GSE87340 >= 30) & (P.median_cov_GSE140343 >= 30))).sum()), "eligible": len(E)})
log("top20", E.head(20)[["rank", "gene_name", "region", "vep_Amino_acids", "s_effect", "s_consistency", "s_level", "s_coverage", "evidence_class", "in_D061_panel"]].round(3).reset_index().to_dict("records"))
log("panel", pr.reset_index().to_dict("records"))
log.save(); n.ledger("N05", "C4", "n05_c4_candidates.py", "done", f"{len(E)} eligible of 172; panel sites in top 20: {int(E.head(20).in_D061_panel.sum())}/15",
                     "n05_C4_*.tsv", started=t0)
