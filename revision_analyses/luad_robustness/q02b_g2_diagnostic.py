#!/usr/bin/env python3
"""D-057 amendment A1 (post hoc, label X): why do some G2 covariate sets lose replication? SE ratio, attenuation vs uncertainty,
covariate collinearity and R² of tumour status. Validation LUAD only. Recomputes the per-library global covariates of q02 and saves them."""
import copy, warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
import statsmodels.api as sm
import qlib as q
from qlib import fu, CAND, DECM, LU, OUT, UNIV, rep, cstats
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q02b"); t1 = q.now()
co = fu.Cohort("validation", "LUAD", sites=list(CAND.index)); P = co.pairs; smp = list(P.tumour) + list(P.normal)
st = pd.read_csv(q.MAT["validation"] / "sites.tsv", sep="\t", usecols=["site_id", "chrom"])
ANN = pd.read_csv(q.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class"]).set_index("site_id")
ALLC = set(pd.read_parquet(q.D / "processed/reassessment_2026-11-18/gate3b_level.parquet", columns=[]).index)
er = np.clip(np.nan_to_num(pq.read_table(q.MAT["validation"] / "er_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)), 0, None)
ed = np.clip(np.nan_to_num(pq.read_table(q.MAT["validation"] / "edited_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)), 0, None)
alu = ANN.repeat_class.reindex(st.site_id).to_numpy() == "Alu"; chrom = st.chrom.to_numpy(); uch = pd.unique(chrom)
se_ = {c: ed[alu & (chrom == c)].sum(0) for c in uch}; sc_ = {c: er[alu & (chrom == c)].sum(0) for c in uch}; te = sum(se_.values()); tc = sum(sc_.values())
loco = pd.DataFrame({c: 100 * (te - se_[c]) / np.maximum(tc - sc_[c], 1) for c in uch}, index=smp)
nonc = ~st.site_id.isin(ALLC).to_numpy(); meas = er >= 20
lco = pd.Series(100 * np.where(meas & nonc[:, None], ed, 0).sum(0) / np.maximum(np.where(meas & nonc[:, None], er, 0).sum(0), 1), index=smp)
del er, ed
cv = pd.read_csv(q.D / "processed/validation/expression/covariates.tsv", sep="\t").set_index("sample")
ms = pd.read_csv(q.MAT["validation"] / "matrix_summary.tsv", sep="\t").set_index("sample").measurable
g = cv.loc[smp, ["AEI_pct", "ADAR_log2cpm", "log10_pairs", "dup_fraction"]].copy(); g["leave_candidates_out_index"] = lco; g["log10_measurable_sites"] = np.log10(ms.loc[smp])
g["LOCO_Alu_index_mean_over_chromosomes"] = loco.mean(1); g["pooled_Alu_index_all_chromosomes"] = 100 * te / np.maximum(tc, 1)
g.assign(tumour_normal=["tumour"] * len(P) + ["normal"] * len(P)).to_csv(OUT / "q02b_validation_library_covariates.tsv", sep="\t")
d = pd.DataFrame(g.loc[P.tumour].to_numpy() - g.loc[P.normal].to_numpy(), columns=g.columns)
log("within_patient_difference_spearman", d.corr("spearman").round(3).to_dict())
log("within_patient_difference_median", d.median().round(4).to_dict())
SETS = {"primary": ["AEI_pct", "ADAR_log2cpm", "log10_pairs"], "(a)": ["AEI_pct"], "(b)": ["ADAR_log2cpm"], "(c)": ["log10_pairs"],
        "(e)": ["leave_candidates_out_index", "ADAR_log2cpm", "log10_pairs"], "(f)": ["AEI_pct", "ADAR_log2cpm", "log10_pairs", "log10_measurable_sites", "dup_fraction"]}
s0 = cstats(co, "M0"); r0 = rep(s0); rows = []
y_t = np.r_[np.ones(len(P)), np.zeros(len(P))]


def loco_pd_pr(est):
    chs = LU.chrom.reindex(co.sites).to_numpy(); out = []
    for ch in pd.unique(chs):
        m = chs == ch; cc = copy.copy(co)
        for k in ("lt", "ln", "ct", "cn", "mt", "mn", "yt", "yn"): setattr(cc, k, getattr(co, k)[m])
        Xt = np.column_stack([loco.loc[P.tumour, ch], g.loc[P.tumour, ["ADAR_log2cpm", "log10_pairs"]]]); Xn = np.column_stack([loco.loc[P.normal, ch], g.loc[P.normal, ["ADAR_log2cpm", "log10_pairs"]]])
        s = fu.stats_pd(cc.dy(), Xt - Xn) if est == "PD" else fu.stats_pr(cc.yt, cc.yn, Xt, Xn); s.index = co.sites[m]; out.append(s)
    return pd.concat(out).reindex(co.sites)


for est in ("PD", "PR"):
    for nm, cols in list(SETS.items()) + [("(d)", None)]:
        if cols is None:
            s = loco_pd_pr(est); cols_r2 = ["LOCO_Alu_index_mean_over_chromosomes", "ADAR_log2cpm", "log10_pairs"]
        else:
            Xt, Xn = g.loc[P.tumour, cols].to_numpy(float), g.loc[P.normal, cols].to_numpy(float)
            s = fu.stats_pd(co.dy(), Xt - Xn) if est == "PD" else fu.stats_pr(co.yt, co.yn, Xt, Xn); s.index = co.sites; cols_r2 = cols
        s.loc[~UNIV["PD1" if est == "PD" else "M1"], ["effect", "se", "n"]] = np.nan
        rr = rep(s); r = (s.effect / s0.effect).to_numpy(); k = (s.se / s0.se).to_numpy()
        lost = r0.replicated.to_numpy() & ~rr.replicated.to_numpy() & DECM; att = np.log(1 / np.clip(r, 1e-9, None)) >= np.log(k)
        X = sm.add_constant(g[cols_r2].to_numpy(float)); r2 = sm.OLS(y_t, X).fit().rsquared
        rows.append({"estimator": est, "covariates": nm, "replicated_decreases": int((rr.replicated.to_numpy() & DECM).sum()), "median_retention": float(np.nanmedian(r[DECM])),
                     "median_se_ratio": float(np.nanmedian(k[DECM])), "lost": int(lost.sum()), "lost_attenuation_dominant": int((lost & att).sum()),
                     "lost_uncertainty_dominant": int((lost & ~att).sum()), "r2_tumour_status_on_covariates": float(r2)})
DG = pd.DataFrame(rows); DG.to_csv(OUT / "q02b_G2_diagnostic.tsv", sep="\t", index=False); log("diagnostic", DG.round(3).to_dict("records"))
q.ledger("G2-A1", "X (post hoc)", "q02b_g2_diagnostic.py", "done", "; ".join(f"{r.estimator} {r.covariates}: rep {r.replicated_decreases}, ret {r.median_retention:.2f}, SE ratio {r.median_se_ratio:.2f}, lost {r.lost} ({r.lost_attenuation_dominant} att/{r.lost_uncertainty_dominant} unc), R2 {r.r2_tumour_status_on_covariates:.2f}" for r in DG.itertuples()),
         "q02b_*.tsv", started=t1)
log.save()
