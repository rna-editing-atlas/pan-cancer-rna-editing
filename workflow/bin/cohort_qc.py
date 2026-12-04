#!/usr/bin/env python3
"""Cohort-level QC for a multi-cohort SA1 run (Q15–Q17, plus per-cohort summaries).

Q15 outliers: robust z of log(AEI) and log(HC A>G per 1e6 pairs) WITHIN cancer type (not pooled).
Q16 tumour/normal comparability: per matched pair, ratio of median site coverage (edited+ref) at union
     sites measurable in either member; PASS 0.5–2.
Q17 study effect: variance in logit(AEI) explained by study after cancer type + tumour/normal; estimable
     only where ≥ 2 studies share a cancer type (otherwise reported as 'confounded: 1 study per cancer').
Also: per-cancer AEI tumour vs normal (paired Wilcoxon) and per-cohort strandedness/depth table.
Usage: cohort_qc.py --metrics sample_metrics.tsv --sheet sheet.tsv --matrix editing_long.tsv.gz --out DIR
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--metrics", required=True); ap.add_argument("--sheet", required=True)
ap.add_argument("--matrix", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
m = pd.read_csv(a.metrics, sep="\t", low_memory=False)
sh = pd.read_csv(a.sheet, sep="\t")
m = m.merge(sh[["sample_id", "cohort"]].rename(columns={"sample_id": "sample"}), on="sample", how="left")
tn = m[m.tumor_normal.isin(["tumor", "normal"])].copy()

# Q15 within cancer
rows = []
for c, g in tn.groupby("cancer_type"):
    for col in ("AEI_pct", "hc_AG_per_1e6_pairs"):
        x = np.log(g[col].astype(float)); med = np.nanmedian(x); mad = 1.4826 * np.nanmedian(np.abs(x - med))
        for s, v in zip(g["sample"], x):
            z = (v - med) / mad if mad else np.nan
            rows.append({"gate": "Q15", "cancer_type": c, "sample": s, "metric": col, "robust_z": z,
                         "status": "NA" if pd.isna(z) else ("PASS" if abs(z) <= 3 else ("WARN" if abs(z) <= 4 else "FAIL"))})
q15 = pd.DataFrame(rows); q15.to_csv(out / "q15_outliers.tsv", sep="\t", index=False)

# Q16 pair coverage comparability
L = pd.read_csv(a.matrix, sep="\t", usecols=["site_id", "sample", "edited", "ref"])
L["er"] = L.edited.fillna(0) + L.ref.fillna(0)
med = L[L.er > 0].groupby("sample").er.median()
rows = []
for p, g in tn.groupby("patient_id"):
    t = g[g.tumor_normal == "tumor"]["sample"]; n = g[g.tumor_normal == "normal"]["sample"]
    if len(t) == 0 or len(n) == 0:
        continue
    r = med.get(t.iloc[0], np.nan) / med.get(n.iloc[0], np.nan)
    rows.append({"gate": "Q16", "patient_id": p, "cancer_type": g.cancer_type.iloc[0], "tumor": t.iloc[0], "normal": n.iloc[0],
                 "coverage_ratio_T_N": r, "status": "NA" if pd.isna(r) else ("PASS" if 0.5 <= r <= 2 else ("WARN" if 0.25 <= r <= 4 else "FAIL"))})
q16 = pd.DataFrame(rows); q16.to_csv(out / "q16_pair_coverage.tsv", sep="\t", index=False)

# Q17 study effect
tn["logit_aei"] = np.log(tn.AEI_pct / 100 / (1 - tn.AEI_pct / 100))
multi = tn.groupby("cancer_type").cohort.nunique()
est = tn[tn.cancer_type.isin(multi[multi >= 2].index)]
q17 = {"gate": "Q17"}
if len(est) >= 8 and est.cohort.nunique() >= 2:
    m0 = smf.ols("logit_aei ~ C(cancer_type) + C(tumor_normal)", est).fit()
    m1 = smf.ols("logit_aei ~ C(cancer_type) + C(tumor_normal) + C(cohort)", est).fit()
    r2 = m1.rsquared - m0.rsquared
    q17.update(n=len(est), cancers=",".join(sorted(est.cancer_type.unique())), study_partial_R2=r2,
               status="PASS" if r2 < 0.3 else ("WARN" if r2 < 0.5 else "FAIL"))
else:
    q17.update(n=len(est), status="confounded: 1 study per cancer type (cross-cancer comparisons are study-confounded)")
pd.DataFrame([q17]).to_csv(out / "q17_study_effect.tsv", sep="\t", index=False)

# per-cancer paired AEI
rows = []
for c, g in tn.groupby("cancer_type"):
    pr = g.pivot_table(index="patient_id", columns="tumor_normal", values="AEI_pct", aggfunc="first").dropna()
    if len(pr) >= 3:
        d = pr.tumor - pr.normal; w = stats.wilcoxon(d)
        rows.append({"cancer_type": c, "n_pairs": len(pr), "median_T": pr.tumor.median(), "median_N": pr.normal.median(),
                     "median_diff": d.median(), "frac_T_gt_N": float((d > 0).mean()), "wilcoxon_p": w.pvalue})
pd.DataFrame(rows).to_csv(out / "aei_tumour_vs_normal_newly_called.tsv", sep="\t", index=False)
coh = tn.groupby(["cohort", "cancer_type"]).agg(n=("sample", "size"), lib=("library_type", lambda x: ",".join(sorted(set(x.astype(str))))),
                                                 median_usable_pairs=("usable_read_pairs_after_filters", "median"),
                                                 median_AEI=("AEI_pct", "median"), median_AG_frac=("AG_fraction_all_hc_sites", "median")).reset_index()
coh.to_csv(out / "cohort_summary.tsv", sep="\t", index=False)
print(coh.round(3).to_string(index=False)); print(pd.DataFrame([q17]).to_string(index=False))
print("Q15 non-PASS:", int((q15.status != "PASS").sum()), "| Q16 non-PASS:", int((q16.status != "PASS").sum()))
print(pd.DataFrame(rows).round(4).to_string(index=False))
