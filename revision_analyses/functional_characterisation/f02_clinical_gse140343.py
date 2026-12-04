#!/usr/bin/env python3
"""D-063 amendment A3: GSE140343 clinical associations of the unchanged tumour hypoediting score (R172) using
Xu 2020 Table S1. Exploratory; replication test of the GSE40419 smoking association; no survival."""
import numpy as np, pandas as pd, scipy.stats as ss
import statsmodels.api as sm
import dlib as d

log = d.Log("f02"); t0 = d.now()
S_, *_ = d.n.frozen_sets(); R172 = list(S_["R172"])

# score() and fit() copied verbatim from f01_clinical.py (unchanged definitions)
def score(c):
    co = d.v.CohortData(c, sites=R172)
    tum = list(dict.fromkeys(co.pairs.tumour))
    idx = [list(co.pairs.tumour).index(t) for t in tum]
    yt = co.yt[:, idx]; meas = np.isfinite(yt)
    frac = meas.mean(0); sc = np.where(frac >= 0.5, np.nanmean(yt, axis=0), np.nan)
    df = pd.DataFrame({"sample": tum, "patient": co.patients[idx], "score": sc, "frac_measurable": frac,
                       "AEI": co.cov_t.AEI_pct.to_numpy(float)[idx], "log10_pairs": co.cov_t.log10_pairs.to_numpy(float)[idx]})
    return df


def fit(df, var):
    o = df[[var, "score", "AEI", "log10_pairs"]].dropna()
    X = sm.add_constant(o[[var, "AEI", "log10_pairs"]].astype(float)); m = sm.OLS(o.score, X).fit()
    ci = m.conf_int().loc[var].tolist()
    return {"n": int(len(o)), "n_group1": int(o[var].sum()), "beta": float(m.params[var]), "ci95": ci, "p": float(m.pvalues[var])}


X = pd.read_excel(d.v.D / "external/xu2020_d063/xu2020_cell_mmc1.xlsx", sheet_name="Table S1A")
X = X[X["RNA-Seq"].notna()].copy()
X["patient"] = "GSE140343_P0" + X.iloc[:, 0].astype(str).str.replace("LADC_", "", regex=False).str.zfill(2)
X["patient"] = X.patient.str.replace(r"P0(\d{3})$", r"P\1", regex=True)
s = score("GSE140343")
s = s.merge(X, on="patient", how="left")
log("mapping", {"tumours": len(s), "mapped": int(s["Sample ID"].notna().sum())})
s["ever_smoker"] = s["Smoke Status (0:Non-smoker; 1:Smoker)"].astype(float)
st = s["Tumor stage(A/B)"].astype(str).str.upper().str.strip()
s["stage_II_plus"] = np.where(st.str.match(r"^I[AB]?\d*$|^I$|^IA\d?$|^IB$"), 0.0, np.where(st.str.match(r"^(II|III|IV)"), 1.0, np.nan))
for g in ("EGFR", "KRAS", "TP53"): s[f"{g}_mut"] = s[f"{g} mut (0:no; 1:yes)"].astype(float)
for c, nm in (("Tumor purity (%)", "purity"), ("Stroma (%)", "stroma"), ("Immune cells (%)", "immune")): s[nm] = pd.to_numeric(s[c], errors="coerce")
log("stage_values", s["Tumor stage(A/B)"].value_counts(dropna=False).to_dict())
log("missingness", {k: int(s[k].isna().sum()) for k in ("ever_smoker", "stage_II_plus", "EGFR_mut", "KRAS_mut", "TP53_mut", "purity", "stroma", "immune", "score")})
out = {"smoking_replication": fit(s, "ever_smoker")}
import json
disc = json.load(open(d.OUT / "f01_log.json"))["F_results"]["GSE40419_smoking"]
r = out["smoking_replication"]; r["discovery_beta"] = disc["beta"]
r["replicated"] = bool(np.sign(r["beta"]) == np.sign(disc["beta"]) and r["p"] < 0.05)
fam = {}
for v in ("stage_II_plus", "EGFR_mut", "KRAS_mut", "TP53_mut", "purity", "stroma", "immune"): fam[f"score~{v}"] = fit(s, v)
# composition check: per-patient mean delta logit over measurable R172 sites
S_, *_ = d.n.frozen_sets()
co = d.v.CohortData("GSE140343", sites=list(S_["R172"]))
pm = pd.Series(np.nanmean(co.dy(), axis=0), index=co.patients).groupby(level=0).mean()
s["mean_dlogit_R172"] = s.patient.map(pm)
for v in ("purity", "stroma", "immune"):
    o = s[["mean_dlogit_R172", v]].dropna(); rho, p = ss.spearmanr(o.mean_dlogit_R172, o[v])
    fam[f"delta~{v}"] = {"n": len(o), "rho": float(rho), "p": float(p)}
_p = np.array([x["p"] for x in fam.values()], float); _q = np.full(len(_p), np.nan); _o = np.isfinite(_p)
_q[_o] = ss.false_discovery_control(_p[_o])   # untestable (constant/degenerate) variables carry NaN and are not counted
for (k, x), qq in zip(fam.items(), _q): x["bh"] = float(qq)
out["exploratory_family"] = fam
log("F2_results", out)
s.drop(columns=[c for c in s.columns if "Date" in c or c.startswith("重命名")], errors="ignore").to_csv(d.OUT / "f02_GSE140343_scores.tsv", sep="\t", index=False)
log.save()
d.ledger("F2", "E (amendment A3)", "f02_clinical_gse140343.py", "done",
         f"smoking replication beta {r['beta']:.3f} (disc {disc['beta']:.3f}) p={r['p']:.3g} replicated={r['replicated']}; "
         + "; ".join(f"{k} p={x['p']:.3g} bh={x['bh']:.3g}" for k, x in fam.items()), "f02_*", started=t0)
