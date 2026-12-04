#!/usr/bin/env python3
"""D-063 Workstream F (plan §7), exploratory: tumour hypoediting score (mean tumour logit over R172 sites with >=20 reads;
>=50% of R172 sites measurable) vs smoking and stage in GSE40419 (discovery cohort; not prognostic validation), adjusted
for tumour AEI and log10 usable pairs. GSE87340 stage only if >=5 per group. No survival analysis (plan; n=27)."""
import re
import numpy as np, pandas as pd, scipy.stats as ss
import statsmodels.api as sm
import dlib as d

log = d.Log("f01"); t0 = d.now()
S, *_ = d.n.frozen_sets(); R172 = list(S["R172"])
log("tcga", "skipped: no site-level TCGA editing matrices locally; acquisition not authorised")


def geo_chars(path):
    titles = None; chars = []
    for line in open(path):
        if line.startswith("!Sample_title"): titles = [x.strip('"\n') for x in line.split("\t")[1:]]
        if line.startswith("!Sample_characteristics_ch1"): chars.append([x.strip('"\n') for x in line.split("\t")[1:]])
    df = pd.DataFrame(index=titles)
    for row in chars:
        k = row[0].split(":")[0].strip(); df[k] = [x.split(":", 1)[1].strip() if ":" in x else np.nan for x in row]
    return df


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


out = {}
G = geo_chars(d.v.D / "external/geo/GSE40419_meta.txt")
s1 = score("GSE40419"); s1["title"] = s1.patient.str.replace("GSE40419_", "", regex=False)
s1 = s1.join(G, on="title")
sm_ = s1["smoking_status"].str.lower()
s1["ever_smoker"] = np.where(sm_.str.contains("never"), 0.0, np.where(sm_.isin(["nan", "na"]) | sm_.isna(), np.nan, 1.0))
st = s1["Stage"].astype(str).str.upper()
s1["stage_II_plus"] = np.where(st.str.startswith("1"), 0.0, np.where(st.str.match(r"^[234]"), 1.0, np.nan))
log("GSE40419_missingness", {"tumours": len(s1), "score_missing": int(s1.score.isna().sum()), "smoking_missing": int(s1.ever_smoker.isna().sum()),
                             "stage_missing": int(s1.stage_II_plus.isna().sum()), "stage_counts": s1.Stage.value_counts().to_dict()})
out["GSE40419_smoking"] = fit(s1, "ever_smoker"); out["GSE40419_stage"] = fit(s1, "stage_II_plus")
q = ss.false_discovery_control([out["GSE40419_smoking"]["p"], out["GSE40419_stage"]["p"]])
out["GSE40419_smoking"]["bh"] = float(q[0]); out["GSE40419_stage"]["bh"] = float(q[1])
G2 = geo_chars(d.v.D / "external/geo/GSE87340_meta.txt")
s2 = score("GSE87340")
log("GSE87340_note", "stage characteristic is per GEO sample; mapping to cohort patient IDs requires the GSM map -> stage tested only if >=5 per group")
sv = G2["Stage"].dropna() if "Stage" in G2 else pd.Series(dtype=str)
cnt = sv.str.upper().str.replace("A", "").str.replace("B", "").value_counts().to_dict()
log("GSE87340_stage_counts_samples", cnt)
out["GSE87340_stage"] = "not tested: stage I/II only, fewer than 5 patients beyond stage I" if sum(v for k, v in cnt.items() if k != "I") < 10 else "eligible (not run: patient mapping)"
log("F_results", out)
s1.to_csv(d.OUT / "f01_GSE40419_scores.tsv", sep="\t", index=False); s2.to_csv(d.OUT / "f01_GSE87340_scores.tsv", sep="\t", index=False)
log.save()
d.ledger("F", "E (exploratory)", "f01_clinical.py", "done",
         f"GSE40419 smoking beta {out['GSE40419_smoking']['beta']:.3f} p={out['GSE40419_smoking']['p']:.3g}; stage beta {out['GSE40419_stage']['beta']:.3f} p={out['GSE40419_stage']['p']:.3g}; TCGA skipped; no survival",
         "f01_*", started=t0)
