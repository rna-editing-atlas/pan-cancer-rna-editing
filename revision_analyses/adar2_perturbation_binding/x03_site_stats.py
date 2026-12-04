#!/usr/bin/env python3
"""x03: per-site perturbation statistics (spec §7–§8, §11).
Usage: x03_site_stats.py <cohort> <mode: stranded|agnostic> <min_cov> <min_reps> <min_baseline> <tag> [--glm]
Model: per site, cell-means linear model on y = logit((E+0.5)/(C+1)) over measurable libraries (C >= min_cov);
residual variance pooled over arms and moderated by empirical Bayes (Smyth 2004, limma fitFDist); moderated t
contrasts. Optional quasi-binomial GLM (counts) contrasts as sensitivity."""
import sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats, special
from statsmodels.stats.multitest import multipletests
from xlib import OUT, WORK, fit_fdist

cohort, mode, MINCOV, MINREP, MINBASE, TAG = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
GLM = "--glm" in sys.argv
z = np.load(WORK / cohort / f"counts_{mode}.npz", allow_pickle=True)
E, R, sites, samples = z["edited"].astype(float), z["ref"].astype(float), z["sites"], list(z["samples"])
C = E + R
qc = pd.read_csv(OUT / f"x01_{cohort}_library_qc.tsv", sep="\t").set_index("sample").loc[samples]
excl = json.load(open(OUT / f"x01_{cohort}_exclusions.json")) if (OUT / f"x01_{cohort}_exclusions.json").exists() else []
use = np.array([s not in excl for s in samples])
ARMS = ["control", "siADAR1", "siADAR2", "siADAR1_ADAR2"]
arm = qc.condition.to_numpy()
meas = (C >= MINCOV) & use[None, :]
Y = np.where(meas, np.log((E + .5) / (C - E + .5)), np.nan)          # logit((E+.5)/(C+1))
L = np.where(meas, E / np.maximum(C, 1), np.nan)
n_g = np.stack([meas[:, arm == a].sum(1) for a in ARMS], 1)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    mu = np.stack([np.nanmean(Y[:, arm == a], 1) for a in ARMS], 1)
    lvl = np.stack([np.nanmean(L[:, arm == a], 1) for a in ARMS], 1)
    cov = np.stack([np.nanmean(np.where(meas[:, arm == a], C[:, arm == a], np.nan), 1) for a in ARMS], 1)
rss = np.zeros(len(sites))
for k, a in enumerate(ARMS):
    d = Y[:, arm == a] - mu[:, [k]]; rss += np.nansum(d ** 2, 1)
df = n_g.sum(1) - (n_g > 0).sum(1)
s2 = np.where(df > 0, rss / np.maximum(df, 1), np.nan)

any_testable = np.zeros(len(sites), bool)
for b in ("siADAR1", "siADAR2", "siADAR1_ADAR2"):
    any_testable |= (n_g[:, 0] >= MINREP) & (n_g[:, ARMS.index(b)] >= MINREP)
d0, s02 = fit_fdist(s2[any_testable], df[any_testable].astype(float))
post = np.where(np.isinf(d0), s02, (d0 * s02 + df * np.nan_to_num(s2)) / (d0 + df)) if np.isfinite(d0) else np.full(len(sites), s02)
dft = df + (d0 if np.isfinite(d0) else 1e6)

U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0).reindex(sites)
out = pd.DataFrame(index=pd.Index(sites, name="site_id"))
for k, a in enumerate(ARMS):
    out[f"n_{a}"] = n_g[:, k]; out[f"level_{a}"] = lvl[:, k]; out[f"meancov_{a}"] = cov[:, k]
for j, s in enumerate(samples):
    out[f"cov__{s}"] = C[:, j].astype(int); out[f"lvl__{s}"] = L[:, j]
out["resid_df"] = df; out["d0"] = d0; out["s02"] = s02
CONTRASTS = {"A2": ("siADAR2", "control"), "A1": ("siADAR1", "control"), "A12": ("siADAR1_ADAR2", "control"), "A2vA1": ("siADAR2", "siADAR1")}
cand = U.S_dec.to_numpy()
for c, (a, b) in CONTRASTS.items():
    ia, ib = ARMS.index(a), ARMS.index(b)
    testable = (n_g[:, ia] >= MINREP) & (n_g[:, ib] >= MINREP)
    est = mu[:, ia] - mu[:, ib]
    se = np.sqrt(post * (1 / np.maximum(n_g[:, ia], 1) + 1 / np.maximum(n_g[:, ib], 1)))
    t = est / se; p = 2 * stats.t.sf(np.abs(t), dft); q = stats.t.ppf(.975, dft)
    est, se, t, p = [np.where(testable, v, np.nan) for v in (est, se, t, p)]
    out[f"{c}_testable"] = testable; out[f"{c}_dlogit"] = est; out[f"{c}_se"] = se
    out[f"{c}_lo95"] = est - q * se; out[f"{c}_hi95"] = est + q * se; out[f"{c}_t"] = t; out[f"{c}_p"] = p
    out[f"{c}_dlevel"] = np.where(testable, lvl[:, ia] - lvl[:, ib], np.nan)
    fam = testable & cand; fq = np.full(len(sites), np.nan)
    if fam.any(): fq[fam] = multipletests(p[fam], method="fdr_bh")[1]
    out[f"{c}_fdr_cand"] = fq
    uq = np.full(len(sites), np.nan); uq[testable] = multipletests(p[testable], method="fdr_bh")[1]; out[f"{c}_fdr_univ"] = uq
    out[f"{c}_cov_ratio"] = np.where(testable, cov[:, ia] / cov[:, ib], np.nan)
if GLM:
    import statsmodels.api as sm
    for c, (a, b) in CONTRASTS.items():
        ia, ib = ARMS.index(a), ARMS.index(b); g_est = np.full(len(sites), np.nan); g_p = np.full(len(sites), np.nan)
        rows = np.where(out[f"{c}_testable"].to_numpy())[0]
        for i in rows:
            sel = meas[i] & np.isin(arm, [a, b])
            x = (arm[sel] == a).astype(float); X = np.column_stack([np.ones(sel.sum()), x])
            e, cc = E[i, sel], C[i, sel]
            if e.sum() == 0 or e.sum() == cc.sum(): continue
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    f = sm.GLM(e / cc, X, family=sm.families.Binomial(), var_weights=cc).fit(scale="X2")
                g_est[i] = f.params[1]; g_p[i] = f.pvalues[1]
            except Exception:
                pass
        out[f"{c}_glm_dlogit"] = g_est; out[f"{c}_glm_p"] = g_p
        fam = np.isfinite(g_p) & cand; fq = np.full(len(sites), np.nan)
        if fam.any(): fq[fam] = multipletests(g_p[fam], method="fdr_bh")[1]
        out[f"{c}_glm_fdr_cand"] = fq
# A549 genotype screen (spec §6): all-library mean level >=0.95, or 0.35–0.65 with across-arm range <0.05, >=3 libs/arm
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    allmean = np.nanmean(L, 1); rng = np.nanmax(lvl, 1) - np.nanmin(lvl, 1)
enough = (n_g >= 3).all(1)
out["snv_suspect"] = enough & ((allmean >= 0.95) | ((allmean >= 0.35) & (allmean <= 0.65) & (rng < 0.05)))
out["technical_flag"] = out.snv_suspect | U.technical_concern.astype("boolean").fillna(False).astype(bool).to_numpy()
# Amendment A3: baseline = mean of the four arm means (not the control arm alone). Selecting or stratifying on the control
# arm's own noisy level biases knockdown − control downward (regression to the mean; seen in a synthetic null run).
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    out["level_allarms"] = np.nanmean(lvl, 1); out["meancov_allarms"] = np.nanmean(cov, 1)
# Amendment A5 (post hoc, disclosed): --baseline=pair (mean of control and siADAR2 arm means) or control (original
# frozen rule) as sensitivity analyses; default allarms (A3) is the primary definition.
BASE = next((s.split("=")[1] for s in sys.argv if s.startswith("--baseline=")), "allarms")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    out["level_base"] = {"allarms": out.level_allarms, "pair": pd.Series(np.nanmean(lvl[:, [0, 2]], 1), index=out.index), "control": out.level_control}[BASE]
    out["meancov_base"] = {"allarms": out.meancov_allarms, "pair": pd.Series(np.nanmean(cov[:, [0, 2]], 1), index=out.index), "control": out.meancov_control}[BASE]
out["informative_A2"] = out.A2_testable & (out.level_base >= MINBASE)
# evidence classification (spec §11)
def resp(c, sign=-1, col="fdr_cand"):
    return out[f"{c}_testable"] & (np.sign(out[f"{c}_dlogit"]) == sign) & (out[f"{c}_{col}"] < 0.10)
quant = (out[[f"cov__{s}" for s in samples]].to_numpy() > 0).any(1)
cls = np.select(
    [~quant, ~out.A2_testable, out.level_base < MINBASE, out.technical_flag,
     resp("A2") & resp("A2vA1"), resp("A2") & resp("A1"), resp("A2"), resp("A1") | resp("A12"), resp("A2", +1)],
    ["not_quantified", "untestable_coverage", "low_baseline", "technical_flag",
     "siADAR2_greater_than_siADAR1", "responds_siADAR2_and_siADAR1", "responds_siADAR2", "responds_siADAR1_only_or_double", "increase_after_siADAR2"],
    "no_response_detected")
out["evidence_class"] = np.where(cand, cls, "")         # classes defined for candidates (S_dec family)
out.to_csv(OUT / f"x03_{cohort}_{TAG}_site_stats.tsv.gz", sep="\t")
info = {"cohort": cohort, "mode": mode, "baseline": BASE, "min_cov": MINCOV, "min_reps": MINREP, "min_baseline": MINBASE, "d0": float(d0), "s02": float(s02),
        "excluded_libraries": excl, "n_sites": int(len(sites)),
        "S_dec": {"total": int(cand.sum()), "quantified": int((quant & cand).sum()), "A2_testable": int((out.A2_testable & cand).sum()),
                  "A2_informative": int((out.informative_A2 & cand).sum()), "informative_flag_free": int((out.informative_A2 & ~out.technical_flag & cand).sum())},
        "class_counts": pd.Series(cls[cand]).value_counts().to_dict()}
json.dump(info, open(OUT / f"x03_{cohort}_{TAG}_summary.json", "w"), indent=1)
print(json.dumps(info, indent=1))
