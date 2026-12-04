#!/usr/bin/env python3
"""Extension pilot 2 (2026-11-17): why do the pooled-residual (39) and paired-difference (60) site sets differ?

Uses only committed audit tables and the pilot-1 site table. For each Track 2 site: significance without adjustment
(Track 1), significance and sign under the other estimator, within-patient tumour–normal concordance of editing levels
(pilot 1; r >= 0.9 = germline-like), and the ratio of pooled-residual to paired-difference effect.
Classes (pre-specified):
  threshold     : same sign under both estimators and FDR < 0.25 under the other one (near-threshold disagreement)
  induced       : not significant without adjustment (unadjusted FDR >= 0.05) — the adjusted effect arises from the model
  discordant    : opposite sign, or FDR >= 0.5 under the other estimator
Question for the decision: is a material part of the discordance explained by a specific, nameable mechanism?
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; OUT = T / "genotype_screen"
A = pd.read_csv(T / "audit/meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
P1 = pd.read_csv(OUT / "site_specificity.tsv", sep="\t", index_col=0)
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
f = lambda m: A[m + "__fdr_re"]; e = lambda m: A[m + "__effect_re"]
s39, s60 = set(A.index[f(M1) < 0.05]), set(A.index[f(PD1) < 0.05])
rows = []
for s in sorted(s39 | s60):
    own, oth = (M1, PD1) if s in s39 else (PD1, M1)
    r = {"site_id": s, "set": "both" if s in s39 and s in s60 else ("pooled_only" if s in s39 else "paired_only"),
         "gene": P1.loc[s, "gene_name"], "unadj_fdr": f(M0)[s], "unadj_sig": f(M0)[s] < 0.05, "unadj_effect": e(M0)[s],
         "pooled_effect": e(M1)[s], "pooled_fdr": f(M1)[s], "paired_effect": e(PD1)[s], "paired_fdr": f(PD1)[s],
         "same_sign": np.sign(e(M1)[s]) == np.sign(e(PD1)[s]), "other_fdr": f(oth)[s],
         "tn_r": P1.loc[s, "tn_pearson_r"], "germline_like": P1.loc[s, "tn_pearson_r"] >= 0.9, "median_level": P1.loc[s, "median_level"],
         "rediportal": P1.loc[s, "rediportal_known"]}
    rows.append(r)
X = pd.DataFrame(rows).set_index("site_id")
X["class"] = np.where(X.set == "both", "shared", np.where(~X.same_sign | (X.other_fdr >= 0.5), "discordant", np.where(X.other_fdr < 0.25, "threshold", "intermediate")))
X.to_csv(OUT / "estimator_discordance.tsv", sep="\t")
print(pd.crosstab(X.set, X["class"]).to_string(), "\n")
print("not significant without adjustment, by set:\n", X.groupby("set").agg(n=("unadj_sig", "size"), induced=("unadj_sig", lambda v: int((~v).sum())), germline_like=("germline_like", "sum"), median_tn_r=("tn_r", "median")).to_string(), "\n")
g = X[X.germline_like]; print("germline-like sites:\n", g[["set", "gene", "unadj_fdr", "pooled_effect", "pooled_fdr", "paired_effect", "paired_fdr", "tn_r"]].round(4).to_string(), "\n")
# T–N concordance: induced pooled-only sites vs the rest
po = X[X.set == "pooled_only"]
a, b = po[~po.unadj_sig].tn_r.dropna(), X[(X.set != "pooled_only")].tn_r.dropna()
print(f"T–N r: pooled-only & induced median {a.median():.2f} (n={len(a)}) vs other Track 2 sites {b.median():.2f} (n={len(b)}); Mann–Whitney P = {stats.mannwhitneyu(a, b, alternative='greater').pvalue:.2g}")
# Effect-size agreement between estimators over all sites tested by both, and over the union set
c = A[[M1 + "__effect_re", PD1 + "__effect_re"]].dropna()
print(f"Spearman(pooled, paired effects) all tested sites: {stats.spearmanr(c.iloc[:,0], c.iloc[:,1])[0]:.2f} (n={len(c)}); Track 2 union: {stats.spearmanr(X.pooled_effect, X.paired_effect)[0]:.2f}")
print(f"same sign in Track 2 union: {int(X.same_sign.sum())}/{len(X)}")
