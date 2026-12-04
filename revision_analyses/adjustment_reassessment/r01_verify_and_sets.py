#!/usr/bin/env python3
"""Reassessment 2026-11-18, step 1: verify reported numbers against the frozen outputs; define candidate sets C1/C2;
document model testing universes. Read-only on results/tables; writes results/adjustment_reassessment/."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; A = ROOT / "results/tables/audit"; OUT = ROOT / "results/adjustment_reassessment"
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
W = pd.read_csv(A / "meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
WV = pd.read_csv(A / "meta_all_models_validation.tsv.gz", sep="\t", index_col=0)
PC = pd.read_csv(A / "per_cancer_effects_discovery.tsv.gz", sep="\t", index_col=0)
chk = []
def c(name, rep, obs): chk.append({"claim": name, "manuscript": rep, "recomputed": obs, "match": str(rep) == str(obs)})
models = sorted({k.split("__")[0] for k in W.columns})
univ = {m: W[m + "__p_re"].notna().sum() for m in models}
sig = {m: int((W[m + "__fdr_re"] < 0.05).sum()) for m in models}
c("unadjusted tested sites", 23241, univ[M0]); c("unadjusted FDR<0.05", 2656, sig[M0])
s0 = W[W[M0 + "__fdr_re"] < 0.05]
c("higher in tumour", 2573, int((s0[M0 + "__effect_re"] > 0).sum())); c("lower in tumour", 83, int((s0[M0 + "__effect_re"] < 0).sum()))
c("median |effect| unadj sig", 0.37, round(float(s0[M0 + "__effect_re"].abs().median()), 2))
c("pooled-residual FDR<0.05", 39, sig[M1]); c("paired-difference FDR<0.05", 60, sig[PD1])
s1 = set(W.index[W[M1 + "__fdr_re"] < 0.05]); s6 = set(W.index[W[PD1 + "__fdr_re"] < 0.05]); c("shared 39∩60", 15, len(s1 & s6))
for m, v in (("M2_AEI_only", 572), ("M3_ADAR1_only", 132), ("M4_depth_only", 1553), ("M8_expression_only_ADAR1+ADARB1+depth", 28), ("M6_LOCOchr_index+ADAR1+depth", 84)):
    c(f"{m} FDR<0.05", v, sig[m])
sh = pd.read_csv(ROOT / "results/tables/discovery/pancancer_editing_tn_unadjusted_shared.tsv", sep="\t"); c("unadjusted shared", 2150, len(sh))
for m, v in ((M0, 442), (M1, 19), (PD1, 46)): c(f"validation {m} FDR<0.05", v, int((WV[m + "__fdr_re"] < 0.05).sum()))
com = W.index.intersection(WV.index)
for m, v in ((M0, 0.55), (M1, 0.29), (PD1, 0.20)):
    x = W.loc[com, m + "__effect_re"]; y = WV.loc[com, m + "__effect_re"]; k = x.notna() & y.notna()
    c(f"disc-val Spearman {m}", v, round(float(stats.spearmanr(x[k], y[k])[0]), 2))
c("shared sites disc/val", 6963, int((W.loc[com, M0 + "__effect_re"].notna() & WV.loc[com, M0 + "__effect_re"].notna()).sum()))
R = pd.read_csv(A / "observed_retention_discovery.tsv", sep="\t"); rp = R[R.model == PD1]
c("PD1 retention median", 0.55, round(float(rp.retention_slope.median()), 2)); c("PD1 retention min-max", "0.16-0.86", f"{rp.retention_slope.min():.2f}-{rp.retention_slope.max():.2f}")
S = pd.read_csv(A / "spikein_recovery_discovery.tsv", sep="\t")
for m, v in ((M1, 0.13), (PD1, 0.19)): c(f"spike 0.5 detected {m}", v, round(float(S[(S.model == m) & (S.delta_logit == 0.5)].detected_at_study_threshold.iloc[0]), 2))
both = sorted(s1 | s6); x = W.loc[both, M1 + "__effect_re"]; y = W.loc[both, PD1 + "__effect_re"]
c("M1 vs PD1 Spearman (84 sites)", 0.92, round(float(stats.spearmanr(x, y)[0]), 2)); c("same sign of 84", 82, int((np.sign(x) == np.sign(y)).sum()))
pd.DataFrame(chk).to_csv(OUT / "r01_number_verification.tsv", sep="\t", index=False)
print(pd.DataFrame(chk).to_string(index=False))
# universes
u = pd.DataFrame({"model": models, "sites_tested": [univ[m] for m in models], "fdr05": [sig[m] for m in models]})
u.to_csv(OUT / "r01_model_universes.tsv", sep="\t", index=False); print(u.to_string(index=False))
t0 = set(W.index[W[M0 + "__p_re"].notna()]); t1 = set(W.index[W[M1 + "__p_re"].notna()]); tp = set(W.index[W[PD1 + "__p_re"].notna()])
samek = W.index[W[M0 + "__p_re"].notna() & W[M1 + "__p_re"].notna() & W[PD1 + "__p_re"].notna() & (W[M0 + "__k"] == W[M1 + "__k"]) & (W[M0 + "__k"] == W[PD1 + "__k"])]
info = {"M0_only": len(t0 - t1 - tp), "M1_not_M0": len(t1 - t0), "PD1_not_M0": len(tp - t0), "M0_not_PD1": len(t0 - tp), "M0_not_M1": len(t0 - t1),
        "all_three": len(t0 & t1 & tp), "common_universe_same_k": len(samek)}
# per-cancer pair counts identical in common universe?
can = sorted({k.split("__")[1] for k in PC.columns})
diff_n = 0
for cn in can:
    a, b, p = PC.get(f"{M0}__{cn}__n"), PC.get(f"{M1}__{cn}__n"), PC.get(f"{PD1}__{cn}__n")
    d = PC.loc[PC.index.intersection(samek)]
    diff_n += int(((d[f"{M0}__{cn}__n"] != d[f"{M1}__{cn}__n"]) & d[f"{M0}__{cn}__n"].notna()).sum())
info["per_cancer_n_mismatch_M0_vs_M1_in_common"] = diff_n
print(info); json.dump(info, open(OUT / "r01_universe_overlap.json", "w"), indent=1)
pd.Series(samek, name="site_id").to_csv(OUT / "r01_common_universe.tsv", sep="\t", index=False)
# C1 / C2
C1 = sorted(s0.index)
rows = []
for cn in can:
    e, s, n = PC[f"{M0}__{cn}__effect"], PC[f"{M0}__{cn}__se"], PC[f"{M0}__{cn}__n"]
    ok = (n >= 10) & (s > 0) & e.notna()
    t = e[ok] / s[ok]; p = 2 * stats.t.sf(np.abs(t), n[ok] - 1); q = multipletests(p, method="fdr_bh")[1]
    d = pd.DataFrame({"cancer": cn, "effect": e[ok], "se": s[ok], "n": n[ok], "p": p, "fdr_within_cancer": q})
    rows.append(d)
PCT = pd.concat(rows).rename_axis("site_id").reset_index()
PCT.to_csv(OUT / "r01_per_cancer_tests.tsv.gz", sep="\t", index=False, compression="gzip")
C2 = PCT[(PCT.fdr_within_cancer < 0.05) & ~PCT.site_id.isin(C1)]
print("per-cancer sites tested:", PCT.groupby("cancer").size().to_dict())
print("per-cancer FDR<0.05 (all):", PCT[PCT.fdr_within_cancer < 0.05].groupby("cancer").size().to_dict())
print("C2 (not in C1):", C2.groupby("cancer").size().to_dict(), "unique sites", C2.site_id.nunique())
pd.Series(C1, name="site_id").to_csv(OUT / "r01_C1_sites.tsv", sep="\t", index=False)
C2.to_csv(OUT / "r01_C2_site_cancer.tsv", sep="\t", index=False)
