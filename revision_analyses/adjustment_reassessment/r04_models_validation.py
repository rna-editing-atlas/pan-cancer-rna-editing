#!/usr/bin/env python3
"""Step 4 (criteria §5, §6): model comparison on the common universe (effect retention vs SE inflation), heterogeneity
and leave-one-cancer-out for M0, and validation outcome classes for C1 (pan-cancer) and C2 (cancer-specific)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; A = ROOT / "results/tables/audit"; OUT = ROOT / "results/adjustment_reassessment"
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
OTHER = ["M2_AEI_only", "M3_ADAR1_only", "M4_depth_only", "M5_primary+ADARB1", "PD5_dAEI+dADAR1+dADARB1+ddepth", "PD3_dADAR1_only", "PD2_dAEI_only", "PD4_ddepth_only"]
W = pd.read_csv(A / "meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
PC = pd.read_csv(A / "per_cancer_effects_discovery.tsv.gz", sep="\t", index_col=0)
PV = pd.read_csv(A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
CU = pd.read_csv(OUT / "r01_common_universe.tsv", sep="\t").site_id
C1 = pd.read_csv(OUT / "r01_C1_sites.tsv", sep="\t").site_id; C2 = pd.read_csv(OUT / "r01_C2_site_cancer.tsv", sep="\t")
ALL = pd.read_csv(OUT / "r02_all_candidate_sites.tsv", sep="\t").site_id
cancers = sorted({k.split("__")[1] for k in PC.columns}); vc = sorted({k.split("__")[1] for k in PV.columns})

# ---------- §5 common universe ----------
X = W.loc[CU].copy()
for m in [M0, M1, PD1] + OTHER:
    X[m + "__fdr_cu"] = multipletests(X[m + "__p_re"].fillna(1), method="fdr_bh")[1]
def decompose(b0, s0, ba, sa):
    r = ba / b0; k = sa / s0
    cls = np.where(r <= 0, "eliminated_or_reversed",
          np.where((r >= 1) & (k > 1), "uncertainty_only",
          np.where((k <= 1) & (r < 1), "attenuation_only", "mixed")))
    with np.errstate(divide="ignore", invalid="ignore"):
        share = np.where(cls == "mixed", np.log(1 / r) / (np.log(1 / r) + np.log(k)), np.where(cls == "uncertainty_only", 0.0, 1.0))
    dom = np.where(share >= 0.5, "attenuation_dominant", "uncertainty_dominant")
    return r, k, share, cls, dom
dec = pd.DataFrame(index=CU)
for m, tag in ((M1, "M1"), (PD1, "PD1"), ("M5_primary+ADARB1", "M5"), ("PD5_dAEI+dADAR1+dADARB1+ddepth", "PD5"), ("M3_ADAR1_only", "M3"), ("M4_depth_only", "M4")):
    r, k, sh, cls, dom = decompose(X[M0 + "__effect_re"], X[M0 + "__se_re"], X[m + "__effect_re"], X[m + "__se_re"])
    dec[f"{tag}_retention"] = r; dec[f"{tag}_se_ratio"] = k; dec[f"{tag}_attenuation_share"] = sh; dec[f"{tag}_case"] = cls; dec[f"{tag}_dominant"] = dom
    dec[f"{tag}_fdr_cu"] = X[m + "__fdr_cu"]
dec["M0_fdr_cu"] = X[M0 + "__fdr_cu"]
dec.to_csv(OUT / "r04_common_universe_decomposition.tsv.gz", sep="\t", compression="gzip")
summ = []
s0 = dec.M0_fdr_cu < 0.05
for tag in ("M1", "PD1", "M5", "PD5", "M3", "M4"):
    lost = s0 & (dec[f"{tag}_fdr_cu"] >= 0.05); kept = s0 & (dec[f"{tag}_fdr_cu"] < 0.05)
    d = dec[lost]
    summ.append({"model": tag, "M0_sig_cu": int(s0.sum()), "kept": int(kept.sum()), "lost": int(lost.sum()),
                 "lost_attenuation_dominant": int((d[f"{tag}_dominant"] == "attenuation_dominant").sum()),
                 "lost_uncertainty_dominant": int((d[f"{tag}_dominant"] == "uncertainty_dominant").sum()),
                 "lost_eliminated_or_reversed": int((d[f"{tag}_case"] == "eliminated_or_reversed").sum()),
                 "median_retention_lost": float(d[f"{tag}_retention"].median()), "median_se_ratio_lost": float(d[f"{tag}_se_ratio"].median()),
                 "median_retention_all_M0sig": float(dec.loc[s0, f"{tag}_retention"].median()), "median_se_ratio_all_M0sig": float(dec.loc[s0, f"{tag}_se_ratio"].median()),
                 "median_retention_kept": float(dec.loc[kept, f"{tag}_retention"].median()) if kept.any() else np.nan,
                 "lost_with_retention_ge_0.8": int((d[f"{tag}_retention"] >= 0.8).sum())})
SUM = pd.DataFrame(summ); SUM.to_csv(OUT / "r04_attenuation_vs_uncertainty_summary.tsv", sep="\t", index=False); print(SUM.round(3).to_string(index=False))

# per-cancer SE ratio and effect retention (M0 vs M1 vs PD1) on C1 sites
pcs = []
for c in cancers:
    k = C1[C1.isin(PC.index)]
    e0, s_0, n0 = PC.loc[k, f"{M0}__{c}__effect"], PC.loc[k, f"{M0}__{c}__se"], PC.loc[k, f"{M0}__{c}__n"]
    ok = (n0 >= 10) & e0.notna()
    for m, tag in ((M1, "M1"), (PD1, "PD1")):
        ea, sa = PC.loc[k, f"{m}__{c}__effect"], PC.loc[k, f"{m}__{c}__se"]; o = ok & ea.notna() & (s_0 > 0)
        pcs.append({"cancer": c, "model": tag, "sites": int(o.sum()), "median_pairs": float(n0[o].median()),
                    "retention_slope": float((e0[o] * ea[o]).sum() / (e0[o] ** 2).sum()), "median_se_ratio": float((sa[o] / s_0[o]).median())})
pd.DataFrame(pcs).round(3).to_csv(OUT / "r04_per_cancer_retention_se.tsv", sep="\t", index=False)
print(pd.DataFrame(pcs).round(3).to_string(index=False))

# ---------- heterogeneity and LOCO for M0 (DerSimonian–Laird, same as audit) ----------
def dl(E, S):
    k = ~np.isnan(E) & ~np.isnan(S) & (S > 0); E, S = E[k], S[k]
    if len(E) < 2: return np.nan, np.nan, np.nan, np.nan, len(E)
    w = 1 / S ** 2; fe = (w * E).sum() / w.sum(); Q = (w * (E - fe) ** 2).sum(); C = w.sum() - (w ** 2).sum() / w.sum()
    t2 = max(0, (Q - (len(E) - 1)) / C) if C > 0 else 0; wr = 1 / (S ** 2 + t2); re = (wr * E).sum() / wr.sum(); se = np.sqrt(1 / wr.sum())
    I2 = max(0, (Q - (len(E) - 1)) / Q) * 100 if Q > 0 else 0.0
    return re, se, 2 * stats.norm.sf(abs(re / se)), I2, len(E)
het = []
for s in ALL:
    if s not in PC.index: continue
    E = np.array([PC.at[s, f"{M0}__{c}__effect"] if PC.at[s, f"{M0}__{c}__n"] >= 10 else np.nan for c in cancers], float)
    S = np.array([PC.at[s, f"{M0}__{c}__se"] for c in cancers], float)
    re, se, p, I2, k = dl(E, S)
    ok = ~np.isnan(E) & ~np.isnan(S) & (S > 0)
    loco = [dl(np.where(np.arange(len(cancers)) == i, np.nan, E), S)[2] for i in range(len(cancers)) if ok[i]] if k >= 3 else []
    tt = E / S; df = np.array([PC.at[s, f"{M0}__{c}__n"] for c in cancers], float) - 1
    pp = 2 * stats.t.sf(np.abs(tt), np.maximum(df, 1))
    sign = np.sign(re) if not np.isnan(re) else 0
    het.append({"site_id": s, "M0_k_recomputed": k, "M0_I2": I2, "M0_loco_max_p": max(loco) if loco else np.nan,
                "cancers_same_sign": int((np.sign(E[ok]) == sign).sum()), "cancers_opposite_nominal": int(((np.sign(E) == -sign) & (pp < 0.05) & ok).sum()),
                "cancers_nominal_same": int(((np.sign(E) == sign) & (pp < 0.05) & ok).sum()),
                "cancers_tested": ",".join(c for c, o in zip(cancers, ok) if o)})
HET = pd.DataFrame(het).set_index("site_id"); HET.to_csv(OUT / "r04_heterogeneity_M0.tsv.gz", sep="\t", compression="gzip")

# ---------- §6 validation ----------
def val_rows(sites_dirs, model, cohorts_for):
    out = []
    for s, d0 in sites_dirs:
        coh = cohorts_for(s)
        es, ss, ns, ps = [], [], [], []
        rec = {"site_id": s}
        for c in coh:
            if s not in PV.index or f"{model}__{c}__n" not in PV.columns: continue
            n, e, se = PV.at[s, f"{model}__{c}__n"], PV.at[s, f"{model}__{c}__effect"], PV.at[s, f"{model}__{c}__se"]
            if not (n >= 10 and se > 0 and pd.notna(e)): continue
            p1 = stats.t.sf(np.sign(d0) * e / se, n - 1)
            rec.update({f"val_{c}_effect": e, f"val_{c}_se": se, f"val_{c}_n": int(n), f"val_{c}_p1": p1})
            es.append(e); ss.append(se); ns.append(n); ps.append(p1)
        rec["val_cohorts_testable"] = len(es)
        if es:
            w = 1 / np.array(ss) ** 2; pe = (w * np.array(es)).sum() / w.sum(); pse = np.sqrt(1 / w.sum())
            rec.update({"val_pooled_effect": pe, "val_pooled_se": pse, "val_pooled_p1": stats.norm.sf(np.sign(d0) * pe / pse),
                        "val_cohorts_nominal": int(sum((np.sign(e) == np.sign(d0)) and p < 0.05 for e, p in zip(es, ps))),
                        "val_same_direction": bool(np.sign(pe) == np.sign(d0)), "val_pairs_total": int(sum(ns))})
        out.append(rec)
    V = pd.DataFrame(out).set_index("site_id")
    t = V.val_cohorts_testable > 0
    V["val_pooled_fdr1"] = np.nan; V.loc[t, "val_pooled_fdr1"] = multipletests(V.loc[t, "val_pooled_p1"], method="fdr_bh")[1]
    cls = np.full(len(V), "not_testable", dtype=object)
    for i, (ix, r) in enumerate(V.iterrows()):
        if r.val_cohorts_testable == 0: continue
        if r.val_pooled_fdr1 < 0.05 and r.val_cohorts_nominal >= 2: cls[i] = "strong"
        elif r.val_pooled_fdr1 < 0.05: cls[i] = "fdr"
        elif r.val_pooled_p1 < 0.05: cls[i] = "nominal"
        elif r.val_same_direction: cls[i] = "direction"
        else: cls[i] = "opposite"
    V["val_class"] = cls
    return V
dirs1 = [(s, W.at[s, M0 + "__effect_re"]) for s in C1]
V1 = {tag: val_rows(dirs1, m, lambda s: vc) for m, tag in ((M0, "M0"), (M1, "M1"), (PD1, "PD1"))}
for tag, V in V1.items():
    V.to_csv(OUT / f"r04_validation_C1_{tag}.tsv.gz", sep="\t", compression="gzip")
    print("C1 validation", tag, V.val_class.value_counts().to_dict())
V2 = []
for c in vc:
    sub = C2[C2.cancer == c]
    dirs = [(s, e) for s, e in zip(sub.site_id, sub.effect)]
    if not dirs: continue
    for m, tag in ((M0, "M0"), (M1, "M1"), (PD1, "PD1")):
        v = val_rows(dirs, m, lambda s, c=c: [c]); v["cancer"] = c; v["model"] = tag; V2.append(v.reset_index())
V2 = pd.concat(V2); V2.to_csv(OUT / "r04_validation_C2.tsv.gz", sep="\t", index=False, compression="gzip")
print("C2 validation M0", V2[V2.model == "M0"].groupby("cancer").val_class.value_counts().unstack(fill_value=0).to_string())
