#!/usr/bin/env python3
"""SA3 step 5 (protocol v0.1 §5; v0.5 note): pan-cancer meta-analysis and shared / cancer-specific classification.

Two site-level effects are meta-analysed across cancers (DerSimonian–Laird random effects — REML not available
without extra deps; labelled as DL — with τ², I², Q, BH-FDR, leave-one-cancer-out (LOCO) maximum p and a per-cancer
interaction test, cancer c vs the rest):
  A. editing_tn : paired tumour − normal difference of covariate-adjusted editing. Adjustment is a POOLED fit over
                  the cancer's tumour + normal samples (logit level ~ AEI + ADAR1 + log10 pairs [+ cohort]); the paired
                  difference of pooled residuals estimates the group effect net of global editing activity (the
                  group-wise residuals of sa3_networks are centred per group and cannot carry a T−N difference —
                  the first implementation used them and was void by construction; D-034). The unadjusted paired
                  difference of logit levels is reported alongside.
  B. rewiring   : site rewiring effect D_s − μ_null with SE = σ_null from the 1,000-permutation null of sa3_rewiring;
                  rewiring_centered additionally subtracts the cancer's global component (median z × σ; D-032 sensitivity).
Sites: eligible in both groups of a cancer (sa3_networks v0.4 sites_used ∩), with ≥ n_min pairs measurable in both.
Classification (per effect):
  shared            : meta FDR < 0.05, I² < 50 %, same sign in >= 70 % of cancers where measurable
  partially_shared  : meta FDR < 0.05 and (I² >= 50 % or same-sign fraction 40–70 %)
  cancer_enriched   : interaction FDR < 0.05 with |effect_c| > |effect_rest|
  cancer_specific   : significant in c (FDR < 0.05), and in EVERY other cancer the site has >= n_min pairs AND that
                      cancer's 95 % CI excludes effect_c
  undetermined_specificity : significant somewhere but underpowered/unmeasurable elsewhere
  none              : no significant effect
Usage: pancancer_meta_analysis.py --net DIR --rew DIR --matrix DIR --expr DIR [--exclusions TSV] --out DIR [--n_min 10]
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--rew", required=True); ap.add_argument("--matrix", required=True)
ap.add_argument("--expr", required=True); ap.add_argument("--exclusions"); ap.add_argument("--out", required=True)
ap.add_argument("--n_min", type=int, default=10); ap.add_argument("--min_reads", type=int, default=20)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
cov = pd.read_csv(Path(a.expr) / "covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"]) if a.exclusions else set()
M = Path(a.matrix)
level = pd.read_parquet(M / "level_wide.parquet"); er = pd.read_parquet(M / "er_wide.parquet")
sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy()


def residualize(Y, X):
    R = np.full_like(Y, np.nan, dtype=np.float32)
    for j in range(Y.shape[1]):
        m = ~np.isnan(Y[:, j])
        if m.sum() < X.shape[1] + 3:
            continue
        beta, *_ = np.linalg.lstsq(X[m], Y[m, j], rcond=None)
        R[m, j] = Y[m, j] - X[m] @ beta
    return R


perA = {}; perA_un = {}; perB = {}; perBc = {}
for cdir in sorted(Path(a.net).iterdir()):
    c = cdir.name
    if not (cdir / "tumor/sites_used.tsv").exists() or not (cdir / "normal/sites_used.tsv").exists():
        continue
    st = pd.read_csv(cdir / "tumor/sites_used.tsv", sep="\t").site_id; sn = pd.read_csv(cdir / "normal/sites_used.tsv", sep="\t").site_id
    cs = np.array(sorted(set(st) & set(sn)))
    cv = cov[(cov.cancer_type == c) & cov.tumor_normal.isin(["tumor", "normal"]) & ~cov.index.isin(excl) & cov.index.isin(level.columns)]
    pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
    if len(pairs) < a.n_min or len(cs) == 0:
        continue
    T_s = [t for t, n in pairs]; N_s = [n for t, n in pairs]; smp = T_s + N_s
    idx = pd.Index(sites_all).get_indexer(cs)
    L = level[smp].to_numpy(np.float32)[idx]; ER = er[smp].to_numpy()[idx]
    L = np.where(ER >= a.min_reads, L, np.nan)
    y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)).astype(np.float32)        # sites × samples
    cvs = cv.loc[smp]
    X = np.column_stack([np.ones(len(smp)), cvs.AEI_pct, cvs.ADAR_log2cpm, cvs.log10_pairs]).astype(np.float64)
    if cvs.cohort.nunique() > 1:
        X = np.column_stack([X, pd.get_dummies(cvs.cohort, drop_first=True).to_numpy(float)])
    R = residualize(y.T, X).T                                                          # pooled residuals, sites × samples
    P = len(pairs)
    for name, Y in (("adj", R), ("unadj", y)):
        Dp = Y[:, :P] - Y[:, P:]
        n = (~np.isnan(Dp)).sum(1)
        with np.errstate(invalid="ignore"):
            mean = np.nanmean(Dp, 1); sd = np.nanstd(Dp, 1, ddof=1)
        df = pd.DataFrame({"site_id": cs, "n_pairs": n, "effect": mean, "se": sd / np.sqrt(np.maximum(n, 1))}).set_index("site_id")
        (perA if name == "adj" else perA_un)[c] = df
    h = Path(a.rew) / c / "hub_dimensions.tsv"
    if h.exists():
        hd = pd.read_csv(h, sep="\t").set_index("site_id")
        hd = hd[hd.rewiring_z.notna() & (hd.D_null_sd > 0)]
        perB[c] = pd.DataFrame({"n_pairs": P, "effect": hd.D_s - hd.D_null_mu, "se": hd.D_null_sd}, index=hd.index)
        # sensitivity: remove the cancer's global component (median z over sites, D-032) before meta-analysis
        perBc[c] = pd.DataFrame({"n_pairs": P, "effect": hd.D_s - hd.D_null_mu - np.nanmedian(hd.rewiring_z) * hd.D_null_sd, "se": hd.D_null_sd}, index=hd.index)
    print(c, "pairs", P, "sites", len(cs), "rewiring sites", len(perB.get(c, [])), flush=True)


def meta_classify(per, cancers, n_min):
    allsites = sorted(set().union(*[set(p.index) for p in per.values()]))
    E = pd.DataFrame({c: per[c].effect.reindex(allsites) for c in cancers})
    S = pd.DataFrame({c: per[c].se.reindex(allsites) for c in cancers})
    Np = pd.DataFrame({c: per[c].n_pairs.reindex(allsites).fillna(0) for c in cancers})
    ok = (Np >= n_min) & S.notna() & (S > 0) & E.notna()
    E = E.where(ok); S = S.where(ok)
    W = (1 / S ** 2).fillna(0)
    k = ok.sum(1)
    fe = (W * E.fillna(0)).sum(1) / W.sum(1).replace(0, np.nan)
    Q = (W * (E.sub(fe, axis=0).fillna(0)) ** 2).sum(1)
    C = W.sum(1) - (W ** 2).sum(1) / W.sum(1).replace(0, np.nan)
    tau2 = np.maximum(0, (Q - (k - 1)) / C.replace(0, np.nan)).fillna(0)
    Wr = (1 / (S ** 2).add(tau2, axis=0)).fillna(0)
    re = (Wr * E.fillna(0)).sum(1) / Wr.sum(1).replace(0, np.nan); re_se = np.sqrt(1 / Wr.sum(1).replace(0, np.nan))
    z = re / re_se; p = 2 * stats.norm.sf(np.abs(z))
    I2 = (np.maximum(0, (Q - (k - 1)) / Q.replace(0, np.nan)) * 100).fillna(0)
    same_sign = (np.sign(E).eq(np.sign(re), axis=0) & ok).sum(1) / k.replace(0, np.nan)
    res = pd.DataFrame({"k_cancers": k, "effect_re": re, "se_re": re_se, "p_re": p, "tau2": tau2, "I2": I2, "Q": Q, "same_sign_frac": same_sign}, index=allsites)
    res.index.name = "site_id"
    res = res[res.k_cancers >= 2]
    res["fdr_re"] = multipletests(res.p_re.fillna(1), method="fdr_bh")[1]
    pc_p = pd.DataFrame(2 * stats.norm.sf(np.abs(E / S)), index=E.index, columns=cancers)
    pc_fdr = pd.DataFrame({c: multipletests(pc_p[c].fillna(1), method="fdr_bh")[1] for c in cancers}, index=E.index).where(ok)
    loco = {}; inter = {}
    for c in cancers:
        oth = [x for x in cancers if x != c]
        Wo = Wr[oth]; reo = (Wo * E[oth].fillna(0)).sum(1) / Wo.sum(1).replace(0, np.nan); seo = np.sqrt(1 / Wo.sum(1).replace(0, np.nan))
        loco[c] = pd.Series(2 * stats.norm.sf(np.abs(reo / seo)), index=E.index)
        zi = (E[c] - reo) / np.sqrt(S[c] ** 2 + seo ** 2)
        inter[c] = pd.Series(2 * stats.norm.sf(np.abs(zi)), index=E.index)
    res["loco_max_p"] = pd.DataFrame(loco).max(1).reindex(res.index)
    inter = pd.DataFrame(inter).reindex(res.index)
    inter_fdr = pd.DataFrame({c: multipletests(inter[c].fillna(1), method="fdr_bh")[1] for c in cancers}, index=res.index).where(inter.notna())
    Er = E.reindex(res.index); Sr = S.reindex(res.index); Npr = Np.reindex(res.index); okr = ok.reindex(res.index); pcf = pc_fdr.reindex(res.index)
    cls = []
    for s in res.index:
        r = res.loc[s]; sig_c = [c for c in cancers if pcf.at[s, c] < 0.05]
        if r.fdr_re < 0.05 and r.I2 < 50 and r.same_sign_frac >= 0.7:
            cls.append("shared"); continue
        if r.fdr_re < 0.05 and (r.I2 >= 50 or 0.4 <= r.same_sign_frac < 0.7):
            cls.append("partially_shared"); continue
        enr = [c for c in cancers if inter_fdr.at[s, c] < 0.05 and abs(Er.at[s, c]) > abs(r.effect_re)]
        if enr:
            cls.append("cancer_enriched:" + ",".join(enr)); continue
        spec = []
        for c in sig_c:
            others = [x for x in cancers if x != c]
            powered = all(Npr.at[s, x] >= n_min for x in others)
            excl_ = all(abs(Er.at[s, c] - Er.at[s, x]) > 1.96 * Sr.at[s, x] for x in others if okr.at[s, x])
            if powered and excl_:
                spec.append(c)
        if spec:
            cls.append("cancer_specific:" + ",".join(spec)); continue
        cls.append("undetermined_specificity" if sig_c else "none")
    res["class"] = cls
    res = res.join(Er.add_prefix("effect_")).join(Sr.add_prefix("se_")).join(pcf.add_prefix("fdr_")).join(Npr.add_prefix("npairs_").astype(int))
    return res


summary = {}
for name, per in (("editing_tn_adjusted", perA), ("editing_tn_unadjusted", perA_un), ("rewiring", perB), ("rewiring_centered", perBc)):
    if not per:
        continue
    cancers = list(per)
    res = meta_classify(per, cancers, a.n_min)
    res.reset_index().to_csv(out / f"pancancer_{name}.tsv.gz", sep="\t", compression="gzip", index=False)
    cnt = res["class"].str.split(":").str[0].value_counts().to_dict()
    summary[name] = {"cancers": cancers, "sites_k_ge2": int(len(res)), "meta_fdr05": int((res.fdr_re < 0.05).sum()), "classes": cnt,
                     "shared_same_sign_pos": int(((res["class"] == "shared") & (res.effect_re > 0)).sum())}
    print(name, summary[name], flush=True)
json.dump(summary, open(out / "summary.json", "w"), indent=1)
