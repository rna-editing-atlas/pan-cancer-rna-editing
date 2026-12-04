#!/usr/bin/env python3
"""x04: set-level inference, sensitivity analyses, patient concordance and binding enrichment (spec §9–§10).
Usage: x04_sets.py <cohort>   (reads x03 outputs with tags primary, base002, base010, cov20all3, agnostic)"""
import sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
from xlib import OUT, WORK

cohort = sys.argv[1]; B = 2000; SEED = 20261119
U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0)
BIND = pd.read_csv(OUT / "x02_binding_per_site.tsv.gz", sep="\t", index_col=0).reindex(U.index)
U["cluster"] = U.gene_name.fillna(U.chrom + ":" + (U.pos // 1000).astype(str))
U["alu"] = np.where(U.repeat_class == "Alu", "Alu", "nonAlu")
U["region3"] = np.select([U.region == "UTR3", U.region.isin(["CDS", "UTR5", "exon_nc"])], ["UTR3", "other_exonic"], "intron_other")
lead = U[U.S_dec].sort_values("disc_p").groupby("cluster").head(1).index
U["S_dec_lead"] = U.index.isin(lead)

def load(tag):
    f = OUT / f"x03_{cohort}_{tag}_site_stats.tsv.gz"
    return pd.read_csv(f, sep="\t", index_col=0).reindex(U.index) if f.exists() else None

def strata(st, minbase):
    edges = sorted(set([minbase, 0.10, 0.20, 0.40, 1.0001])); edges = [e for e in edges if e >= minbase]
    lv = pd.cut(st.level_base, edges, right=False, labels=False)
    inf = st.informative_A2.fillna(False).astype(bool)
    t = st.meancov_base[inf].quantile([1 / 3, 2 / 3]).to_numpy()
    cv = np.digitize(st.meancov_base, t)
    return lv.astype("Int64").astype(str) + "|" + pd.Series(cv, index=st.index).astype(str) + "|" + U.alu + "|" + U.region3

def boot_D(y, cand, bg, strat, weighted=True, rng=None):
    """D = mean_cand(y) - stratum-weighted mean_bg(y); gene-clustered bootstrap within cand and bg separately."""
    rng = rng or np.random.default_rng(SEED)
    c = pd.DataFrame({"y": y[cand], "s": strat[cand], "k": U.cluster[cand]}); b = pd.DataFrame({"y": y[bg], "s": strat[bg], "k": U.cluster[bg]})
    if weighted:
        ok = c.s.isin(set(b.s)); dropped = int((~ok).sum()); c = c[ok]
    else:
        dropped = 0; c = c.assign(s="all"); b = b.assign(s="all")
    S = sorted(set(c.s)); si = {s: i for i, s in enumerate(S)}; b = b[b.s.isin(si)]
    def agg(df):
        kk = pd.Categorical(df.k); g = np.zeros((len(kk.categories), len(S))); n = np.zeros_like(g)
        np.add.at(g, (kk.codes, df.s.map(si).to_numpy()), df.y.to_numpy()); np.add.at(n, (kk.codes, df.s.map(si).to_numpy()), 1); return g, n
    gc, nc = agg(c); gb, nb = agg(b)
    def stat(wc, wb):
        sc, ncs = wc @ gc, wc @ nc; sb, nbs = wb @ gb, wb @ nb
        with np.errstate(invalid="ignore", divide="ignore"):
            mb = sb / nbs; w = ncs / ncs.sum(axis=-1, keepdims=True)
            mc = sc.sum(-1) / ncs.sum(-1); mbw = np.nansum(w * mb, -1)
        return mc - mbw, mc, mbw
    d0, mc0, mb0 = stat(np.ones(len(gc)), np.ones(len(gb)))
    Wc = rng.multinomial(len(gc), np.full(len(gc), 1 / len(gc)), size=B).astype(float)
    Wb = rng.multinomial(len(gb), np.full(len(gb), 1 / len(gb)), size=B).astype(float)
    db, mcb, _ = stat(Wc, Wb)
    p = (1 + np.sum(np.abs(db - d0) >= abs(d0))) / (B + 1)
    pc = (1 + np.sum(np.abs(mcb - mc0) >= abs(mc0))) / (B + 1)
    return {"n_cand": int(len(c)), "n_cand_clusters": int(len(gc)), "n_bg": int(len(b)), "n_bg_clusters": int(len(gb)), "cand_dropped_no_bg_stratum": dropped,
            "cand_mean": float(mc0), "cand_mean_lo": float(np.nanpercentile(mcb, 2.5)), "cand_mean_hi": float(np.nanpercentile(mcb, 97.5)), "p_cand_mean_vs0": float(pc),
            "bg_mean_weighted": float(mb0), "D": float(d0), "D_lo": float(np.nanpercentile(db, 2.5)), "D_hi": float(np.nanpercentile(db, 97.5)), "p_D": float(p)}

res = []
def run(label, st, contrast="A2", effcol="dlogit", candset="S_dec", bgset="B1", weighted=True, flagged=False, minbase=0.05, kind="sensitivity", indicator=None):
    inf = st[f"{contrast}_testable"].fillna(False).astype(bool) & (st.level_base >= minbase)
    if not flagged: inf &= ~st.technical_flag.fillna(False).astype(bool)
    y = st[f"{contrast}_{effcol}"] if indicator is None else indicator(st).astype(float)
    y = y.where(np.isfinite(y))
    inf &= y.notna()
    cand = (U[candset] & inf).to_numpy(); bg = (U[bgset] & inf & ~U.S_dec).to_numpy()
    if cand.sum() == 0 or bg.sum() == 0:   # D-061 amendment A4: contrast without sites (e.g. no double-knockdown arm in huvec) -> recorded as empty, not computed
        r = {"n_cand": int(cand.sum()), "n_bg": int(bg.sum()), "D": np.nan, "p_D": np.nan, "note": "no sites (arm absent or none testable)"}
        r.update(label=label, kind=kind, contrast=contrast, candset=candset, bgset=bgset, min_baseline=minbase); res.append(r); return r
    r = boot_D(y.to_numpy(), cand, bg, strata(st, minbase).to_numpy(), weighted)
    r.update(label=label, kind=kind, contrast=contrast, effect=effcol if indicator is None else "responding_indicator", candset=candset, bgset=bgset,
             weighted=weighted, flagged_included=flagged, min_baseline=minbase); res.append(r); return r

P = load("primary"); assert P is not None
prim = run("H1_primary", P, kind="primary")
for c in ("A1", "A12", "A2vA1"):
    run(f"D_{c}", P, contrast=c, kind="secondary")
run("responding_fraction_A2", P, kind="secondary", indicator=lambda s: (s.A2_fdr_univ < 0.10) & (s.A2_dlogit < 0))
run("D_A2_S_rep", P, candset="S_rep", kind="secondary")
run("D_A2_lead_per_gene", P, candset="S_dec_lead", kind="sensitivity")
run("D_A2_bg_B2", P, bgset="B2"); run("D_A2_unweighted", P, weighted=False); run("D_A2_flagged_included", P, flagged=True)
for tag, mb in (("base002", 0.02), ("base010", 0.10), ("cov20all3", 0.05), ("agnostic", 0.05)):
    s = load(tag)
    if s is not None: run(f"D_A2_{tag}", s, minbase=mb)
for tag in ("basepair", "basecontrol"):                     # amendment A5: post hoc baseline sensitivities
    s = load(tag)
    if s is not None: run(f"D_A2_{tag}", s, kind="posthoc_sensitivity")
if "A2_glm_dlogit" in P: run("D_A2_quasibinomial", P, effcol="glm_dlogit")
for c in ("A1", "A12"):
    run(f"D_{c}_S_rep", P, contrast=c, candset="S_rep", kind="descriptive")
res.append({"label": "cand_mean_A2_vs_0", "kind": "secondary", "contrast": "A2", "effect": "dlogit", "candset": "S_dec", "n_cand": prim["n_cand"],
            "n_cand_clusters": prim["n_cand_clusters"], "cand_mean": prim["cand_mean"], "D": prim["cand_mean"], "D_lo": prim["cand_mean_lo"],
            "D_hi": prim["cand_mean_hi"], "p_D": prim["p_cand_mean_vs0"]})          # spec §9 secondary: candidate-set mean vs 0
R = pd.DataFrame(res)
sec = R.kind == "secondary"
# --- covariate (host coverage change) regression: interpretation aid (spec §9 item 8)
inf = P.A2_testable.fillna(False).astype(bool) & (P.level_base >= 0.05) & ~P.technical_flag.fillna(False).astype(bool)
dd = pd.DataFrame({"y": P.A2_dlogit, "cand": U.S_dec.astype(int), "lcr": np.log(P.A2_cov_ratio), "st": strata(P, 0.05), "k": U.cluster})[inf & (U.S_dec | U.B1)].dropna()
cov_rows = []
for f in ("y ~ cand + C(st)", "y ~ cand + C(st) + lcr"):
    m = smf.ols(f, dd).fit(cov_type="cluster", cov_kwds={"groups": pd.Categorical(dd.k).codes})
    cov_rows.append({"model": f, "coef_cand": m.params["cand"], "lo": m.conf_int().loc["cand", 0], "hi": m.conf_int().loc["cand", 1], "p": m.pvalues["cand"], "n": int(m.nobs)})
R = pd.concat([R, pd.DataFrame([{"label": "regression_" + ("cov_adjusted" if "lcr" in r["model"] else "strata_only"), "kind": "sensitivity" if "lcr" in r["model"] else "descriptive",
                                  "contrast": "A2", "D": r["coef_cand"], "D_lo": r["lo"], "D_hi": r["hi"], "p_D": r["p"], "n_cand": int(dd.cand.sum()), "n_bg": int((1 - dd.cand).sum()),
                                  "effect": r["model"]} for r in cov_rows])], ignore_index=True)
# --- patient concordance (informative, flag-free candidates)
rng = np.random.default_rng(SEED); conc = []
ci = (U.S_dec & inf).to_numpy()
for pe in ("disc_effect", "val_effect"):
    d = pd.DataFrame({"a": P.A2_dlogit[ci], "b": U[pe][ci], "k": U.cluster[ci]}).dropna()
    r0 = stats.spearmanr(d.a, d.b).statistic; ks = d.k.unique(); bs = []
    for _ in range(B):
        pick = rng.choice(ks, len(ks)); dx = d.set_index("k").loc[pick]
        bs.append(stats.spearmanr(dx.a, dx.b).statistic)
    conc.append({"patient_effect": pe, "n": len(d), "clusters": len(ks), "spearman": r0, "lo": np.nanpercentile(bs, 2.5), "hi": np.nanpercentile(bs, 97.5),
                 "p_naive": stats.spearmanr(d.a, d.b).pvalue})
conc = pd.DataFrame(conc)
# --- binding enrichment (all universe sites; independent of A549 measurement) — computed once per study, cohort-independent
hek = []
for i in (1, 2, 3):
    q = pd.read_csv(WORK / f"hek293_detectability/GSE99249_HEK_WT_mock{i}.quant.txt.gz", sep="\t", usecols=[0, 1, 4], names=["chrom", "pos", "cov"], header=0)
    hek.append(q.set_index(["chrom", "pos"])["cov"])
hk = pd.concat(hek, axis=1).fillna(0).mean(1)
U["hek_cov"] = hk.reindex(pd.MultiIndex.from_arrays([U.chrom, U.pos])).fillna(0).to_numpy()
pos = U.hek_cov > 0; tt = U.hek_cov[pos].quantile([1 / 3, 2 / 3]).to_numpy()
U["hek_det"] = np.where(pos, "t" + pd.Series(np.digitize(U.hek_cov, tt), index=U.index).astype(str), "undetectable")
bst = (U.alu + "|" + U.region3 + "|" + U.hek_det).to_numpy()
site_bind = BIND.binding_category.isin(["overlap", "proximal"])
brows = []
for lab, ind in (("site_level_overlap_or_proximal", site_bind), ("overlap_only", BIND.binding_category == "overlap"),
                 ("gene_level_any_cluster", BIND.gene_has_adar2_cluster.astype(bool)), ("HeLa_RIP_window", BIND.rip_window.astype(bool)),
                 ("HeLa_RIP_gene", BIND.rip_gene.astype(bool)), ("A549_ILF3_eCLIP_overlap (ILF3, not ADAR2)", BIND.ilf3_eclip_overlap.astype(bool))):
    for cs in ("S_dec", "S_rep"):
        cand = U[cs].to_numpy(); bg = (U.B1 & ~U.S_dec).to_numpy(); y = ind.astype(float).to_numpy()
        tabs = []
        for s in np.unique(bst[cand]):
            a = int(y[cand & (bst == s)].sum()); b_ = int((cand & (bst == s)).sum()) - a
            c_ = int(y[bg & (bst == s)].sum()); d_ = int((bg & (bst == s)).sum()) - c_
            if (a + b_) and (c_ + d_): tabs.append(np.array([[a, b_], [c_, d_]]) + 0.0)
        stt = StratifiedTable(tabs) if tabs else None
        rr = boot_D(y, cand, bg, bst, True)
        brows.append({"layer": lab, "candset": cs, "n_cand": int(cand.sum()), "cand_pos": int(y[cand].sum()), "cand_frac": y[cand].mean(),
                      "n_bg": int(bg.sum()), "bg_pos": int(y[bg].sum()), "bg_frac_raw": y[bg].mean(), "bg_frac_weighted": rr["bg_mean_weighted"],
                      "diff_weighted": rr["D"], "diff_lo": rr["D_lo"], "diff_hi": rr["D_hi"], "p_cluster_boot": rr["p_D"],
                      "cmh_or": stt.oddsratio_pooled if stt else np.nan, "cmh_p": stt.test_null_odds().pvalue if stt else np.nan,
                      "cand_hek_undetectable": int((cand & (U.hek_det == "undetectable").to_numpy()).sum())})
Bt = pd.DataFrame(brows)
# within S_dec: binding vs A2 response among informative candidates
wi = (U.S_dec & inf).to_numpy(); respd = ((P.A2_fdr_cand < 0.10) & (P.A2_dlogit < 0)).to_numpy()
tab = np.array([[int((wi & respd & site_bind).sum()), int((wi & respd & ~site_bind).sum())], [int((wi & ~respd & site_bind).sum()), int((wi & ~respd & ~site_bind).sum())]])
fis = stats.fisher_exact(tab) if tab.sum() else (np.nan, np.nan)
# Holm across secondary set-level tests (+ binding S_dec site-level enrichment)
sec = (R.kind == "secondary").to_numpy()
secP = list(R.loc[sec, "p_D"]) + [float(Bt.query("layer=='site_level_overlap_or_proximal' and candset=='S_dec'").p_cluster_boot.iloc[0])]
holm = multipletests(secP, method="holm")[1]
R.loc[sec, "p_holm_secondary"] = holm[:-1]; Bt["p_holm_secondary"] = np.nan
Bt.loc[(Bt.layer == "site_level_overlap_or_proximal") & (Bt.candset == "S_dec"), "p_holm_secondary"] = holm[-1]
R.to_csv(OUT / f"x04_{cohort}_set_level.tsv", sep="\t", index=False)
conc.to_csv(OUT / f"x04_{cohort}_patient_concordance.tsv", sep="\t", index=False)
Bt.to_csv(OUT / ("x04_binding_enrichment.tsv" if cohort == "a549" else f"x04_{cohort}_binding_enrichment.tsv"), sep="\t", index=False)
if cohort == "a549":
    U[["hek_cov", "hek_det", "cluster", "alu", "region3", "S_dec_lead"]].to_csv(OUT / "x04_site_strata.tsv.gz", sep="\t")
json.dump({"binding_vs_A2_response_informative_candidates": {"table_[[resp&bind,resp&nobind],[nonresp&bind,nonresp&nobind]]": tab.tolist(),
           "fisher_or": float(fis[0]) if np.isfinite(fis[0]) else None, "fisher_p": float(fis[1])}}, open(OUT / f"x04_{cohort}_binding_vs_response.json", "w"), indent=1)
pd.set_option("display.width", 250)
print(R[["label", "kind", "contrast", "n_cand", "n_bg", "cand_mean", "bg_mean_weighted", "D", "D_lo", "D_hi", "p_D", "p_holm_secondary"]].to_string())
print(conc.to_string()); print(Bt.drop(columns=["p_holm_secondary"]).to_string()); print(tab, fis)
