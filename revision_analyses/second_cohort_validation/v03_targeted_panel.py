#!/usr/bin/env python3
"""D-061 targeted-validation design (proposal, no experiment): a focused panel of replicated LUAD decreases with controls,
and the number of tumour-normal pairs needed per site, from the observed paired editing-level differences.

Panel rule (fixed in this script before the GSE140343 site results were read; GSE140343 enters only as an added column):
  candidates = the 196 decreases replicated in GSE87340, without mapping/technical flag;
  always included: the replicated recoding decreases (COPA I164V, COG3 I635V, FLNB Q/R);
  plus up to 12 further sites, one per gene, with mean normal editing level >= 0.10 and paired Δ editing level <= -0.05 in
       both discovery and GSE87340, ranked by GSE87340 standardised paired effect (mean Δlevel / SD);
  controls: FLNA Q2341R (known ADAR2 substrate, decreased across cancers), AZIN1 S367G (activity-coupled increase) and three
       stable background sites (|median Δlevel| < 0.01 in GSE87340, mean level 0.2-0.8, excluding genotype-like levels near 1).
       [Revised 2026-11-23 after the first design run picked two sites at level ~0.998 (genotype-like) and missed FLNA/AZIN1, which are
       not LUAD candidates; design only, no test depends on it.]
Sample size: paired one-sided t-test on Δ editing level, alpha = 0.05 / (number of panel sites), power 0.9, assuming the
GSE87340 mean and SD (the validation estimate, less inflated than discovery); also with the effect halved.
Usage: v03_targeted_panel.py [--with-gse140343]"""
import sys, json
import numpy as np, pandas as pd
from scipy import stats as ss
import vlib as v
from vlib import fu, CAND, DECM

sys.path.insert(0, str(v.ROOT / "revision_analyses/luad_robustness")); import qlib  # noqa: E402
log = v.Log("v03"); t0 = v.now()
A = pd.read_csv(v.ROOT / "results/adjustment_reassessment/candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
A = A[A.cancer == "LUAD"].set_index("site_id")
r87 = qlib.rep(qlib.TS["M0"]); rep87 = r87.replicated.reindex(CAND.index).to_numpy() & DECM
FLAG = qlib.FLAG.reindex(CAND.index).fillna(False).to_numpy(bool)


def paired_level(name, sites):
    c = v.CohortData(name, sites=sites); both = c.mt & c.mn
    d = np.where(both, c.lt - c.ln, np.nan)
    return pd.DataFrame({"mean_dlevel": np.nanmean(d, 1), "sd_dlevel": np.nanstd(d, 1, ddof=1), "median_dlevel": np.nanmedian(d, 1),
                         "n_pairs": both.sum(1), "mean_level_normal": np.nanmean(np.where(c.mn, c.ln, np.nan), 1),
                         "mean_level_tumour": np.nanmean(np.where(c.mt, c.lt, np.nan), 1)}, index=c.sites)


def n_pairs(delta, sd, alpha, power=0.9):
    if not (np.isfinite(delta) and np.isfinite(sd)) or sd <= 0 or delta >= 0: return np.nan
    for n in range(3, 2001):
        df = n - 1; nc = abs(delta) / sd * np.sqrt(n)
        if 1 - ss.nct.cdf(ss.t.isf(alpha, df), df, nc) >= power: return n
    return np.inf


cand = CAND.index[rep87 & ~FLAG]
L87 = paired_level("GSE87340", list(cand))
LD = A.loc[cand, ["gene_name", "region", "recoding", "vep_Amino_acids", "disc_mean_level_normal", "disc_mean_level_tumour", "disc_dfrac", "disc_median_cov"]]
T = LD.join(L87.add_prefix("v87_"))
T["v87_std_effect"] = T.v87_mean_dlevel / T.v87_sd_dlevel
rec = T[T.recoding == True].index.tolist()  # noqa: E712
pool = T[(T.recoding != True) & (T.disc_mean_level_normal >= 0.10) & (T.v87_mean_level_normal >= 0.10) & (T.disc_dfrac <= -0.05) & (T.v87_mean_dlevel <= -0.05)]  # noqa: E712
pool = pool.sort_values("v87_std_effect").drop_duplicates("gene_name").head(12)
panel = T.loc[rec + pool.index.tolist()].copy(); panel["role"] = np.where(panel.recoding == True, "replicated recoding decrease", "replicated decrease (3' UTR / non-coding)")  # noqa: E712
# controls
allA = pd.read_csv(v.ROOT / "results/adjustment_reassessment/candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
def find(gene, aa):
    x = allA[(allA.gene_name == gene) & (allA.vep_Amino_acids == aa)].site_id.unique(); return x[0] if len(x) else None
ctrl = {"FLNA Q2341R (ADAR2 substrate; positive control for decrease)": "chrX:154351582:-:T>C", "AZIN1 S367G (activity-coupled increase)": "chr8:102829408:-:T>C"}   # from processed/sa2 annotation (vep Q/R 2341, S/G 367)
co = v.CohortData("GSE87340", sites=None)
both = co.mt & co.mn; dl = np.where(both, co.lt - co.ln, np.nan); lvl = np.nanmean(np.where(both, (co.lt + co.ln) / 2, np.nan), 1)
stable = pd.DataFrame({"med": np.nanmedian(dl, 1), "lvl": lvl, "n": both.sum(1)}, index=co.sites)
stable = stable[(stable.n >= 20) & (stable.med.abs() < 0.01) & (stable.lvl >= 0.2) & (stable.lvl <= 0.8) & ~stable.index.isin(CAND.index)].sort_values("n", ascending=False).head(3)
ctrl_ids = [s for s in ctrl.values() if s] + stable.index.tolist()
CL = paired_level("GSE87340", ctrl_ids)
ctrl_tab = CL.add_prefix("v87_"); ctrl_tab["role"] = [k for k, s in ctrl.items() if s] + ["stable background control"] * len(stable)
k = len(panel); alpha = 0.05 / k
panel["n_pairs_90pct_power"] = [n_pairs(r.v87_mean_dlevel, r.v87_sd_dlevel, alpha) for r in panel.itertuples()]
panel["n_pairs_90pct_power_half_effect"] = [n_pairs(r.v87_mean_dlevel / 2, r.v87_sd_dlevel, alpha) for r in panel.itertuples()]
if "--with-gse140343" in sys.argv:
    s = pd.read_csv(v.OUT / "GSE140343/V1_site_results.tsv.gz", sep="\t", index_col=0)
    panel["gse140343_effect_logit"] = s.val_LUAD_effect.reindex(panel.index); panel["gse140343_replicated"] = s.replicated.reindex(panel.index)
    panel = panel.join(paired_level("GSE140343", panel.index.tolist()).add_prefix("g140_"))
    ctrl_tab = ctrl_tab.join(paired_level("GSE140343", ctrl_ids).add_prefix("g140_"))
panel.to_csv(v.OUT / "v03_targeted_panel.tsv", sep="\t"); ctrl_tab.to_csv(v.OUT / "v03_panel_controls.tsv", sep="\t")
summ = {"candidates_replicated_unflagged": len(cand), "panel_sites": k, "recoding": len(rec), "alpha_per_site": alpha,
        "max_n_pairs_90pct": float(np.nanmax(panel.n_pairs_90pct_power)), "median_n_pairs_90pct": float(np.nanmedian(panel.n_pairs_90pct_power)),
        "max_n_pairs_half_effect": float(np.nanmax(panel.n_pairs_90pct_power_half_effect)),
        "min_mean_coverage_needed_note": "amplicon depth >= 1,000 reads per site per sample gives SE(level) <= 0.016 at level 0.3",
        "controls": ctrl_tab.role.tolist()}
log("panel", panel[["gene_name", "vep_Amino_acids", "region", "v87_mean_level_normal", "v87_mean_dlevel", "v87_sd_dlevel", "n_pairs_90pct_power", "n_pairs_90pct_power_half_effect"]].round(3).reset_index().to_dict("records"))
log("summary", summ); log.save()
v.ledger("V8 panel", "D (design)", "v03_targeted_panel.py", "done", f"{k} panel sites ({len(rec)} recoding); n pairs for 90% power at alpha 0.05/{k}: median {summ['median_n_pairs_90pct']:.0f}, max {summ['max_n_pairs_90pct']:.0f} (half effect max {summ['max_n_pairs_half_effect']:.0f})",
         "v03_targeted_panel.tsv; v03_panel_controls.tsv", started=t0)
