#!/usr/bin/env python3
"""y03: ADAR1 perturbation at every y00 site (spec §6). Count matrices from the y02 pileups of EXISTING alignments;
library QC (ADAR expression); per-site moderated contrasts; testability classes; D-049 HEK293T threshold class.
  A549 (GSE147487, RF): transcript-strand pileup primary, strand-agnostic sensitivity; contrast siADAR1 - control.
  HEK293T (GSE99249, unstranded): strand-agnostic; contrast ADAR1-KO - WT.
Outputs: y03_<cohort>_<mode>_site_stats.tsv.gz, y03_library_qc.tsv, y03_summary.json."""
import json, re
import numpy as np, pandas as pd
from scipy import stats
from ylib import OUT, WORK, A2W, D, fit_fdist, overlaps

U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand"])
L = pd.read_csv(OUT / "y00_universe_L.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand"])
S = pd.concat([U, L[~L.index.isin(U.index)]])
key = pd.Series(np.arange(len(S)), index=pd.MultiIndex.from_arrays([S.chrom, S.pos]))
plus = (S.strand == "+").to_numpy()
amb = pd.read_csv(D / "reference/gencode_v50/strand_ambiguous.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
amb["start"] += 1
s2 = S.reset_index()
strand_amb = overlaps(s2.assign(strand="+", start=s2.pos, end=s2.pos), amb.assign(strand="+"))

def read_quant(f):
    q = pd.read_csv(f, sep="\t", usecols=[0, 1, 6], names=["chrom", "pos", "bc"], header=0, dtype={"chrom": str})
    bc = np.array(q.bc.str.strip("[]").str.split(",").tolist(), dtype=np.int64) if len(q) else np.zeros((0, 4), int)
    i = key.reindex(pd.MultiIndex.from_arrays([q.chrom, q.pos])).to_numpy(); ok = ~np.isnan(i)
    return i[ok].astype(int), bc[ok]

def matrix(cohort, samples, mode):
    n, m = len(S), len(samples); E = np.zeros((n, m), np.int32); R = np.zeros((n, m), np.int32)
    for j, s in enumerate(samples):
        d = WORK / cohort / s
        assert "Y02_OK" in "".join(open(p).read() for p in (WORK / "_slurm").glob(f"{s}.*.log")), f"pileup not complete: {s}"
        files = [d / f"q_plus/{s}_plus.quant.txt.gz", d / f"q_minus/{s}_minus.quant.txt.gz"] if mode == "stranded" else [d / f"q_all/{s}_all.quant.txt.gz"]
        for f in files:
            i, b = read_quant(f)
            if mode == "stranded":
                sel = plus[i] if "_plus" in f.name else ~plus[i]; i, b = i[sel], b[sel]
            E[i, j] = np.where(plus[i], b[:, 2], b[:, 1]); R[i, j] = np.where(plus[i], b[:, 0], b[:, 3])
    return E, R

def site_model(E, R, arms, a, b, min_cov=10):
    """Cell-means model on y=logit((E+.5)/(C+1)); libraries with C>=min_cov; residual variance pooled over arms with
    >=2 libraries; limma fitFDist moderation over adequately covered sites; contrast b - a."""
    C = E + R; ok = C >= min_cov
    y = np.where(ok, np.log((E + .5) / (C - E + .5)), np.nan)          # logit((E+.5)/(C+1))
    lev = np.where(ok, E / np.maximum(C, 1), np.nan)
    res = {}
    ss = np.zeros(len(E)); df = np.zeros(len(E))
    means = {}
    for g in sorted(set(arms)):
        cols = [j for j, x in enumerate(arms) if x == g]
        yg = y[:, cols]; ng = np.sum(~np.isnan(yg), 1)
        mg = np.array([np.nanmean(r) if np.any(~np.isnan(r)) else np.nan for r in yg])
        means[g] = (mg, ng)
        dev = np.where(ng[:, None] >= 2, (yg - mg[:, None]) ** 2, np.nan)
        ss += np.nansum(dev, 1); df += np.where(ng >= 2, ng - 1, 0)
        res[f"n_{g}"] = ng; res[f"mean_logit_{g}"] = mg
        res[f"level_{g}"] = np.array([np.nanmean(r) if np.any(~np.isnan(r)) else np.nan for r in lev[:, cols]])
        res[f"meancov_{g}"] = C[:, cols].mean(1)
    adequate = (means[a][1] >= 2) & (means[b][1] >= 2)
    s2_ = np.where(df > 0, ss / np.maximum(df, 1), np.nan)
    d0, s0 = fit_fdist(s2_[adequate & (df > 0)], df[adequate & (df > 0)])
    if np.isinf(d0): post = np.full(len(E), s0)
    else: post = np.where(df > 0, (d0 * s0 + df * np.nan_to_num(s2_)) / (d0 + df), s0)
    est = means[b][0] - means[a][0]
    se = np.sqrt(post * (1 / np.maximum(means[a][1], 1) + 1 / np.maximum(means[b][1], 1)))
    dft = df + (d0 if np.isfinite(d0) else 1e6)
    t = est / se; p = 2 * stats.t.sf(np.abs(t), dft)
    res.update({"adequate": adequate, "delta_logit": np.where(adequate, est, np.nan), "se": np.where(adequate, se, np.nan),
                "t": np.where(adequate, t, np.nan), "p": np.where(adequate, p, np.nan), "df_resid": df, "df_total": dft})
    res["baseline_pair"] = np.nanmean(np.vstack([res[f"level_{a}"], res[f"level_{b}"]]), 0)
    res["delta_level"] = res[f"level_{b}"] - res[f"level_{a}"]
    res["meancov_pair"] = (res[f"meancov_{a}"] + res[f"meancov_{b}"]) / 2
    q = pd.DataFrame(res, index=S.index)
    q["informative"] = q.adequate & (q.baseline_pair >= 0.05)
    q["informative_b002"] = q.adequate & (q.baseline_pair >= 0.02)
    tot = C.sum(1)
    q["class"] = np.select([tot == 0, ~q.adequate, ~q.informative], ["not_quantified", "inadequate_coverage", "low_baseline"], "informative")
    q["fdr_universe_informative"] = np.nan
    for col, msk in (("fdr_universe_informative", q.informative.to_numpy()),):
        from statsmodels.stats.multitest import multipletests
        q.loc[msk, col] = multipletests(q.p[msk], method="fdr_bh")[1]
    return q, {"d0": float(d0), "s0": float(s0), "adequate": int(adequate.sum()), "informative": int(q.informative.sum())}

summary = {}
# ---------------- A549 ----------------
asamp = [f"A549_{c}_R{r}" for c in ("control", "siADAR1", "siADAR2", "siADAR1_ADAR2") for r in (1, 2, 3)]
aarms = [s.rsplit("_R", 1)[0].replace("A549_", "") for s in asamp]
for mode in ("stranded", "agnostic"):
    E, R = matrix("a549", asamp, mode)
    np.savez_compressed(WORK / f"a549_counts_{mode}.npz", edited=E, ref=R, sites=S.index.to_numpy(), samples=np.array(asamp))
    q, info = site_model(E, R, aarms, "control", "siADAR1")
    keep = [c for c in q.columns if not any(x in c for x in ("siADAR2", "siADAR1_ADAR2"))]   # ADAR2-containing arms are not reported
    q = q[keep]; q["technical_concern_strand_ambiguous"] = strand_amb
    C = E + R; lv = np.where(C > 0, E / np.maximum(C, 1), np.nan)
    for j, s in enumerate(asamp[:6]):
        q[f"{s}_cov"] = C[:, j]; q[f"{s}_level"] = lv[:, j]
    q.to_csv(OUT / f"y03_a549_{mode}_site_stats.tsv.gz", sep="\t")
    summary[f"a549_{mode}"] = {**info, "responders_fdr10_universe": int(((q.fdr_universe_informative < 0.10) & (q.delta_logit < 0)).sum()),
                               "opposite_fdr10_universe": int(((q.fdr_universe_informative < 0.10) & (q.delta_logit > 0)).sum())}
# ---------------- HEK293T ----------------
hsamp = [f"GSE99249_HEK_{g}_mock{r}" for g in ("WT", "ADAR1KO") for r in (1, 2, 3)]
harms = ["WT"] * 3 + ["KO"] * 3
E, R = matrix("hek", hsamp, "agnostic")
np.savez_compressed(WORK / "hek_counts_agnostic.npz", edited=E, ref=R, sites=S.index.to_numpy(), samples=np.array(hsamp))
q, info = site_model(E, R, harms, "WT", "KO")
C = E + R; lv = np.where(C > 0, E / np.maximum(C, 1), np.nan)
for j, s in enumerate(hsamp):
    q[f"{s}_cov"] = C[:, j]; q[f"{s}_level"] = lv[:, j]
# D-049 threshold class (r05_assemble.py): >=20 reads in >=2 libraries per genotype; WT mean level >=0.02; KO <=20% WT
m20 = C >= 20; lv20 = np.where(m20, lv, np.nan)
nwt = m20[:, :3].sum(1); nko = m20[:, 3:].sum(1)
wt = np.array([np.nanmean(r) if np.any(~np.isnan(r)) else np.nan for r in lv20[:, :3]]); ko = np.array([np.nanmean(r) if np.any(~np.isnan(r)) else np.nan for r in lv20[:, 3:]])
cov_ok = (nwt >= 2) & (nko >= 2); test = cov_ok & (wt >= 0.02)
q["hek_ko_class_threshold"] = np.where(~cov_ok, "not_covered", np.where(~test, "unedited_in_WT", np.where(ko <= 0.2 * wt, "ADAR1_dependent", "persistent_in_KO")))
q["hek_wt_level_t"] = wt; q["hek_ko_level_t"] = ko
q["hek_wt_pooled_cov"] = C[:, :3].sum(1)
q.to_csv(OUT / "y03_hek_agnostic_site_stats.tsv.gz", sep="\t")
summary["hek"] = {**info, "responders_fdr10_universe": int(((q.fdr_universe_informative < 0.10) & (q.delta_logit < 0)).sum()),
                  "opposite_fdr10_universe": int(((q.fdr_universe_informative < 0.10) & (q.delta_logit > 0)).sum()),
                  "threshold_classes": q.hek_ko_class_threshold.value_counts().to_dict()}
# concordance with the D-049 classification (r05_hek_adar1ko.tsv.gz) on shared sites
r05 = pd.read_csv(OUT.parent / "reassessment_2026-11-18/r05_hek_adar1ko.tsv.gz", sep="\t", index_col=0)
sh = r05.index.intersection(q.index)
summary["hek_threshold_concordance_with_D049"] = {"shared_sites": int(len(sh)), "identical_class": int((r05.loc[sh, "hek_ko_class"] == q.loc[sh, "hek_ko_class_threshold"]).sum()),
    "crosstab": pd.crosstab(r05.loc[sh, "hek_ko_class"], q.loc[sh, "hek_ko_class_threshold"]).to_dict()}
# ---------------- library QC (ADAR expression from STAR gene counts) ----------------
GENES = {"ENSG00000160710": "ADAR", "ENSG00000197381": "ADARB1"}
qc = []
for s in asamp[:6]:
    d = A2W / "a549" / s; lt = (d / f"{s}.library_type").read_text().strip()
    rpg = pd.read_csv(d / f"{s}.ReadsPerGene.out.tab", sep="\t", header=None, skiprows=4, index_col=0)
    cnt = rpg[{"RF": 3, "FR": 2}.get(lt, 1)]; cpm = cnt / cnt.sum() * 1e6; cpm.index = cpm.index.str.split(".").str[0]
    qc.append({"cohort": "A549", "sample": s, "arm": s.rsplit("_R", 1)[0], "library_type": lt, **{f"cpm_{v}": float(cpm.get(k, np.nan)) for k, v in GENES.items()}})
H = D / "intermediate/sa1_controls/align"
for s in hsamp:
    rpg = pd.read_csv(H / f"{s}.ReadsPerGene.out.tab", sep="\t", header=None, skiprows=4, index_col=0)
    cnt = rpg[1]; cpm = cnt / cnt.sum() * 1e6; cpm.index = cpm.index.str.split(".").str[0]
    qc.append({"cohort": "HEK293T", "sample": s, "arm": "WT" if "_WT_" in s else "ADAR1KO", "library_type": "unstranded (col 2 counts)", **{f"cpm_{v}": float(cpm.get(k, np.nan)) for k, v in GENES.items()}})
qc = pd.DataFrame(qc)
qc.to_csv(OUT / "y03_library_qc.tsv", sep="\t", index=False)
summary["adar_cpm_by_arm"] = qc.groupby(["cohort", "arm"]).cpm_ADAR.mean().round(2).reset_index().to_dict("records")
json.dump(summary, open(OUT / "y03_summary.json", "w"), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
print(qc.to_string())
