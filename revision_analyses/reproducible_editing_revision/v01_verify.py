#!/usr/bin/env python3
"""Revision 2026-11-18 (D-050), focused verification of the evidence behind the revised narrative.
A. replication counts, definitions, families; cohort-specific FDR; random-effects sensitivity; relation to the 442.
B. representative-locus selection (documented rule) and reliability (coverage, leave-one-patient/cohort-out, clustering,
   annotation).
C. LUAD decreases: replication and adjustment persistence; ADARB1 change; locus/gene clustering; leave-one-patient-out;
   per-patient consistency; cross-cancer comparison (specificity); coverage; composition proxies; LUSC (7 pairs).
Reads existing outputs only. Writes results/reproducible_editing_revision/v01_*."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; D = Path("data")
R49 = ROOT / "results/adjustment_reassessment"; OUT = ROOT / "results/reproducible_editing_revision"; NL = D / "processed/reassessment_2026-11-18"
A = ROOT / "results/tables/audit"
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
logit = lambda L: np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))
log = {}
def say(k, v):
    log[k] = v; print(k, "=", v)
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C1 = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
V0 = pd.read_csv(R49 / "r04_validation_C1_M0.tsv.gz", sep="\t", index_col=0)
WV = pd.read_csv(A / "meta_all_models_validation.tsv.gz", sep="\t", index_col=0)
PC = pd.read_csv(A / "per_cancer_effects_discovery.tsv.gz", sep="\t", index_col=0)
vc = ["HNSC", "KIRC", "LIHC", "LUAD"]

# ---------------- A ----------------
t = V0[V0.val_cohorts_testable > 0]
say("A.C1_sites", len(V0)); say("A.C1_testable", len(t)); say("A.C1_not_testable", int((V0.val_cohorts_testable == 0).sum()))
cls = V0.val_class.value_counts().to_dict(); say("A.class_counts", cls)
say("A.replicated_strong_plus_fdr", cls.get("strong", 0) + cls.get("fdr", 0))
# check 'strong' definition: pooled FDR<0.05 AND >=2 cohorts with nominal one-sided P<0.05 (cohort-level nominal, not FDR)
st = t[t.val_class == "strong"]
say("A.strong_all_pooledFDR<0.05", bool((st.val_pooled_fdr1 < 0.05).all())); say("A.strong_min_cohorts_nominal", int(st.val_cohorts_nominal.min()))
say("A.testable_by_n_cohorts", t.val_cohorts_testable.value_counts().sort_index().to_dict())
# cohort-specific BH (within cohort, over C1 sites testable in that cohort; one-sided in discovery direction)
cf = pd.DataFrame(index=t.index)
for c in vc:
    p = t.get(f"val_{c}_p1")
    if p is None: continue
    ok = p.notna(); q = pd.Series(np.nan, index=t.index); q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    eff = t[f"val_{c}_effect"]; d0 = T.loc[t.index, "M0_effect"]
    cf[c] = (q < 0.05) & (np.sign(eff) == np.sign(d0))
    say(f"A.cohort_{c}_testable", int(ok.sum())); say(f"A.cohort_{c}_fdr05_same_dir", int(cf[c].sum()))
ncf = cf.sum(1)
say("A.sites_cohortFDR_ge1", int((ncf >= 1).sum())); say("A.sites_cohortFDR_ge2", int((ncf >= 2).sum()))
say("A.strong_with_ge2_cohortFDR", int((ncf.reindex(st.index) >= 2).sum()))
# random-effects (DL) pooled sensitivity across testable cohorts
def dl(e, s):
    w = 1 / s ** 2; fe = (w * e).sum() / w.sum(); Q = (w * (e - fe) ** 2).sum(); C = w.sum() - (w ** 2).sum() / w.sum()
    t2 = max(0, (Q - (len(e) - 1)) / C) if (len(e) > 1 and C > 0) else 0; wr = 1 / (s ** 2 + t2); return (wr * e).sum() / wr.sum(), np.sqrt(1 / wr.sum())
pr = []
for s, r in t.iterrows():
    e = np.array([r[f"val_{c}_effect"] for c in vc if pd.notna(r.get(f"val_{c}_effect"))]); se = np.array([r[f"val_{c}_se"] for c in vc if pd.notna(r.get(f"val_{c}_effect"))])
    m, sm = dl(e, se); d0 = np.sign(T.at[s, "M0_effect"]); pr.append(stats.norm.sf(d0 * m / sm))
qre = multipletests(pr, method="fdr_bh")[1]
say("A.random_effects_pooled_fdr05", int((qre < 0.05).sum()))
# 442 validation-only meta (random effects, two-sided, BH over all validation-testable sites, no discovery input)
v442 = set(WV.index[WV[M0 + "__fdr_re"] < 0.05]); say("A.validation_only_tested", int(WV[M0 + "__p_re"].notna().sum())); say("A.validation_only_fdr05", len(v442))
rep = set(t.index[t.val_class.isin(["strong", "fdr"])])
say("A.442_in_C1", len(v442 & set(V0.index))); say("A.442_in_C1_replicated", len(v442 & rep))
say("A.442_same_sign_as_discovery_among_C1", int(sum(np.sign(WV.at[s, M0 + "__effect_re"]) == np.sign(T.at[s, "M0_effect"]) for s in v442 & set(V0.index))))
say("A.replicated_not_in_442", len(rep - v442))
# frozen confirmatory Track 1 test (set-level): from frozen validation summary
vs = pd.read_csv(ROOT / "results/tables/validation/set_verdicts.tsv", sep="\t")
say("A.frozen_set_verdicts", vs[["set", "test", "testable", "same_sign", "sign_agreement", "binomial_p"]].to_dict("records"))

# ---------------- B: representative loci ----------------
SA = C1[C1.shortlist == "A"].copy()
def locus_ids(df):
    df = df.sort_values(["chrom", "pos"]); lid, prev, k = [], None, 0
    for r in df.itertuples():
        if prev is None or r.chrom != prev[0] or r.pos - prev[1] > 1000: k += 1
        lid.append(k); prev = (r.chrom, r.pos)
    return pd.Series(lid, index=df.index)
SA["locus"] = locus_ids(SA); say("B.shortlistA_sites", len(SA)); say("B.shortlistA_loci_1kb", int(SA.locus.nunique())); say("B.shortlistA_genes", int(SA.gene_name.nunique()))
SA["context"] = np.where(SA.recoding.astype(bool), "recoding CDS", np.where(SA.region == "UTR3", np.where(SA.repeat_class == "Alu", "3'UTR Alu", "3'UTR non-Alu"), np.where(SA.region.isin(["exon_nc"]), "non-coding exon", SA.region)))
SA["min_abs_dfrac"] = np.minimum(SA.disc_dfrac_pooled.abs(), SA.val_dfrac_pooled.abs())
SA["sites_in_locus"] = SA.groupby("locus").locus.transform("size")
elig = SA[(SA.M0v_val_class == "strong") & (SA.M0_k >= 4) & (SA.M0v_val_cohorts_testable >= 3) & ~SA.info_low_coverage.astype(bool)
          & ~SA.info_ko_persistent.astype(bool) & (SA.M0_loco_max_p < 0.05)]
best = elig.sort_values("min_abs_dfrac", ascending=False).drop_duplicates("locus")
say("B.eligible_sites", len(elig)); say("B.eligible_loci", int(best.shape[0]))
best[["gene_name", "context", "region", "repeat_class", "min_abs_dfrac", "disc_dfrac_pooled", "val_dfrac_pooled", "M0_k", "M0v_val_cohorts_testable", "M0v_val_cohorts_nominal", "sites_in_locus", "hek_ko_class"]].to_csv(OUT / "v01_representative_eligible_loci.tsv", sep="\t")
# rule: top locus by min |Δfraction| within each context, then fill to 6 by overall rank (distinct genes)
pick = []
for ctx in ["3'UTR Alu", "3'UTR non-Alu", "non-coding exon", "recoding CDS", "intron"]:
    b = best[(best.context == ctx) & ~best.gene_name.isin([T.at[s, "gene_name"] for s in pick])]
    if len(b): pick.append(b.index[0])
for s in best.index:
    if len(pick) >= 6: break
    if T.at[s, "gene_name"] not in [T.at[x, "gene_name"] for x in pick]: pick.append(s)
say("B.representative_sites", {s: f"{T.at[s,'gene_name']} ({SA.at[s,'context']})" for s in pick})
# reliability per representative + reference sites
REF = {"chr8:102829408:-:T>C": "AZIN1 S367G (reference)", "chrX:154351582:-:T>C": "FLNA Q2341R (reference)"}
L = {k: pd.read_parquet(NL / f"{k}_level.parquet") for k in ("discovery", "validation")}; Cv = {k: pd.read_parquet(NL / f"{k}_cov.parquet") for k in ("discovery", "validation")}
P = {k: pd.read_csv(R49 / f"r03_pairs_{k}.tsv", sep="\t") for k in ("discovery", "validation")}
def pair_data(s, SET, cancers=None):
    out = []
    for c, p in P[SET].groupby("cancer"):
        if cancers and c not in cancers: continue
        lt, ln = L[SET].loc[s, p.tumour].to_numpy(), L[SET].loc[s, p.normal].to_numpy(); ct, cn = Cv[SET].loc[s, p.tumour].to_numpy(), Cv[SET].loc[s, p.normal].to_numpy()
        ok = (ct >= 20) & (cn >= 20)
        if ok.sum() < 10: continue
        out.append(pd.DataFrame({"cancer": c, "patient": p.patient.to_numpy()[ok], "lvt": lt[ok], "lvn": ln[ok], "cvt": ct[ok], "cvn": cn[ok]}))
    return pd.concat(out) if out else pd.DataFrame()
rows = []
for s in pick + list(REF):
    rec = {"site_id": s, "label": REF.get(s, T.at[s, "gene_name"] if s in T.index else s)}
    for SET in ("discovery", "validation"):
        d = pair_data(s, SET)
        if not len(d): continue
        d["dy"] = logit(d.lvt) - logit(d.lvn); d["df"] = d.lvt - d.lvn
        pcs = d.groupby("cancer").agg(n=("dy", "size"), m=("dy", "mean"), sd=("dy", "std"), mf=("df", "mean"))
        pcs["se"] = pcs.sd / np.sqrt(pcs.n)
        w = 1 / pcs.se ** 2; pooled = (w * pcs.m).sum() / w.sum(); pse = np.sqrt(1 / w.sum())
        # leave-one-patient-out: max |change| in pooled (fixed-effect) effect and sign stability
        loo = []
        for i in range(len(d)):
            dd = d.drop(d.index[i]) if False else d.iloc[np.r_[0:i, i + 1:len(d)]]
            g = dd.groupby("cancer").dy.agg(["mean", "std", "size"]); g = g[g["size"] >= 3]; se = g["std"] / np.sqrt(g["size"]); ww = 1 / se ** 2
            loo.append((ww * g["mean"]).sum() / ww.sum())
        loco = []
        if len(pcs) > 1:
            for c in pcs.index:
                q = pcs.drop(c); ww = 1 / q.se ** 2; m_ = (ww * q.m).sum() / ww.sum(); s_ = np.sqrt(1 / ww.sum()); loco.append(2 * stats.norm.sf(abs(m_ / s_)))
        pre = "disc" if SET == "discovery" else "val"
        rec.update({f"{pre}_pairs": len(d), f"{pre}_cohorts": len(pcs), f"{pre}_median_cov": float(np.median(np.r_[d.cvt, d.cvn])),
                    f"{pre}_min_median_cov_cohort": float(d.groupby("cancer").apply(lambda g: np.median(np.r_[g.cvt, g.cvn])).min()),
                    f"{pre}_mean_T": d.lvt.mean(), f"{pre}_mean_N": d.lvn.mean(), f"{pre}_mean_dfrac": d.df.mean(),
                    f"{pre}_dfrac_ci95": f"{d.df.mean() - 1.96 * d.df.std() / np.sqrt(len(d)):+.3f} to {d.df.mean() + 1.96 * d.df.std() / np.sqrt(len(d)):+.3f}",
                    f"{pre}_pooled_logit": pooled, f"{pre}_pooled_se": pse, f"{pre}_frac_pairs_same_sign": float((np.sign(d.dy) == np.sign(pooled)).mean()),
                    f"{pre}_loo_patient_min": float(min(loo)), f"{pre}_loo_patient_max": float(max(loo)), f"{pre}_loo_patient_sign_stable": bool(all(np.sign(x) == np.sign(pooled) for x in loo)),
                    f"{pre}_leave_one_cohort_max_p": float(max(loco)) if loco else np.nan,
                    f"{pre}_per_cohort": "; ".join(f"{c}: n={int(r.n)}, Δfrac {r.mf:+.3f}, logit {r.m:+.2f}±{1.96*r.se:.2f}" for c, r in pcs.iterrows())})
    if s in T.index:
        r = T.loc[s]
        rec.update({"strand": r.strand, "gene": r.gene_name, "region": r.region, "repeat": r.repeat_class, "vep": r.vep_Consequence, "aa": r.vep_Amino_acids,
                    "protein_pos": r.vep_Protein_position, "rediportal": r.rediportal_known, "dbsnp_any": r.dbsnp157_any_snv, "hek_ko": r.hek_ko_class,
                    "genotype_flag": r.flag_snp_genotype_suspect, "tn_r": r.disc_tn_pearson_r_pooled, "median_level_all": r.disc_median_level_all,
                    "candidate_sites_within_1kb": int(((C1.chrom == r.chrom) & ((C1.pos - r.pos).abs() <= 1000)).sum())})
    rows.append(rec)
REP = pd.DataFrame(rows).set_index("site_id"); REP.to_csv(OUT / "v01_representative_reliability.tsv", sep="\t")
print(REP.T.to_string()[:6000])
# VEP annotation detail for recoding / representative
an = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "vep_Feature", "vep_Codons", "vep_CANONICAL", "vep_STRAND", "gene_id", "strand"]).set_index("site_id")
say("B.vep_detail", an.reindex(pick + list(REF)).astype(str).to_dict("index"))

# ---------------- C: LUAD ----------------
LU = T2[T2.cancer == "LUAD"].set_index("site_id"); dn = LU[LU.disc_effect < 0]; up = LU[LU.disc_effect > 0]
V2 = pd.read_csv(R49 / "r04_validation_C2.tsv.gz", sep="\t")
for m in ("M0", "M1", "PD1"):
    v = V2[(V2.cancer == "LUAD") & (V2.model == m)].set_index("site_id")
    for nm, ix in (("decrease", dn.index), ("increase", up.index)):
        q = v.loc[v.index.intersection(ix)]; q = q[q.val_class != "not_testable"]
        say(f"C.LUAD_{nm}_{m}_replicated/testable", f"{int(q.val_class.isin(['strong','fdr']).sum())}/{len(q)}")
say("C.LUAD_decrease_sites", len(dn)); say("C.LUAD_decrease_genes", int(dn.gene_name.nunique()))
dl_ = dn.copy(); dl_["locus"] = locus_ids(dl_); say("C.LUAD_decrease_loci_1kb", int(dl_.locus.nunique()))
tst = dl_[dl_.val_class.notna() & (dl_.val_class != "not_testable")]
lr = tst.groupby("locus").val_class.apply(lambda x: x.isin(["strong", "fdr"]).any())
say("C.LUAD_decrease_testable_loci", len(lr)); say("C.LUAD_decrease_replicated_loci(any site)", int(lr.sum()))
lr1 = tst.sort_values("disc_p").drop_duplicates("locus").val_class.isin(["strong", "fdr"])
say("C.LUAD_decrease_replicated_loci(lead site)", f"{int(lr1.sum())}/{len(lr1)}")
top = tst.groupby("gene_name").size().sort_values(ascending=False); say("C.LUAD_decrease_testable_sites_top_genes", top.head(8).to_dict())
# leave-one-patient-out in validation LUAD (decreases): recompute per-site one-sided t, BH over testable decreases
pv = P["validation"][P["validation"].cancer == "LUAD"]; ids = [s for s in tst.index]
lt = L["validation"].loc[ids, pv.tumour].to_numpy(); ln = L["validation"].loc[ids, pv.normal].to_numpy()
ok = (Cv["validation"].loc[ids, pv.tumour].to_numpy() >= 20) & (Cv["validation"].loc[ids, pv.normal].to_numpy() >= 20)
DY = np.where(ok, logit(lt) - logit(ln), np.nan)
def rep_count(DYm):
    n = (~np.isnan(DYm)).sum(1); m = np.nanmean(DYm, 1); sd = np.nanstd(DYm, 1, ddof=1); tt = m / (sd / np.sqrt(n))
    p = stats.t.sf(-tt, n - 1); val = n >= 10; q = np.full(len(p), np.nan); q[val] = multipletests(p[val], method="fdr_bh")[1]
    return int(np.nansum(q < 0.05)), int(val.sum())
base = rep_count(DY); say("C.LUAD_val_recomputed_decrease_replicated(BH within decreases only)", base)
loo = [rep_count(np.delete(DY, i, axis=1)) for i in range(DY.shape[1])]
say("C.LUAD_val_LOO_patient_replicated_range", [min(x[0] for x in loo), max(x[0] for x in loo)])
# per-patient consistency: per patient, fraction of decrease sites with Δ<0, both cohorts
cons = []
for SET in ("discovery", "validation"):
    pp = P[SET][P[SET].cancer == "LUAD"]; ids2 = [s for s in dn.index]
    a = L[SET].loc[ids2, pp.tumour].to_numpy(); b = L[SET].loc[ids2, pp.normal].to_numpy()
    k = (Cv[SET].loc[ids2, pp.tumour].to_numpy() >= 20) & (Cv[SET].loc[ids2, pp.normal].to_numpy() >= 20)
    dd = np.where(k, logit(a) - logit(b), np.nan); dfr = np.where(k, a - b, np.nan)
    for j, pat in enumerate(pp.patient):
        cons.append({"set": SET, "patient": pat, "tumour": pp.tumour.iloc[j], "normal": pp.normal.iloc[j], "sites": int((~np.isnan(dd[:, j])).sum()),
                     "frac_sites_decreased": float(np.nanmean(dd[:, j] < 0)), "mean_dlogit": float(np.nanmean(dd[:, j])), "mean_dfrac": float(np.nanmean(dfr[:, j]))})
CONS = pd.DataFrame(cons)
cov = {SET: pd.read_csv(D / f"processed/{SET}/expression/covariates.tsv", sep="\t").set_index("sample") for SET in ("discovery", "validation")}
SIGS = {"alveolar": "AGER EMP2 CLIC5 RTKN2 SFTPC SFTPA1 SFTPA2 SFTPD LAMP3".split(), "endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN".split(),
        "stromal": "COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRB ACTA2 SPARC THY1 FN1 POSTN COL5A1 COL6A3 MMP2".split(),
        "immune": "PTPRC CD2 CD3D CD3E CD3G CD8A CD19 MS4A1 CD79A LCK ITGAL IL2RG CCL5 GZMB NKG7".split()}
for SET in ("discovery", "validation"):
    E = D / f"processed/{SET}/expression"; cpm = pd.read_parquet(E / "log2cpm.parquet"); g = pd.read_csv(E / "genes.tsv", sep="\t")
    sym = g.drop_duplicates("gene_name").set_index("gene_name").gene_id; m = CONS.set == SET; cs = CONS[m]
    smp = list(cs.tumour) + list(cs.normal)
    for k, gl in SIGS.items():
        ids3 = [sym[x] for x in gl if x in sym.index]; X = cpm.loc[ids3, smp]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
        CONS.loc[m, f"d_{k}"] = Z[cs.tumour].to_numpy() - Z[cs.normal].to_numpy()
    for k, col in (("ADARB1", "ADARB1_log2cpm"), ("ADAR1", "ADAR_log2cpm"), ("AEI", "AEI_pct")):
        CONS.loc[m, f"d_{k}"] = cov[SET].loc[cs.tumour, col].to_numpy() - cov[SET].loc[cs.normal, col].to_numpy()
    # ADARB1 vs signatures within normal lung
    nz = {}
    for k, gl in SIGS.items():
        ids3 = [sym[x] for x in gl if x in sym.index]; X = cpm.loc[ids3, list(cs.normal)]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
        nz[k] = round(float(stats.spearmanr(Z, cov[SET].loc[cs.normal, "ADARB1_log2cpm"])[0]), 3)
    say(f"C.{SET}_normal_lung_rho_ADARB1_vs_signature", nz)
CONS.to_csv(OUT / "v01_luad_per_patient.tsv", sep="\t", index=False)
for SET in ("discovery", "validation"):
    cs = CONS[CONS.set == SET]
    say(f"C.{SET}_patients", len(cs)); say(f"C.{SET}_median_frac_sites_decreased", round(float(cs.frac_sites_decreased.median()), 3))
    say(f"C.{SET}_patients_majority_decreased", f"{int((cs.frac_sites_decreased > 0.5).sum())}/{len(cs)}")
    say(f"C.{SET}_median_dADARB1", round(float(cs.d_ADARB1.median()), 3)); say(f"C.{SET}_wilcoxon_p_dADARB1", float(stats.wilcoxon(cs.d_ADARB1).pvalue))
    say(f"C.{SET}_patients_ADARB1_down", f"{int((cs.d_ADARB1 < 0).sum())}/{len(cs)}")
    cr = {k: round(float(stats.spearmanr(cs.mean_dlogit, cs[f"d_{k}"])[0]), 3) for k in ("ADARB1", "ADAR1", "AEI", "alveolar", "endothelial", "stromal", "immune")}
    say(f"C.{SET}_rho_patient_mean_dlogit_vs", cr)
    # partial correlation with ADARB1 controlling alveolar + endothelial (rank-based)
    rk = cs[["mean_dlogit", "d_ADARB1", "d_alveolar", "d_endothelial"]].rank()
    Xc = np.column_stack([np.ones(len(rk)), rk.d_alveolar, rk.d_endothelial])
    res = lambda y: y - Xc @ np.linalg.lstsq(Xc, y, rcond=None)[0]
    say(f"C.{SET}_partial_rho_dlogit_ADARB1_given_alveolar_endothelial", round(float(np.corrcoef(res(rk.mean_dlogit.to_numpy()), res(rk.d_ADARB1.to_numpy()))[0, 1]), 3))
    say(f"C.{SET}_rho_dADARB1_vs_dalveolar", round(float(stats.spearmanr(cs.d_ADARB1, cs.d_alveolar)[0]), 3))
# coverage of LUAD decreases
say("C.LUAD_decrease_median_cov", float(dn.disc_median_cov.median())); say("C.LUAD_decrease_diff_meas_flag(|Δ|>=0.25)", int((dn.disc_meas_diff.abs() >= 0.25).sum()))
say("C.LUAD_decrease_cov_coupled(|rho|>=0.3)", int((dn.disc_cov_rho.abs() >= 0.3).sum())); say("C.LUAD_decrease_technical_concern", int(dn.technical_concern.sum()))
# cross-cancer comparison (formal): LUAD-decrease sites in the other discovery cancers
xc = []
for c in ["BRCA", "HNSC", "KIRC", "LIHC", "STAD", "THCA"]:
    e = PC.reindex(dn.index)[f"{M0}__{c}__effect"]; s_ = PC.reindex(dn.index)[f"{M0}__{c}__se"]; n_ = PC.reindex(dn.index)[f"{M0}__{c}__n"]
    ok = (n_ >= 10) & s_.notna() & (s_ > 0)
    eL, sL = dn.disc_effect, dn.disc_se
    z = (eL[ok] - e[ok]) / np.sqrt(sL[ok] ** 2 + s_[ok] ** 2); pz = 2 * stats.norm.sf(np.abs(z)); qz = multipletests(pz, method="fdr_bh")[1] if ok.sum() else []
    pn = 2 * stats.t.sf(np.abs(e[ok] / s_[ok]), n_[ok] - 1)
    xc.append({"cancer": c, "tested": int(ok.sum()), "frac_negative": float((e[ok] < 0).mean()) if ok.sum() else np.nan,
               "nominal_decrease": int(((e[ok] < 0) & (pn < 0.05)).sum()), "nominal_increase": int(((e[ok] > 0) & (pn < 0.05)).sum()),
               "median_effect_other": float(e[ok].median()) if ok.sum() else np.nan, "median_effect_LUAD": float(eL[ok].median()) if ok.sum() else np.nan,
               "interaction_LUAD_more_negative_fdr05": int(((np.asarray(z) < 0) & (np.asarray(qz) < 0.05)).sum()) if ok.sum() else 0})
XC = pd.DataFrame(xc); XC.to_csv(OUT / "v01_luad_cross_cancer.tsv", sep="\t", index=False); print(XC.round(3).to_string(index=False))
log["C.cross_cancer"] = XC.round(3).to_dict("records")
# LUSC (7 pairs; below the n>=10 rule; descriptive only)
cv = cov["discovery"]; lus = cv[(cv.cancer_type == "LUSC") & ~cv.qc_excluded.astype(bool)]
pt = lus[lus.tumor_normal == "tumor"].patient_id; pn_ = lus[lus.tumor_normal == "normal"].patient_id
pairs = [(t_, n_) for p in sorted(set(pt) & set(pn_)) for t_ in pt.index[pt == p] for n_ in pn_.index[pn_ == p]]
if pairs:
    Ts, Ns = [a for a, b in pairs], [b for a, b in pairs]; ids2 = list(dn.index)
    a = L["discovery"].loc[ids2, Ts].to_numpy(); b = L["discovery"].loc[ids2, Ns].to_numpy(); k = (Cv["discovery"].loc[ids2, Ts].to_numpy() >= 20) & (Cv["discovery"].loc[ids2, Ns].to_numpy() >= 20)
    dd = np.where(k, logit(a) - logit(b), np.nan); site_mean = np.nanmean(dd, 1); nmeas = (~np.isnan(dd)).sum(1)
    sel = nmeas >= 5
    say("C.LUSC_pairs", len(pairs)); say("C.LUSC_dADARB1_median", round(float(np.median(cv.loc[Ts, "ADARB1_log2cpm"].to_numpy() - cv.loc[Ns, "ADARB1_log2cpm"].to_numpy())), 3))
    say("C.LUSC_LUADdecrease_sites_measurable_ge5pairs", int(sel.sum())); say("C.LUSC_frac_negative_mean_dlogit", round(float(np.mean(site_mean[sel] < 0)), 3))
    say("C.LUSC_median_site_mean_dlogit", round(float(np.median(site_mean[sel])), 3))
json.dump(log, open(OUT / "v01_verification_log.json", "w"), indent=1, default=str)
