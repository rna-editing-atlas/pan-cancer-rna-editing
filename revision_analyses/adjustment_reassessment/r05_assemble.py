#!/usr/bin/env python3
"""Step 5: assemble the complete candidate assessment tables (C1 site-level; C2 site×cancer), technical-reliability
flags (criteria §7), HEK293T ADAR1-KO annotation, and the pre-specified shortlists (§8)."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, pysam
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]; D = Path("data"); A = ROOT / "results/tables/audit"
OUT = ROOT / "results/adjustment_reassessment"; KO = Path("scratch/reassessment_2026-11-18/ko")
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
MODELS = {"M0": M0, "M1": M1, "PD1": PD1, "M2": "M2_AEI_only", "M3": "M3_ADAR1_only", "M4": "M4_depth_only", "M5": "M5_primary+ADARB1",
          "PD5": "PD5_dAEI+dADAR1+dADARB1+ddepth"}
FLNA, AZIN1 = "chrX:154351582:-:T>C", "chr8:102829408:-:T>C"
W = pd.read_csv(A / "meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
ALL = pd.read_csv(OUT / "r02_all_candidate_sites.tsv", sep="\t").site_id
C1 = set(pd.read_csv(OUT / "r01_C1_sites.tsv", sep="\t").site_id); C2 = pd.read_csv(OUT / "r01_C2_site_cancer.tsv", sep="\t")
s39 = set(W.index[W[M1 + "__fdr_re"] < 0.05]); s60 = set(W.index[W[PD1 + "__fdr_re"] < 0.05])
shared = set(pd.read_csv(ROOT / "results/tables/discovery/pancancer_editing_tn_unadjusted_shared.tsv", sep="\t").site_id)
an = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "chrom", "pos", "strand", "region", "gene_name", "gene_type",
     "vep_Consequence", "vep_SYMBOL", "vep_Amino_acids", "vep_Protein_position", "recoding", "repeat_class", "rediportal_known", "UTR3_seed_sites_gained",
     "UTR3_seed_sites_lost"]).set_index("site_id")
an = an[an.index.isin(set(ALL))]
# dbSNP
npz = np.load(D / "reference/dbsnp157_common_snv/dbsnp157_snv_positions.npz"); vcf = pysam.TabixFile(str(D / "reference/dbsnp157_common_snv/dbsnp157_common_snv.maf001.chr.vcf.gz"))
_pos = {ch: set(an.pos[an.chrom == ch].astype(int)) for ch in an.chrom.unique()}
_hit = {ch: (set(np.asarray(npz[ch])[np.isin(npz[ch], list(_pos[ch]))].tolist()) if ch in npz.files else set()) for ch in _pos}
def dbsnp(ch, pos):
    anyhit = pos in _hit.get(ch, set())
    try: com = any(int(l.split("\t")[1]) == pos for l in vcf.fetch(ch, pos - 1, pos))
    except ValueError: com = False
    return anyhit, com
db = pd.DataFrame([dbsnp(r.chrom, int(r.pos)) for r in an.itertuples()], index=an.index, columns=["dbsnp157_any_snv", "dbsnp157_common_maf001"])
# HEK293T ADAR1-KO
q = {}
for f in sorted(glob.glob(str(KO / "q_*/*.quant.txt.gz"))):
    s = Path(f).name.replace(".quant.txt.gz", ""); t = pd.read_csv(f, sep="\t")
    bc = t["BaseCount[A,C,G,T]"].str.strip("[]").str.split(",", expand=True).astype(int); bc.columns = list("ACGT")
    t = pd.concat([t[["Region", "Position"]], bc], axis=1).set_index(["Region", "Position"]); q[s] = t
kor = []
for s_, r in an.iterrows():
    ref, alt = ("A", "G") if r.strand == "+" else ("T", "C"); rec = {"site_id": s_}
    for smp, t in q.items():
        key = (r.chrom, int(r.pos)); c = int(t.loc[key, ref] + t.loc[key, alt]) if key in t.index else 0
        rec[smp + "_cov"] = c; rec[smp + "_level"] = t.loc[key, alt] / c if c >= 20 else np.nan
    kor.append(rec)
KOT = pd.DataFrame(kor).set_index("site_id")
wt = [c for c in KOT if "HEK_WT" in c and c.endswith("_level")]; ko = [c for c in KOT if "ADAR1KO" in c and c.endswith("_level")]
KOT["hek_wt_level"] = KOT[wt].mean(1); KOT["hek_ko_level"] = KOT[ko].mean(1); KOT["hek_n_wt"] = KOT[wt].notna().sum(1); KOT["hek_n_ko"] = KOT[ko].notna().sum(1)
test = (KOT.hek_n_wt >= 2) & (KOT.hek_n_ko >= 2) & (KOT.hek_wt_level >= 0.02)
KOT["hek_ko_class"] = np.where(~((KOT.hek_n_wt >= 2) & (KOT.hek_n_ko >= 2)), "not_covered",
                       np.where(~test, "unedited_in_WT", np.where(KOT.hek_ko_level <= 0.2 * KOT.hek_wt_level, "ADAR1_dependent", "persistent_in_KO")))
KOT["hek_ko_over_wt"] = np.where(test, KOT.hek_ko_level / KOT.hek_wt_level, np.nan)
KOT.to_csv(OUT / "r05_hek_adar1ko.tsv.gz", sep="\t", compression="gzip")
# discovery / validation descriptive stats
SC = pd.read_csv(OUT / "r03_site_cancer_stats_discovery.tsv.gz", sep="\t"); SV = pd.read_csv(OUT / "r03_site_cancer_stats_validation.tsv.gz", sep="\t")
LD = pd.read_csv(OUT / "r03_site_level_dist_discovery.tsv.gz", sep="\t", index_col=0)
def fisher(rs, ns):
    rs, ns = np.asarray(rs, float), np.asarray(ns, float); k = ~np.isnan(rs) & (ns > 3)
    if not k.any(): return np.nan
    w = ns[k] - 3; return float(np.tanh((np.arctanh(np.clip(rs[k], -0.999, 0.999)) * w).sum() / w.sum()))
def pool(S, prefix):
    out = []
    for s, g in S.groupby("site_id"):
        g = g[g.pairs_measurable >= 10] if (g.pairs_measurable >= 10).any() else g
        w = g.pairs_measurable.to_numpy(float); ok = ~g.mean_dfrac.isna().to_numpy()
        r = {"site_id": s, f"{prefix}_pairs_measurable": int(g.pairs_measurable.sum()), f"{prefix}_pairs_available": int(g.pairs_available.sum()),
             f"{prefix}_mean_level_tumour": np.average(g.mean_level_tumour[ok], weights=w[ok]) if ok.any() else np.nan,
             f"{prefix}_mean_level_normal": np.average(g.mean_level_normal[ok], weights=w[ok]) if ok.any() else np.nan,
             f"{prefix}_dfrac_pooled": np.average(g.mean_dfrac[ok], weights=w[ok]) if ok.any() else np.nan,
             f"{prefix}_median_cov": float(np.nanmedian(np.r_[g.median_cov_tumour, g.median_cov_normal])),
             f"{prefix}_meas_diff_T_minus_N": float(np.average(g.frac_tumour_libs_measurable - g.frac_normal_libs_measurable, weights=g.pairs_available)),
             f"{prefix}_per_cancer": ";".join(f"{x.cancer}:{x.pairs_measurable}p:T{x.mean_level_tumour:.3f}/N{x.mean_level_normal:.3f}:d{x.mean_dfrac:+.3f}" for x in g.itertuples() if pd.notna(x.mean_dfrac))}
        if prefix == "disc":
            r["cov_coupling_median_rho"] = float(np.nanmedian(np.r_[g.rho_level_logcov_tumour, g.rho_level_logcov_normal])) if len(g) else np.nan
            for nm in ("AEI", "ADAR1", "ADARB1", "IMM", "STRO", "depth"):
                r[f"assoc_rho_d{nm}"] = fisher(g[f"rho_dy_d{nm}"], g.pairs_measurable)
        out.append(r)
    return pd.DataFrame(out).set_index("site_id")
PDISC = pool(SC, "disc"); PVAL = pool(SV, "val")
HET = pd.read_csv(OUT / "r04_heterogeneity_M0.tsv.gz", sep="\t", index_col=0)
DEC = pd.read_csv(OUT / "r04_common_universe_decomposition.tsv.gz", sep="\t", index_col=0)
VAL = {t: pd.read_csv(OUT / f"r04_validation_C1_{t}.tsv.gz", sep="\t", index_col=0) for t in ("M0", "M1", "PD1")}
# ---------- C1 site table ----------
T = an.loc[sorted(C1 | s39 | s60 | {FLNA, AZIN1})].copy()
T.insert(0, "in_C1_unadj_sig", T.index.isin(C1)); T.insert(1, "in_shared_2150", T.index.isin(shared)); T.insert(2, "in_M1_39", T.index.isin(s39)); T.insert(3, "in_PD1_60", T.index.isin(s60))
T = T.join(db)
for t, m in MODELS.items():
    for f in ("k", "effect_re", "se_re", "p_re", "fdr_re"):
        if f == "k" and t != "M0": continue
        T[f"{t}_{f.replace('_re', '')}"] = W.loc[T.index, f"{m}__{f}"]
T = T.join(DEC[[c for c in DEC.columns if c.startswith(("M1_", "PD1_", "M5_", "PD5_", "M0_fdr", "M4_retention", "M3_retention"))]])
T = T.join(HET).join(PDISC).join(LD.add_prefix("disc_"))
V0 = VAL["M0"]; T = T.join(V0.add_prefix("M0v_"))
for t in ("M1", "PD1"): T = T.join(VAL[t][["val_pooled_effect", "val_pooled_p1", "val_class"]].add_prefix(f"{t}v_"))
T = T.join(PVAL[["val_dfrac_pooled", "val_mean_level_tumour", "val_mean_level_normal", "val_pairs_measurable"]])
T = T.join(KOT[["hek_wt_level", "hek_ko_level", "hek_ko_over_wt", "hek_ko_class"]])
# §7 flags
geno_like = (T.disc_median_level_all >= 0.35) | (T["disc_frac_libs_ge_0.90"] >= 0.20) | ((T.disc_tn_pearson_r_pooled >= 0.9) & (T["disc_frac_libs_0.35_0.65"] >= 0.30))
T["flag_snp_genotype_suspect"] = geno_like | (T.disc_tn_pearson_r_pooled >= 0.9) | T.dbsnp157_common_maf001
T["flag_differential_measurability"] = T.disc_meas_diff_T_minus_N.abs() >= 0.25
T["flag_coverage_coupled"] = T.cov_coupling_median_rho.abs() >= 0.3
T["flag_measurement_coupled_change"] = T.flag_differential_measurability & T.flag_coverage_coupled
T["technical_concern"] = T.flag_snp_genotype_suspect | T.flag_measurement_coupled_change
T["info_depth_attenuated"] = T.M4_retention < 0.5
T["info_low_coverage"] = T.disc_median_cov < 30
T["info_nonAlu_repeat"] = ~T.repeat_class.isin(["Alu", "nonrepetitive"])
T["info_not_rediportal"] = ~T.rediportal_known.astype(bool)
T["info_ko_persistent"] = T.hek_ko_class.eq("persistent_in_KO")
T["substantial_dfrac_ge_0.05"] = T.disc_dfrac_pooled.abs() >= 0.05
rep = T.M0v_val_class.isin(["strong", "fdr"])
T["shortlist"] = np.where(T.in_C1_unadj_sig & rep & ~T.technical_concern & T["substantial_dfrac_ge_0.05"], "A",
                 np.where(T.in_C1_unadj_sig & T.M0v_val_class.eq("nominal") & ~T.technical_concern & T["substantial_dfrac_ge_0.05"], "B", ""))
T["lost_after_adjustment"] = np.where(T.M1_fdr_cu.ge(0.05) & T.PD1_fdr_cu.ge(0.05), "lost_M1_and_PD1",
                             np.where(T.M1_fdr_cu.ge(0.05), "lost_M1_only", np.where(T.PD1_fdr_cu.ge(0.05), "lost_PD1_only", "retained_both")))
T["focus_subset"] = T.shortlist.eq("A") & T.lost_after_adjustment.ne("retained_both")
T["rank"] = np.nan
order = T[T.shortlist.isin(["A", "B"])].sort_values(["shortlist", "M0v_val_pooled_p1", "M0_p"]).index
T.loc[order, "rank"] = np.arange(1, len(order) + 1)
T.sort_values(["rank", "M0_p"]).to_csv(OUT / "candidate_assessment_C1.tsv.gz", sep="\t", compression="gzip")
print("C1 table", T.shape)
print("technical_concern among C1:", int(T.loc[T.in_C1_unadj_sig, "technical_concern"].sum()), " snp:", int(T.loc[T.in_C1_unadj_sig, "flag_snp_genotype_suspect"].sum()),
      " meas:", int(T.loc[T.in_C1_unadj_sig, "flag_measurement_coupled_change"].sum()))
print("substantial among C1:", int(T.loc[T.in_C1_unadj_sig, "substantial_dfrac_ge_0.05"].sum()))
print(T[T.in_C1_unadj_sig].shortlist.value_counts().to_dict(), "focus:", int(T.focus_subset.sum()))
print(pd.crosstab(T[T.shortlist == "A"].lost_after_adjustment, T[T.shortlist == "A"].PD1_dominant))
# ---------- C2 site×cancer table ----------
V2 = pd.read_csv(OUT / "r04_validation_C2.tsv.gz", sep="\t"); V2m = V2[V2.model == "M0"].set_index(["site_id", "cancer"])
SCi = SC.set_index(["site_id", "cancer"]); SVi = SV.set_index(["site_id", "cancer"])
rows = []
for r in C2.itertuples():
    k = (r.site_id, r.cancer); d = SCi.loc[k] if k in SCi.index else None; v = V2m.loc[k] if k in V2m.index else None; vs = SVi.loc[k] if k in SVi.index else None
    rec = {"site_id": r.site_id, "cancer": r.cancer, "disc_effect": r.effect, "disc_se": r.se, "disc_pairs": r.n, "disc_p": r.p, "disc_fdr_within_cancer": r.fdr_within_cancer,
           "in_meta_universe": r.site_id in W.index[W[M0 + "__p_re"].notna()], "M0_meta_fdr": W[M0 + "__fdr_re"].get(r.site_id, np.nan)}
    if d is not None:
        rec.update({"disc_mean_level_tumour": d.mean_level_tumour, "disc_mean_level_normal": d.mean_level_normal, "disc_dfrac": d.mean_dfrac,
                    "disc_meas_diff": d.frac_tumour_libs_measurable - d.frac_normal_libs_measurable, "disc_tn_r": d.get("tn_pearson_r_cancer", np.nan),
                    "disc_cov_rho": np.nanmedian([d.get("rho_level_logcov_tumour", np.nan), d.get("rho_level_logcov_normal", np.nan)]),
                    "disc_median_cov": np.nanmedian([d.median_cov_tumour, d.median_cov_normal]),
                    **{f"assoc_rho_d{nm}": d.get(f"rho_dy_d{nm}", np.nan) for nm in ("AEI", "ADAR1", "ADARB1", "IMM", "STRO", "depth")}})
    if v is not None:
        rec.update({"val_effect": v.get(f"val_{r.cancer}_effect", np.nan), "val_se": v.get(f"val_{r.cancer}_se", np.nan), "val_n": v.get(f"val_{r.cancer}_n", np.nan),
                    "val_p1": v.get("val_pooled_p1", np.nan), "val_fdr1": v.val_pooled_fdr1, "val_class": v.val_class})
    if vs is not None: rec["val_dfrac"] = vs.get("mean_dfrac", np.nan)
    rows.append(rec)
T2 = pd.DataFrame(rows).set_index("site_id").join(an[["chrom", "pos", "strand", "gene_name", "region", "vep_Consequence", "vep_Amino_acids", "recoding", "repeat_class", "rediportal_known"]]).join(db)
T2 = T2.join(LD[["median_level_all", "frac_libs_ge_0.90", "frac_libs_0.35_0.65", "tn_pearson_r_pooled"]].add_prefix("disc_")).join(KOT[["hek_ko_class", "hek_ko_over_wt"]])
g2 = (T2.disc_median_level_all >= 0.35) | (T2["disc_frac_libs_ge_0.90"] >= 0.20) | ((T2.disc_tn_pearson_r_pooled >= 0.9) & (T2["disc_frac_libs_0.35_0.65"] >= 0.30))
T2["flag_snp_genotype_suspect"] = g2 | (T2.disc_tn_pearson_r_pooled >= 0.9) | (T2.disc_tn_r >= 0.9) | T2.dbsnp157_common_maf001
T2["flag_measurement_coupled_change"] = (T2.disc_meas_diff.abs() >= 0.25) & (T2.disc_cov_rho.abs() >= 0.3)
T2["technical_concern"] = T2.flag_snp_genotype_suspect | T2.flag_measurement_coupled_change
T2["shortlist_C"] = T2.cancer.isin(["HNSC", "KIRC", "LIHC", "LUAD"]) & T2.val_class.isin(["strong", "fdr"]) & ~T2.technical_concern & (T2.disc_dfrac.abs() >= 0.05)
T2.to_csv(OUT / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t", compression="gzip")
print("C2 table", T2.shape); print(T2.groupby("cancer").agg(n=("disc_effect", "size"), up=("disc_effect", lambda x: (x > 0).sum()), concern=("technical_concern", "sum"), shortlistC=("shortlist_C", "sum")).to_string())
