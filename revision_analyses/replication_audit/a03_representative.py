#!/usr/bin/env python3
"""Follow-up a03: representative loci and reference events — the D-050 selection rule re-applied unchanged with the
primary-procedure (P) replication classes (eligibility changes reported, no silent replacement); coverage, annotation, technical
and mapping flags, clustering, opposite-direction neighbours, direction stability. Selected effect sizes are
descriptive: validation outcome is part of the selection rule."""
import json
import numpy as np, pandas as pd
from scipy import stats
import fu_lib as fu
from fu_lib import OUT, R49, R50, D, VC
log = {}
def say(k, v):
    log[k] = v; print(k, "=", v, flush=True)
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C1 = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
V = pd.read_csv(OUT / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", index_col=0)
MAP = pd.read_csv(R50 / "v03_mapping_ambiguity.tsv", sep="\t").set_index("site_id")
OLD = pd.read_csv(R50 / "v01_representative_reliability.tsv", sep="\t").site_id.tolist()
REF = {"chr8:102829408:-:T>C": "AZIN1 S367G (reference)", "chrX:154351582:-:T>C": "FLNA Q2341R (reference)"}

def select(short, cls, ntest):
    SA = C1[short.reindex(C1.index).fillna(False).to_numpy()].copy(); SA["cls"] = cls.reindex(SA.index); SA["ntest"] = ntest.reindex(SA.index)
    SA["locus"] = fu.locus_ids(SA)
    SA["context"] = np.where(SA.recoding.astype(bool), "recoding CDS", np.where(SA.region == "UTR3", np.where(SA.repeat_class == "Alu", "3'UTR Alu", "3'UTR non-Alu"),
                    np.where(SA.region.isin(["exon_nc"]), "non-coding exon", SA.region)))
    SA["min_abs_dfrac"] = np.minimum(SA.disc_dfrac_pooled.abs(), SA.val_dfrac_pooled.abs()); SA["sites_in_locus"] = SA.groupby("locus").locus.transform("size")
    elig = SA[(SA.cls == "strong") & (SA.M0_k >= 4) & (SA.ntest >= 3) & ~SA.info_low_coverage.astype(bool) & ~SA.info_ko_persistent.astype(bool) & (SA.M0_loco_max_p < 0.05)]
    best = elig.sort_values("min_abs_dfrac", ascending=False).drop_duplicates("locus"); pick = []
    for ctx in ["3'UTR Alu", "3'UTR non-Alu", "non-coding exon", "recoding CDS", "intron"]:
        b = best[(best.context == ctx) & ~best.gene_name.isin([T.at[s, "gene_name"] for s in pick])]
        if len(b): pick.append(b.index[0])
    for s in best.index:
        if len(pick) >= 6: break
        if T.at[s, "gene_name"] not in [T.at[x, "gene_name"] for x in pick]: pick.append(s)
    return pick, elig, best, SA
pick_old, elig_old, best_old, _ = select(T.shortlist.eq("A"), T.M0v_val_class, T.M0v_val_cohorts_testable)
pick_new, elig_new, best_new, SA = select(V.shortlist_A_primary, V.val_class, V.val_cohorts_testable)
say("legacy_rule_reproduces_D050_picks", pick_old == OLD[:6]); say("picks_legacy", {s: T.at[s, "gene_name"] for s in pick_old}); say("picks_primary", {s: T.at[s, "gene_name"] for s in pick_new})
say("picks_unchanged", pick_old == pick_new)
say("eligible", {"legacy_sites": len(elig_old), "legacy_loci": len(best_old), "primary_sites": len(elig_new), "primary_loci": len(best_new),
                 "lost_eligibility": {s: T.at[s, "gene_name"] for s in elig_old.index.difference(elig_new.index)}, "gained_eligibility": list(elig_new.index.difference(elig_old.index))})
best_new[["gene_name", "context", "region", "repeat_class", "min_abs_dfrac", "disc_dfrac_pooled", "val_dfrac_pooled", "M0_k", "ntest", "sites_in_locus", "hek_ko_class"]].assign(
    mapping_ambiguous=MAP.mapping_ambiguous.reindex(best_new.index), selected=best_new.index.isin(pick_new)).to_csv(OUT / "a03_representative_eligible_loci.tsv", sep="\t")

L = {k: pd.read_parquet(fu.NL / f"{k}_level.parquet") for k in ("discovery", "validation")}; Cv = {k: pd.read_parquet(fu.NL / f"{k}_cov.parquet") for k in ("discovery", "validation")}
P = {k: pd.read_csv(R49 / f"r03_pairs_{k}.tsv", sep="\t") for k in ("discovery", "validation")}
allc = pd.concat([C1[["chrom", "pos", "M0_effect"]].rename(columns={"M0_effect": "eff"}).assign(src="pan-cancer"),
                  T2[["site_id", "chrom", "pos", "disc_effect", "cancer"]].rename(columns={"disc_effect": "eff"}).set_index("site_id").assign(src=lambda d: "cancer-level " + d.cancer)])
def pdata(s, SET):
    out = []
    for c, p in P[SET].groupby("cancer"):
        lt, ln = L[SET].loc[s, p.tumour].to_numpy(float), L[SET].loc[s, p.normal].to_numpy(float); ct, cn = Cv[SET].loc[s, p.tumour].to_numpy(float), Cv[SET].loc[s, p.normal].to_numpy(float)
        ok = (ct >= 20) & (cn >= 20)
        if ok.sum() < 10: continue
        out.append(pd.DataFrame({"cancer": c, "patient": p.patient.to_numpy()[ok], "lvt": lt[ok], "lvn": ln[ok], "cvt": ct[ok], "cvn": cn[ok]}))
    return pd.concat(out) if out else pd.DataFrame()
rows = []; fsrc = []
for s in pick_new + list(REF):
    r = T.loc[s]; rec = {"site_id": s, "label": REF.get(s, r.gene_name), "selected_by_rule": s in pick_new, "selected_in_D050": s in OLD[:6]}
    for SET, pre in (("discovery", "disc"), ("validation", "val")):
        d = pdata(s, SET)
        if not len(d): continue
        d["dy"] = fu.logit(d.lvt) - fu.logit(d.lvn); d["df"] = d.lvt - d.lvn
        g = d.groupby("cancer").agg(n=("dy", "size"), m=("dy", "mean"), sd=("dy", "std"), mf=("df", "mean"), sdf=("df", "std"), cov=("cvt", lambda x: 0)); g["se"] = g.sd / np.sqrt(g.n)
        g["cov"] = d.groupby("cancer").apply(lambda q: float(np.median(np.r_[q.cvt, q.cvn])), include_groups=False)
        w = 1 / g.se ** 2; pooled = (w * g.m).sum() / w.sum(); sg = np.sign(pooled)
        loo = []
        for i in range(len(d)):
            dd = d.iloc[np.r_[0:i, i + 1:len(d)]]; q = dd.groupby("cancer").dy.agg(["mean", "std", "size"]); q = q[q["size"] >= 3]; ww = 1 / (q["std"] / np.sqrt(q["size"])) ** 2
            loo.append((ww * q["mean"]).sum() / ww.sum())
        loco = [((1 / g.drop(c).se ** 2) * g.drop(c).m).sum() / (1 / g.drop(c).se ** 2).sum() for c in g.index] if len(g) > 1 else []
        n = len(d); m, sd = d.df.mean(), d.df.std(); tq = stats.t.ppf(0.975, n - 1)
        # cohort-stratified (fixed-effect) Δ editing level with CI, alongside the simple pooled mean used in D-050
        wf = 1 / (g.sdf / np.sqrt(g.n)) ** 2; mfe = (wf * g.mf).sum() / wf.sum(); sfe = np.sqrt(1 / wf.sum())
        rec.update({f"{pre}_pairs": n, f"{pre}_cohorts": len(g), f"{pre}_median_cov": float(np.median(np.r_[d.cvt, d.cvn])), f"{pre}_min_cohort_median_cov": float(g["cov"].min()),
                    f"{pre}_min_pairs_cohort": int(g.n.min()), f"{pre}_mean_T": d.lvt.mean(), f"{pre}_mean_N": d.lvn.mean(), f"{pre}_mean_dfrac": m,
                    f"{pre}_dfrac_ci95_low": m - tq * sd / np.sqrt(n), f"{pre}_dfrac_ci95_high": m + tq * sd / np.sqrt(n),
                    f"{pre}_dfrac_cohort_stratified": mfe, f"{pre}_dfrac_cs_ci95_low": mfe - 1.96 * sfe, f"{pre}_dfrac_cs_ci95_high": mfe + 1.96 * sfe,
                    f"{pre}_pooled_logit": pooled, f"{pre}_cohorts_same_direction": f"{int((np.sign(g.m) == sg).sum())}/{len(g)}",
                    f"{pre}_cohorts_opposite": ",".join(g.index[np.sign(g.m) != sg]), f"{pre}_frac_pairs_same_sign": float((np.sign(d.dy) == sg).mean()),
                    f"{pre}_lopo_sign_stable": bool(all(np.sign(x) == sg for x in loo)), f"{pre}_lopo_min": float(min(loo)), f"{pre}_lopo_max": float(max(loo)),
                    f"{pre}_loco_sign_stable": bool(all(np.sign(x) == sg for x in loco)) if loco else np.nan,
                    f"{pre}_per_cohort": "; ".join(f"{c}: n={int(q.n)}, cov {q['cov']:.0f}, Δlevel {q.mf:+.3f}, Δlogit {q.m:+.2f}±{1.96*q.se:.2f}" for c, q in g.iterrows())})
        for c, q in g.iterrows():
            fsrc.append({"site_id": s, "label": rec["label"], "set": "discovery" if SET == "discovery" else "validation", "cohort": c, "pairs": int(q.n), "median_cov": q["cov"], "mean_dfrac": q.mf,
                         "ci95_low": q.mf - stats.t.ppf(0.975, q.n - 1) * q.sdf / np.sqrt(q.n), "ci95_high": q.mf + stats.t.ppf(0.975, q.n - 1) * q.sdf / np.sqrt(q.n), "mean_dlogit": q.m, "se_dlogit": q.se})
    near = allc[(allc.chrom == r.chrom) & ((allc.pos - r.pos).abs() <= 1000)]; nearc1 = near[near.src == "pan-cancer"]
    v = V.loc[s] if s in V.index else None
    rec.update({"gene": r.gene_name, "strand": r.strand, "region": r.region, "repeat": r.repeat_class, "vep": r.vep_Consequence, "aa": r.vep_Amino_acids, "protein_pos": r.vep_Protein_position,
                "rediportal": r.rediportal_known, "dbsnp_any": r.dbsnp157_any_snv, "dbsnp_common": r.dbsnp157_common_maf001, "hek_ko": r.hek_ko_class,
                "flag_genotype_suspect": bool(r.flag_snp_genotype_suspect), "flag_measurement_coupled": bool(r.flag_measurement_coupled_change), "technical_concern": bool(r.technical_concern),
                "info_low_coverage": bool(r.info_low_coverage), "info_depth_attenuated": bool(r.info_depth_attenuated), "info_nonAlu_repeat": bool(r.info_nonAlu_repeat),
                "info_not_rediportal": bool(r.info_not_rediportal), "info_ko_persistent": bool(r.info_ko_persistent), "tn_r": r.disc_tn_pearson_r_pooled, "median_level_all": r.disc_median_level_all,
                "cov_coupling_rho": r.cov_coupling_median_rho, "meas_diff_T_minus_N": r.disc_meas_diff_T_minus_N,
                "mapping_frac_unique_to_origin": MAP.frac_unique_to_origin.get(s, np.nan), "mapping_max_nh": MAP.max_nh.get(s, np.nan), "mapping_ambiguous": bool(MAP.mapping_ambiguous.get(s, False)),
                "mapping_any_window_not_unique": bool(MAP.frac_unique_to_origin.get(s, 1.0) < 1.0),
                "pan_cancer_candidates_within_1kb": len(nearc1), "of_which_same_direction": int((np.sign(nearc1.eff) == np.sign(r.M0_effect)).sum()),
                "cancer_level_candidate_rows_within_1kb": int((near.src != "pan-cancer").sum()),
                "opposite_direction_candidates_within_1kb": "; ".join(f"{i} ({q.src}, {q.eff:+.2f})" for i, q in near[np.sign(near.eff) != np.sign(r.M0_effect)].iterrows()),
                "M0_k": r.M0_k, "M0_I2": r.M0_I2, "disc_meta_effect": r.M0_effect, "disc_meta_fdr": r.M0_fdr,
                "val_class_legacy": r.M0v_val_class, "val_class_primary": v.val_class if v is not None else "", "val_pooled_p_primary": v.val_pooled_p1 if v is not None else np.nan,
                "val_pooled_fdr_primary": v.val_pooled_fdr1 if v is not None else np.nan, "val_cohorts_nominal": v.val_cohorts_nominal if v is not None else np.nan,
                "shortlist_A_primary": bool(v.shortlist_A_primary) if v is not None else False})
    cc = [k for k in ("flag_genotype_suspect", "flag_measurement_coupled", "mapping_ambiguous", "mapping_any_window_not_unique", "info_low_coverage", "info_depth_attenuated", "info_nonAlu_repeat",
                      "info_not_rediportal", "info_ko_persistent", "dbsnp_any") if rec[k]]
    rec["flags_present"] = ", ".join(cc) if cc else "none recorded"
    rows.append(rec)
REP = pd.DataFrame(rows).set_index("site_id"); REP.to_csv(OUT / "a03_representative_reliability.tsv", sep="\t"); pd.DataFrame(fsrc).to_csv(OUT / "a03_representative_per_cohort.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
show = ["label", "disc_pairs", "disc_cohorts", "disc_median_cov", "disc_min_cohort_median_cov", "disc_mean_dfrac", "disc_dfrac_cohort_stratified", "disc_cohorts_same_direction", "disc_cohorts_opposite", "disc_lopo_sign_stable", "disc_loco_sign_stable",
        "val_pairs", "val_cohorts", "val_median_cov", "val_min_cohort_median_cov", "val_mean_dfrac", "val_dfrac_cohort_stratified", "val_cohorts_same_direction", "val_cohorts_opposite", "val_lopo_sign_stable", "val_loco_sign_stable",
        "region", "repeat", "vep", "aa", "hek_ko", "flags_present", "mapping_frac_unique_to_origin", "pan_cancer_candidates_within_1kb", "of_which_same_direction", "cancer_level_candidate_rows_within_1kb",
        "opposite_direction_candidates_within_1kb", "M0_I2", "val_class_legacy", "val_class_primary", "val_pooled_fdr_primary", "val_cohorts_nominal", "shortlist_A_primary"]
print(REP[show].T.to_string())
# known recoding LUAD-decrease events (COG3, COPA) and FLNB neighbour
for nm, s in (("COG3 I635V", None), ("COPA I164V", None)):
    g = nm.split()[0]; q = T2[(T2.cancer == "LUAD") & (T2.gene_name == g) & T2.recoding.astype(bool)]
    for _, x in q.iterrows():
        say(f"LUAD_recoding_{g}", {"site": x.site_id, "aa": x.vep_Amino_acids, "disc_effect": round(x.disc_effect, 3), "disc_dfrac": round(x.disc_dfrac, 3), "levelN": round(x.disc_mean_level_normal, 3), "levelT": round(x.disc_mean_level_tumour, 3),
             "disc_pairs": int(x.disc_pairs), "val_dfrac": round(x.val_dfrac, 3), "val_class_legacy": x.val_class, "technical_concern": bool(x.technical_concern), "genotype_suspect": bool(x.flag_snp_genotype_suspect),
             "mapping_ambiguous": bool(MAP.mapping_ambiguous.get(x.site_id, False)), "mapping_frac_unique": float(MAP.frac_unique_to_origin.get(x.site_id, np.nan)), "median_cov": x.disc_median_cov})
json.dump(log, open(OUT / "a03_log.json", "w"), indent=1, default=str)
