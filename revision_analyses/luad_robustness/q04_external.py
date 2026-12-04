#!/usr/bin/env python3
"""D-057 C7 (GTEx cross-tissue ADARB1 tracking; exploratory) and C8 (Gabay 2022 descriptive) for the LUAD decreases. Plan §Family 3, A2.
C7: Tan et al. 2017 per-tissue mean editing levels (hg38 liftover in data/processed/tier1), tissue median ADAR/ADARB1 RPKM from the same
supplement (samples mapped to tissues through Gabay et al. 2022 Supplementary Data 1). Per site Spearman across tissues (>=20 tissues with a
level). Decreases vs LUAD-tested background (LUAD-eligible, not a LUAD candidate), overall and within Alu / non-Alu; sensitivity without brain."""
import re, warnings
import numpy as np, pandas as pd
from scipy import stats
import qlib as q
from qlib import fu, CAND, DEC, DECM, LU, OUT
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q04"); t1 = q.now()
EXT = q.ROOT / "data/external/tier1_published"
smp = pd.read_csv(q.ROOT / "data/processed/tier1/gtex_tan2017_sample_overall.tsv", sep="\t"); smp["bc"] = smp["Sample ID"].str.replace(".", "-", regex=False)
gb = pd.read_excel(EXT / "gabay2022/suppdata.xlsx", sheet_name="Supplementary Data 1"); smp = smp.merge(gb[["Barcode", "Tissue"]], left_on="bc", right_on="Barcode")
tmed = smp.groupby("Tissue").agg(n=("bc", "size"), ADARB1=("ADARB1 (RPKM)", "median"), ADAR=("ADAR (RPKM)", "median"))
TL = pd.read_csv(q.ROOT / "data/processed/tier1/gtex_tan2017_tissue_levels.tsv.gz", sep="\t")
TL = TL[TL.liftover_status == "mapped"].copy(); TL["key"] = TL.chrom_hg38 + ":" + TL.pos_hg38.astype(int).astype(str)
norm = lambda s: re.sub(r"[^a-z0-9]", "", s.lower())
tiss = [c for c in TL.columns[7:-1]]; gnorm = {norm(t): t for t in tmed.index}; tmap = {}
for t in tiss:
    cand = [g for g in gnorm if norm(t).startswith(g)]
    if cand: tmap[t] = gnorm[max(cand, key=len)]
log("tissue_map", {"tan_tissues": len(tiss), "mapped": len(tmap), "unmapped": [t for t in tiss if t not in tmap]})
tcols = list(tmap); xA = tmed.loc[[tmap[t] for t in tcols], "ADARB1"].to_numpy(); x1 = tmed.loc[[tmap[t] for t in tcols], "ADAR"].to_numpy()
brain = np.array([t.startswith("Brain") for t in tcols])
PCT = pd.read_csv(q.R49 / "r01_per_cancer_tests.tsv.gz", sep="\t"); el = PCT[PCT.cancer == "LUAD"].site_id
U = pd.DataFrame({"site_id": el}); sp = U.site_id.str.split(":", expand=True); U["key"] = sp[0] + ":" + sp[1]; U["chrom"] = sp[0]; U["pos"] = sp[1].astype(int)
U["class"] = np.where(U.site_id.isin(DEC), "591 decreases", np.where(U.site_id.isin(CAND.index[~DECM]), "467 increases", "background"))
ANN = pd.read_csv(q.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class"]).set_index("site_id")
U["alu"] = ANN.repeat_class.reindex(U.site_id).to_numpy() == "Alu"
M = U.merge(TL[["key"] + tcols], on="key", how="inner")
log("matched", M["class"].value_counts().to_dict()); log("universe", U["class"].value_counts().to_dict())
Y = M[tcols].to_numpy(float)


def rho_rows(mask_t):
    ra, r1, nt = [], [], []
    for j in range(len(Y)):
        v = Y[j]; m = np.isfinite(v) & mask_t
        if m.sum() < 20: ra.append(np.nan); r1.append(np.nan); nt.append(int(m.sum())); continue
        ra.append(stats.spearmanr(v[m], xA[m])[0]); r1.append(stats.spearmanr(v[m], x1[m])[0]); nt.append(int(m.sum()))
    return np.array(ra), np.array(r1), np.array(nt)


res = []
for scope, mt in (("all mapped tissues", np.ones(len(tcols), bool)), ("excluding brain (A2)", ~brain)):
    ra, r1, nt = rho_rows(mt); M[f"rho_ADARB1__{scope}"] = ra; M[f"rho_ADAR__{scope}"] = r1; M[f"tissues__{scope}"] = nt
    M["locus"] = fu.locus_ids(M[["chrom", "pos"]]).to_numpy()
    for stratum, sm in (("all", np.ones(len(M), bool)), ("Alu", M.alu.to_numpy()), ("non-Alu", ~M.alu.to_numpy())):
        for stat, v in (("rho_ADARB1", ra), ("rho_ADAR", r1)):
            bg = v[(M["class"] == "background").to_numpy() & sm & np.isfinite(v)]
            for k in ("591 decreases", "467 increases"):
                mk = (M["class"] == k).to_numpy() & sm & np.isfinite(v); cv = v[mk]; lid = M.locus.to_numpy()[mk]
                if len(cv) < 5: continue
                ul = np.unique(lid); grp = [np.where(lid == u)[0] for u in ul]; br = np.random.default_rng(q.SEED); bs = []
                for _ in range(1000):
                    pick = np.concatenate([grp[i] for i in br.integers(0, len(grp), len(grp))]); bs.append(np.median(cv[pick]) - np.median(bg[br.integers(0, len(bg), len(bg))]))
                res.append({"tissues": scope, "stratum": stratum, "statistic": stat, "set": k, "sites": len(cv), "median": float(np.median(cv)), "background_sites": len(bg),
                            "background_median": float(np.median(bg)), "difference": float(np.median(cv) - np.median(bg)), "ci_low": float(np.percentile(bs, 2.5)),
                            "ci_high": float(np.percentile(bs, 97.5)), "mannwhitney_p": float(stats.mannwhitneyu(cv, bg).pvalue)})
R = pd.DataFrame(res); R["bh_within_C7"] = q.bh(R.mannwhitney_p); R.to_csv(OUT / "q04_C7_gtex_summary.tsv", sep="\t", index=False)
M.drop(columns=tcols).to_csv(OUT / "q04_C7_gtex_sites.tsv.gz", sep="\t", index=False, compression="gzip")
tmed.assign(in_analysis=tmed.index.isin(tmap.values())).to_csv(OUT / "q04_C7_tissue_medians.tsv", sep="\t")
log("C7", R.round(3).to_dict("records"))
key = R[(R.stratum == "all") & (R.set == "591 decreases")]
q.ledger("C7", "X (+S A2)", "q04_external.py", "done", "; ".join(f"{r.tissues}: {r.statistic} median {r.median:.2f} vs background {r.background_median:.2f} (diff {r.difference:+.2f}, CI {r.ci_low:+.2f} to {r.ci_high:+.2f}; n {r.sites}/{r.background_sites})" for r in key.itertuples()),
         "q04_C7_*", started=t1)

# ---------------------------------------------------------------- C8 Gabay 2022 descriptive (CDS sites)
t2 = q.now(); X = pd.ExcelFile(EXT / "gabay2022/suppdata.xlsx")
d8 = pd.read_excel(X, "Supplementary Data 8"); d8["site_key"] = d8.chr_hg38 + ":" + d8.position_hg38.astype(str) + ":" + d8.strand_hg38
lk = LU.loc[DEC].assign(site_key=lambda d: d.chrom + ":" + d.pos.astype(str) + ":" + d.strand)
lk["replicated_D056"] = LU.loc[DEC, "val_class"].isin(["strong", "fdr"]).to_numpy()
m8 = lk.reset_index().merge(d8, on="site_key")
for arm in ("ADAR1_OE", "WT", "ADAR2_OE"):
    m8[f"level_{arm}"] = m8[f"tot_G_{arm}"] / (m8[f"tot_A_{arm}"] + m8[f"tot_G_{arm}"])
d6 = pd.read_excel(X, "Supplementary Data 6"); d6["site_key"] = d6.Chromosome + ":" + d6.Postion.astype(str) + ":" + d6.Strand
lungcols = [c for c in d6.columns if c.startswith("Lung_")]
m6 = lk.reset_index().merge(d6[["site_key"] + lungcols], on="site_key")
d2 = pd.read_excel(X, "Supplementary Data 2"); d2["site_key"] = d2.Chromosome + ":" + d2.Postion.astype(str) + ":" + d2.Strand
m2 = lk.reset_index()[["site_id", "site_key"]].merge(d2, on="site_key")
keep = ["site_id", "gene_name", "vep_Amino_acids", "disc_effect", "val_class", "replicated_D056"]
out8 = m8[keep + ["level_ADAR1_OE", "level_WT", "level_ADAR2_OE", "tot_A_WT", "tot_G_WT"]]
out8.to_csv(OUT / "q04_C8_gabay_adar_overexpression.tsv", sep="\t", index=False)
m6[keep + lungcols].to_csv(OUT / "q04_C8_gabay_lung_cell_populations.tsv", sep="\t", index=False)
log("C8", {"sites_in_SD8": len(m8), "sites_in_SD6": len(m6), "sites_in_SD2": len(m2), "SD8": out8.round(4).to_dict("records"), "SD6_lung_columns": lungcols})
q.ledger("C8", "D", "q04_external.py", "done", f"decrease sites present: Gabay SD8 (ADAR OE) {len(m8)}, SD6 (cell populations) {len(m6)}, SD2 (GTEx CDS) {len(m2)}; " +
         "; ".join(f"{r.gene_name} {r.vep_Amino_acids}: WT {r.level_WT:.3f}, ADAR1-OE {r.level_ADAR1_OE:.3f}, ADAR2-OE {r.level_ADAR2_OE:.3f}" for r in out8.itertuples()), "q04_C8_*.tsv", started=t2)
log.save()
