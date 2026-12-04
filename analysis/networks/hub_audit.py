#!/usr/bin/env python3
"""SA3 scientific QC — audit of the stable editing hubs (D-035).
For every hub_final site (per cancer) collect, from the Gate-3 matrix, expression covariates and SA3 outputs:
  measurement : n measurable (>= 20 reads) / n edited (>= 0.01) in tumour and normal, prevalence, mean/median level,
                median coverage, missingness (fraction of group samples not measurable)
  confounding : Spearman ρ of tumour logit level with AEI, ADAR1 log2CPM, log10 usable pairs, and with marker-based
                immune / stromal proxy scores (ESTIMATE-type proxies, labelled as such; no purity data in GEO cohorts);
                study effect: not estimable (one discovery study per cancer; Q17 caveat)
  reliability : repeat class, dbSNP-any, homopolymer, near-splice, strand status, JACUSA cross-support (union table)
  rewiring    : z, centred z, permutation p, bootstrap frequencies (top 5/10/20 %), z >= 3 bootstrap frequency
  sensitivity : hub call under alternative eligibility (sites restricted to prevalence_T >= 0.5 & mean level >= 0.02;
                and to >= 0.3 / 0.01): is the site still top-10 % degree AND z >= 3 within the restricted set?
Classification (rule fixed before inspection of the table):
  technically_questionable : prevalence_T < 0.5 OR mean_level_T < 0.02 OR median coverage_T < 30 OR
                             missingness_T > 0.5 OR |ρ(level, depth)| >= 0.5 OR non-Alu site with homopolymer flag or dbSNP-any without REDIportal rescue
  unsupported              : (not technically questionable) AND rewiring_z_centered < 2 AND hub lost under restricted eligibility
  provisional              : (not technically questionable) AND fails any of: z_centered >= 3, boot_freq_hub_top10 >= 0.8,
                             hub retained under restricted eligibility, max |ρ| with AEI/ADAR1/immune/stromal < 0.5
  robust                   : passes all of the above
Usage: hub_audit.py --sa3 processed --matrix DIR --union sites_union.tsv.gz --tables results/tables/discovery
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--sa3", required=True); ap.add_argument("--matrix", required=True); ap.add_argument("--union", required=True)
ap.add_argument("--tables", required=True); ap.add_argument("--exclusions", required=True)
a = ap.parse_args(); S = Path(a.sa3); T = Path(a.tables); M = Path(a.matrix)
hubs = pd.read_csv(T / "stable_hubs.tsv", sep="\t")
alld = pd.read_csv(T / "hub_dimensions_all.tsv.gz", sep="\t")
cov = pd.read_csv(S / "discovery/expression/covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"])
cpm = pd.read_parquet(S / "discovery/expression/log2cpm.parquet")
genes = pd.read_csv(S / "discovery/expression/genes.tsv", sep="\t")
sym = genes.set_index("gene_name").gene_id if "gene_name" in genes.columns else None
IMMUNE = ["PTPRC", "CD2", "CD3D", "CD3E", "CD3G", "CD8A", "CD19", "MS4A1", "CD79A", "LCK", "ITGAL", "IL2RG", "CCL5", "GZMB", "NKG7"]
STROMAL = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "PDGFRB", "ACTA2", "SPARC", "THY1", "FN1", "POSTN", "COL5A1", "COL6A3", "MMP2"]


def score(markers, smp):
    ids = [sym[g] for g in markers if sym is not None and g in sym.index]
    if not ids:
        return pd.Series(np.nan, index=smp)
    X = cpm.loc[ids, smp]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0)
    return Z.mean(0)


sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy()
sidx = pd.Index(sites_all)
uni = pd.read_csv(a.union, sep="\t", usecols=["site_id", "strand_status", "repeat_class", "dbsnp_any", "homopolymer", "near_splice", "in_simple_repeat", "ttype"], low_memory=False).set_index("site_id")
rows = []
for c, h in hubs.groupby("cancer"):
    cv = cov[(cov.cancer_type == c) & ~cov.index.isin(excl)]
    T_s = cv.index[cv.tumor_normal == "tumor"].tolist(); N_s = cv.index[cv.tumor_normal == "normal"].tolist()
    idx = sidx.get_indexer(h.site_id)
    lev = pq.read_table(M / "level_wide.parquet", columns=T_s + N_s).to_pandas().to_numpy()[idx]
    er = pq.read_table(M / "er_wide.parquet", columns=T_s + N_s).to_pandas().to_numpy()[idx]
    nT = len(T_s); LT = np.where(er[:, :nT] >= 20, lev[:, :nT], np.nan); LN = np.where(er[:, nT:] >= 20, lev[:, nT:], np.nan)
    imm = score(IMMUNE, T_s); stro = score(STROMAL, T_s)
    dims = alld[alld.cancer == c].set_index("site_id")
    deg_all = dims.deg_L1 + dims.deg_L2
    for k, r in enumerate(h.itertuples()):
        yT = np.log((LT[k] + 0.01) / 1.02 / (1 - (LT[k] + 0.01) / 1.02))
        m = ~np.isnan(yT)
        def rho(v):
            v = np.asarray(v, float); mm = m & ~np.isnan(v)
            return stats.spearmanr(yT[mm], v[mm])[0] if mm.sum() >= 10 else np.nan
        d = {"cancer": c, "site_id": r.site_id, "gene_name": r.gene_name, "region": r.region, "repeat_class": r.repeat_class, "recoding": r.recoding,
             "rediportal_known": r.rediportal_known, "n_tumor": nT, "n_normal": len(N_s), "meas_T": int(m.sum()), "meas_N": int((~np.isnan(LN[k])).sum()),
             "edited_T": int((LT[k] >= 0.01).sum()), "edited_N": int((LN[k] >= 0.01).sum()),
             "prevalence_T": r.prevalence_T, "mean_level_T": r.mean_level_T, "median_level_T": float(np.nanmedian(LT[k])), "median_level_N": float(np.nanmedian(LN[k])),
             "median_cov_T": float(np.nanmedian(er[k, :nT][er[k, :nT] >= 20])) if m.any() else np.nan, "missingness_T": 1 - m.mean(),
             "rho_AEI": rho(cv.loc[T_s, "AEI_pct"]), "rho_ADAR1": rho(cv.loc[T_s, "ADAR_log2cpm"]), "rho_depth": rho(cv.loc[T_s, "log10_pairs"]),
             "rho_immune_proxy": rho(imm.loc[T_s]), "rho_stromal_proxy": rho(stro.loc[T_s]),
             "deg_L1": r.deg_L1, "deg_L2": r.deg_L2, "rewiring_z": r.rewiring_z, "rewiring_z_centered": r.rewiring_z_centered, "rewiring_p_perm": r.rewiring_p_perm,
             "boot_top10": r.boot_freq_hub_top10, "boot_top5": r.boot_freq_hub_top5, "boot_top20": r.boot_freq_hub_top20}
        u = uni.loc[r.site_id] if r.site_id in uni.index else None
        if u is not None:
            d.update({"strand_status": u.strand_status, "dbsnp_any": u.dbsnp_any, "homopolymer": u.homopolymer, "near_splice": u.near_splice, "simple_repeat": u.in_simple_repeat, "jacusa_type": u.ttype})
        # alternative eligibility: hub call within restricted site sets
        for tag, (pmin, lmin) in {"strict": (0.5, 0.02), "moderate": (0.3, 0.01)}.items():
            sub = dims[(dims.prevalence_T >= pmin) & (dims.mean_level_T >= lmin)]
            dsub = (sub.deg_L1 + sub.deg_L2)
            thr = np.nanpercentile(dsub[dsub > 0], 90) if (dsub > 0).any() else np.inf
            inside = r.site_id in sub.index
            d[f"hub_{tag}"] = bool(inside and deg_all[r.site_id] >= thr and r.rewiring_z >= 3)
            d[f"deg_pct_{tag}"] = float((dsub < deg_all[r.site_id]).mean()) if inside else np.nan
        rows.append(d)
A = pd.DataFrame(rows)
tq = (A.prevalence_T < 0.5) | (A.mean_level_T < 0.02) | (A.median_cov_T < 30) | (A.missingness_T > 0.5) | (A.rho_depth.abs() >= 0.5) | \
     ((A.repeat_class != "Alu") & (A.get("homopolymer", False).astype(bool) | (A.get("dbsnp_any", False).astype(bool) & ~A.rediportal_known.astype(bool))))
maxrho = A[["rho_AEI", "rho_ADAR1", "rho_immune_proxy", "rho_stromal_proxy"]].abs().max(1)
rob_fail = (A.rewiring_z_centered < 3).astype(int) + (A.boot_top10 < 0.8).astype(int) + (~A.hub_strict).astype(int) + (maxrho >= 0.5).astype(int)
cls = np.where(tq, "technically_questionable", np.where((A.rewiring_z_centered < 2) & ~A.hub_strict, "unsupported", np.where(rob_fail > 0, "provisional", "robust")))
A["max_abs_rho_confounder"] = maxrho; A["n_robustness_failures"] = rob_fail; A["classification"] = cls
reasons = []
for i, r in A.iterrows():
    rs = []
    if r.prevalence_T < 0.5: rs.append(f"prevalence_T={r.prevalence_T:.2f}<0.5")
    if r.mean_level_T < 0.02: rs.append(f"mean_level_T={r.mean_level_T:.3f}<0.02")
    if r.median_cov_T < 30: rs.append(f"median_cov_T={r.median_cov_T:.0f}<30")
    if r.missingness_T > 0.5: rs.append(f"missingness_T={r.missingness_T:.2f}>0.5")
    if abs(r.rho_depth) >= 0.5: rs.append(f"rho_depth={r.rho_depth:.2f}")
    if r.repeat_class != "Alu" and (bool(r.get("homopolymer", False)) or (bool(r.get("dbsnp_any", False)) and not bool(r.rediportal_known))): rs.append("non-Alu with homopolymer/unrescued dbSNP flag")
    if r.rewiring_z_centered < 3: rs.append(f"z_centered={r.rewiring_z_centered:.2f}<3")
    if r.boot_top10 < 0.8: rs.append(f"boot_top10={r.boot_top10:.2f}<0.8")
    if not r.hub_strict: rs.append("hub lost under strict eligibility")
    if maxrho[i] >= 0.5: rs.append(f"max|rho|confounder={maxrho[i]:.2f}")
    reasons.append(";".join(rs))
A["reasons"] = reasons
A.to_csv(T / "hub_audit.tsv", sep="\t", index=False)
print(A.groupby(["cancer", "classification"]).size().unstack(fill_value=0).to_string())
print(A.classification.value_counts().to_dict())
