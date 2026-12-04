#!/usr/bin/env python3
"""SA3 scientific QC — cis editing–expression coupling reassessment (D-035).
Same-transcript (host-gene) associations only: edges of l1_cis with host_gene == True, per (cancer, group).
For each site→host edge:
  r_adj, p, fdr      : from sa3_networks (residual–residual masked Pearson; covariates AEI, ADAR1, depth [+cohort]; v0.4 df)
  rho_unadj          : Spearman of logit level vs host log2CPM (no adjustment)
  rho_cov            : Spearman of level vs site read coverage (er) — abundance-dependent measurement check
  rho_expr_cov       : Spearman of host log2CPM vs site coverage — how strongly coverage tracks expression
  rho_host_AEI       : Spearman of host log2CPM vs AEI (shared-activity check)
  rho_imm / rho_stro : Spearman of logit level vs immune / stromal marker proxies (composition check; ESTIMATE-type proxy)
  replication        : same edge in the other group of the cancer (r, fdr); in other cancers (n cancers with fdr < 0.05 same sign)
Meta (DL random effects on Fisher z of r_adj across cancers, tumour and normal separately): sites with consistent host
coupling; BH-FDR; I²; LOCO max p.
Interpretation flags: 'abundance_dependent' if |rho_cov| >= 0.3 and sign(rho_cov) == sign(r_adj);
'activity_shared' if |rho_host_AEI| >= 0.5; 'composition' if max(|rho_imm|, |rho_stro|) >= 0.5.
Usage: cis_coupling.py --net DIR --matrix DIR --expr DIR --exclusions TSV --annot annot.tsv.gz --out results/tables/discovery
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--matrix", required=True); ap.add_argument("--expr", required=True)
ap.add_argument("--exclusions", required=True); ap.add_argument("--annot", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--min_reads", type=int, default=20); ap.add_argument("--n_min", type=int, default=10)
a = ap.parse_args(); out = Path(a.out); M = Path(a.matrix); E = Path(a.expr)
cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample"); excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"])
cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t"); sym = genes.set_index("gene_name").gene_id
ann = pd.read_csv(a.annot, sep="\t", usecols=["site_id", "gene_name", "region", "repeat_class", "recoding", "UTR3_seed_sites_gained", "UTR3_seed_sites_lost", "splice_region_le8nt"], low_memory=False).set_index("site_id")
sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy(); sidx = pd.Index(sites_all)
IMMUNE = ["PTPRC", "CD2", "CD3D", "CD3E", "CD3G", "CD8A", "CD19", "MS4A1", "CD79A", "LCK", "ITGAL", "IL2RG", "CCL5", "GZMB", "NKG7"]
STROMAL = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "PDGFRB", "ACTA2", "SPARC", "THY1", "FN1", "POSTN", "COL5A1", "COL6A3", "MMP2"]


def score(markers, smp):
    ids = [sym[g] for g in markers if g in sym.index]
    X = cpm.loc[ids, smp]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0)
    return Z.mean(0).to_numpy()


def sp(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    return stats.spearmanr(x[m], y[m])[0] if m.sum() >= a.n_min else np.nan


all_edges = []
for cdir in sorted(Path(a.net).iterdir()):
    c = cdir.name
    for g in ("tumor", "normal"):
        f = cdir / g / "l1_cis.tsv.gz"
        if not f.exists():
            continue
        e = pd.read_csv(f, sep="\t"); e = e[e.host_gene].copy()
        if not len(e):
            continue
        smp = cov.index[(cov.cancer_type == c) & (cov.tumor_normal == g) & ~cov.index.isin(excl) & cov.index.isin(pd.Index(pq.ParquetFile(M / "level_wide.parquet").schema.names))].tolist()
        sites = e.site_id.unique(); idx = sidx.get_indexer(sites)
        lev = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]; er = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx].astype(float)
        L = np.where(er >= a.min_reads, lev, np.nan); Y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)); ERm = np.where(er >= a.min_reads, er, np.nan)
        pos = {s: i for i, s in enumerate(sites)}
        aei = cov.loc[smp, "AEI_pct"].to_numpy(float); imm = score(IMMUNE, smp); stro = score(STROMAL, smp)
        G = cpm.reindex(e.gene_id.unique())[smp]
        recs = []
        for r in e.itertuples():
            i = pos[r.site_id]; x = G.loc[r.gene_id].to_numpy(float) if r.gene_id in G.index else np.full(len(smp), np.nan)
            recs.append({"rho_unadj": sp(Y[i], x), "rho_cov": sp(L[i], ERm[i]), "rho_expr_cov": sp(x, ERm[i]), "rho_host_AEI": sp(x, aei), "rho_imm": sp(Y[i], imm), "rho_stro": sp(Y[i], stro),
                         "n_meas": int((~np.isnan(Y[i])).sum()), "mean_level": float(np.nanmean(L[i])), "prevalence": float(np.nanmean(L[i] >= 0.01))})
        e = pd.concat([e.reset_index(drop=True), pd.DataFrame(recs)], axis=1); e["cancer"] = c; e["group"] = g; e["n_samples"] = len(smp)
        all_edges.append(e); print(c, g, len(e), "host edges;", int((e.fdr < 0.05).sum()), "FDR<0.05", flush=True)
A = pd.concat(all_edges, ignore_index=True).rename(columns={"r": "r_adj"})
A["abundance_dependent"] = (A.rho_cov.abs() >= 0.3) & (np.sign(A.rho_cov) == np.sign(A.r_adj))
A["activity_shared"] = A.rho_host_AEI.abs() >= 0.5
A["composition"] = A[["rho_imm", "rho_stro"]].abs().max(1) >= 0.5
# replication in the other group and across cancers
key = ["site_id", "gene_id"]
sig = A[A.fdr < 0.05]
other = A.set_index(key + ["cancer", "group"])
rep_g = []; rep_c = []
for r in A.itertuples():
    og = "normal" if r.group == "tumor" else "tumor"
    k = (r.site_id, r.gene_id, r.cancer, og)
    if k in other.index:
        o = other.loc[k]; rep_g.append(f"r={o.r_adj:.2f};fdr={o.fdr:.2g}")
    else:
        rep_g.append("")
    oc = sig[(sig.site_id == r.site_id) & (sig.gene_id == r.gene_id) & (sig.cancer != r.cancer) & (np.sign(sig.r_adj) == np.sign(r.r_adj))]
    rep_c.append(oc.cancer.nunique())
A["other_group"] = rep_g; A["n_other_cancers_replicating"] = rep_c
A = A.join(ann, on="site_id", rsuffix="_ann")
A.to_csv(out / "cis_host_coupling_all.tsv.gz", sep="\t", index=False, compression="gzip")
S = A.groupby(["cancer", "group"]).agg(n_samples=("n_samples", "first"), host_edges=("site_id", "size"), fdr05=("fdr", lambda v: int((v < 0.05).sum())),
                                       fdr05_pos=("r_adj", lambda v: int(((v > 0) & (A.loc[v.index, "fdr"] < 0.05)).sum())),
                                       fdr05_abundance_dep=("abundance_dependent", lambda v: int((v & (A.loc[v.index, "fdr"] < 0.05)).sum())),
                                       fdr05_activity_shared=("activity_shared", lambda v: int((v & (A.loc[v.index, "fdr"] < 0.05)).sum())),
                                       fdr05_composition=("composition", lambda v: int((v & (A.loc[v.index, "fdr"] < 0.05)).sum())),
                                       unadj_abs_rho_ge03=("rho_unadj", lambda v: int((v.abs() >= 0.3).sum())),
                                       median_abs_r_adj=("r_adj", lambda v: round(float(v.abs().median()), 3)),
                                       fdr05_replicated_other_group=("other_group", lambda v: int(((A.loc[v.index, "fdr"] < 0.05) & v.str.contains("fdr=0\\.0[0-4]|fdr=[0-9.]+e-", regex=True)).sum()))).reset_index()
S.to_csv(out / "cis_host_coupling_summary.tsv", sep="\t", index=False)
# cross-cancer meta of host coupling (Fisher z), per group
meta_rows = []
for g in ("tumor", "normal"):
    sub = A[A.group == g].copy(); sub["z"] = np.arctanh(np.clip(sub.r_adj, -0.999, 0.999)); sub["se"] = 1 / np.sqrt(np.maximum(sub.n - 3, 1))
    for (s, gid), d in sub.groupby(key):
        if d.cancer.nunique() < 2:
            continue
        w = 1 / d.se ** 2; fe = (w * d.z).sum() / w.sum(); Q = (w * (d.z - fe) ** 2).sum(); k = len(d); C = w.sum() - (w ** 2).sum() / w.sum()
        tau2 = max(0, (Q - (k - 1)) / C) if C > 0 else 0; wr = 1 / (d.se ** 2 + tau2); re = (wr * d.z).sum() / wr.sum(); se = np.sqrt(1 / wr.sum())
        I2 = max(0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0
        loco = max(2 * stats.norm.sf(abs(((wr * d.z).sum() - wr.iloc[i] * d.z.iloc[i]) / (wr.sum() - wr.iloc[i]) / np.sqrt(1 / (wr.sum() - wr.iloc[i])))) for i in range(k)) if k > 2 else np.nan
        meta_rows.append({"group": g, "site_id": s, "gene_id": gid, "k_cancers": k, "cancers": ",".join(d.cancer), "z_re": re, "se_re": se, "p_re": 2 * stats.norm.sf(abs(re / se)), "I2": I2,
                          "same_sign_frac": float((np.sign(d.z) == np.sign(re)).mean()), "loco_max_p": loco, "any_abundance_dependent": bool(d.abundance_dependent.any())})
Mt = pd.DataFrame(meta_rows)
if len(Mt):
    Mt["fdr_re"] = np.nan
    for g in ("tumor", "normal"):
        m = Mt.group == g; Mt.loc[m, "fdr_re"] = multipletests(Mt.loc[m, "p_re"], method="fdr_bh")[1]
    Mt = Mt.join(ann[["gene_name", "region", "repeat_class", "recoding"]], on="site_id")
    Mt.sort_values(["group", "fdr_re"]).to_csv(out / "cis_host_coupling_meta.tsv.gz", sep="\t", index=False, compression="gzip")
    Mt[Mt.fdr_re < 0.05].sort_values(["group", "fdr_re"]).to_csv(out / "cis_host_coupling_meta_fdr05.tsv", sep="\t", index=False)
    print(Mt.groupby("group").apply(lambda d: pd.Series({"sites_k_ge2": len(d), "meta_fdr05": int((d.fdr_re < 0.05).sum()), "meta_fdr05_pos": int(((d.fdr_re < 0.05) & (d.z_re > 0)).sum()), "meta_fdr05_I2_lt50": int(((d.fdr_re < 0.05) & (d.I2 < 50)).sum())})).to_string())
pd.set_option("display.width", 250); print(S.to_string(index=False))
