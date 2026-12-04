#!/usr/bin/env python3
"""SA4 (exploratory; protocol §7): expression-signature associations of editing.
No clinical/predictive claim. Signatures are marker-set mean z-scores of log2CPM within (cancer, group):
  ISG   : IFN/dsRNA response (ISG15 IFI6 IFI27 IFI44 IFI44L IFIT1 IFIT2 IFIT3 MX1 MX2 OAS1 OAS2 OAS3 OASL RSAD2 STAT1 IRF7 IRF9 DDX58 IFIH1 CXCL10 ISG20 BST2 XAF1)
  IMM   : immune infiltration proxy (PTPRC CD2 CD3D CD3E CD3G CD8A CD19 MS4A1 CD79A LCK ITGAL IL2RG CCL5 GZMB NKG7)
  STRO  : stromal proxy (COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRB ACTA2 SPARC THY1 FN1 POSTN COL5A1 COL6A3 MMP2)
  PROLIF: proliferation (MKI67 TOP2A CCNB1 BUB1 CDK1 PCNA MCM2 TYMS RRM2 AURKA)
Analyses (Spearman, BH within analysis block):
  A. per (cancer, group): signature ~ AEI, ADAR, ADARB1 (cross-sectional)
  B. paired within-patient: Δsignature (T−N) ~ ΔAEI, ΔADAR, ΔADARB1
  C. per cancer tumour group: editing level (logit, measurable ≥ 20 reads) of the frozen candidate sites (robust hubs, FLNA, AZIN1,
     S_TN) ~ signatures, with partial Spearman given AEI (residualised on AEI) reported alongside
Usage: expression_signatures.py --expr DIR --matrix DIR --exclusions TSV --tables results/tables/discovery --out results/tables/signatures
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats
from statsmodels.stats.multitest import multipletests

SIG = {"ISG": "ISG15 IFI6 IFI27 IFI44 IFI44L IFIT1 IFIT2 IFIT3 MX1 MX2 OAS1 OAS2 OAS3 OASL RSAD2 STAT1 IRF7 IRF9 DDX58 IFIH1 CXCL10 ISG20 BST2 XAF1".split(),
       "IMM": "PTPRC CD2 CD3D CD3E CD3G CD8A CD19 MS4A1 CD79A LCK ITGAL IL2RG CCL5 GZMB NKG7".split(),
       "STRO": "COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRB ACTA2 SPARC THY1 FN1 POSTN COL5A1 COL6A3 MMP2".split(),
       "PROLIF": "MKI67 TOP2A CCNB1 BUB1 CDK1 PCNA MCM2 TYMS RRM2 AURKA".split()}
ap = argparse.ArgumentParser()
ap.add_argument("--expr", required=True); ap.add_argument("--matrix", required=True); ap.add_argument("--exclusions", required=True)
ap.add_argument("--tables", required=True); ap.add_argument("--out", required=True); ap.add_argument("--n_min", type=int, default=10)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); E = Path(a.expr); M = Path(a.matrix); T = Path(a.tables)
cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample"); excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"])
cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t"); sym = genes.drop_duplicates("gene_name").set_index("gene_name").gene_id
cov = cov[~cov.index.isin(excl) & cov.index.isin(cpm.columns)]


def scores(smp):
    S = {}
    for k, g in SIG.items():
        ids = [sym[x] for x in g if x in sym.index]; X = cpm.loc[ids, smp]
        Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0); S[k] = Z.mean(0)
    return pd.DataFrame(S)


def sp(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    return (stats.spearmanr(x[m], y[m]) if m.sum() >= a.n_min else (np.nan, np.nan)) + (int(m.sum()),)


A = []; B = []; C = []
hub = pd.read_csv(T / "hub_audit.tsv", sep="\t"); stn = pd.read_csv(T / "pancancer_editing_tn_adjusted_shared.tsv", sep="\t")
cands = pd.concat([hub[hub.classification == "robust"][["site_id", "gene_name", "cancer"]].assign(set="H_robust"),
                   stn[["site_id", "gene_name"]].assign(cancer="all", set="S_TN"),
                   pd.DataFrame({"site_id": ["chrX:154351582:-:T>C", "chr8:102829408:-:T>C"], "gene_name": ["FLNA", "AZIN1"], "cancer": "all", "set": "control"})]).drop_duplicates("site_id")
sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy(); idx = pd.Index(sites_all).get_indexer(cands.site_id)
for c, cv in cov.groupby("cancer_type"):
    for g in ("tumor", "normal"):
        smp = cv.index[cv.tumor_normal == g].tolist()
        if len(smp) < a.n_min:
            continue
        S = scores(smp); cvs = cv.loc[smp]
        for k in SIG:
            for v in ("AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm"):
                r, p, n = sp(S[k].to_numpy(), cvs[v].to_numpy(float)); A.append({"cancer": c, "group": g, "signature": k, "covariate": v, "rho": r, "p": p, "n": n})
        if g == "tumor":
            lev = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]; er = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
            L = np.where(er >= 20, lev, np.nan); Y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)); aei = cvs.AEI_pct.to_numpy(float)
            for i, r_ in enumerate(cands.itertuples()):
                if r_.cancer not in ("all", c):
                    continue
                for k in SIG:
                    r, p, n = sp(Y[i], S[k].to_numpy())
                    # partial given AEI: residualise both on AEI (rank-based)
                    m = ~np.isnan(Y[i]); rp = np.nan
                    if m.sum() >= a.n_min:
                        ry = Y[i][m] - np.polyval(np.polyfit(aei[m], Y[i][m], 1), aei[m]); rs = S[k].to_numpy()[m] - np.polyval(np.polyfit(aei[m], S[k].to_numpy()[m], 1), aei[m]); rp = stats.spearmanr(ry, rs)[0]
                    C.append({"cancer": c, "set": r_.set, "site_id": r_.site_id, "gene_name": r_.gene_name, "signature": k, "rho": r, "p": p, "n": n, "rho_partial_AEI": rp})
    pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
    if len(pairs) >= a.n_min:
        Ts = [t for t, n in pairs]; Ns = [n for t, n in pairs]; S = scores(Ts + Ns); dS = S.loc[Ts].to_numpy() - S.loc[Ns].to_numpy()
        for j, k in enumerate(SIG):
            for v in ("AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm"):
                d = cv.loc[Ts, v].to_numpy(float) - cv.loc[Ns, v].to_numpy(float); r, p, n = sp(dS[:, j], d)
                B.append({"cancer": c, "signature": k, "covariate": v, "rho_paired_delta": r, "p": p, "n_pairs": n, "mean_delta_signature": float(np.nanmean(dS[:, j]))})
A = pd.DataFrame(A); A["fdr"] = multipletests(A.p.fillna(1), method="fdr_bh")[1]; A.to_csv(out / "sa4_signature_vs_activity.tsv", sep="\t", index=False)
B = pd.DataFrame(B); B["fdr"] = multipletests(B.p.fillna(1), method="fdr_bh")[1]; B.to_csv(out / "sa4_paired_delta_signature_vs_delta_activity.tsv", sep="\t", index=False)
C = pd.DataFrame(C); C["fdr"] = multipletests(C.p.fillna(1), method="fdr_bh")[1]; C.to_csv(out / "sa4_candidate_sites_vs_signatures.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("A: signature ~ AEI (tumour), FDR<0.05 rows:"); print(A[(A.covariate == "AEI_pct") & (A.group == "tumor")].pivot(index="cancer", columns="signature", values="rho").round(2).to_string())
print("A: ISG ~ ADAR (tumour):"); print(A[(A.covariate == "ADAR_log2cpm") & (A.group == "tumor") & (A.signature == "ISG")][["cancer", "rho", "fdr", "n"]].round(3).to_string(index=False))
print("B: paired ΔISG ~ ΔAEI / ΔADAR:"); print(B[B.signature == "ISG"].pivot(index="cancer", columns="covariate", values="rho_paired_delta").round(2).to_string())
print("C: candidate sites with FDR<0.05 vs any signature:", int((C.fdr < 0.05).sum()), "of", len(C)); print(C[C.fdr < 0.05].sort_values("fdr")[["cancer", "set", "gene_name", "signature", "rho", "rho_partial_AEI", "fdr", "n"]].head(25).round(3).to_string(index=False))
