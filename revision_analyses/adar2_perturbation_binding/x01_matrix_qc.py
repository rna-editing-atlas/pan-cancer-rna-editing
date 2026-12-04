#!/usr/bin/env python3
"""x01: per-cohort editing count matrices (transcript-strand primary; strand-agnostic sensitivity) and library QC
(spec §5–§6). Usage: x01_matrix_qc.py <cohort: a549|pasmc>"""
import sys, json, re
import numpy as np, pandas as pd
from xlib import OUT, WORK, SCR

cohort = sys.argv[1]
W = WORK / cohort
sheet = pd.read_csv({"a549": SCR / "sample_sheet.tsv", "pasmc": SCR.parent / "pasmc_adar_2026-11-19/sample_sheet.tsv", "huvec": SCR.parent / "huvec_adar_2026-11-23/sample_sheet.tsv"}[cohort], sep="\t")
sheet["condition"] = sheet.tumor_normal
U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand"])
key = pd.Series(np.arange(len(U)), index=pd.MultiIndex.from_arrays([U.chrom, U.pos]))
plus = (U.strand == "+").to_numpy()
GENES = {"ENSG00000160710": "ADAR", "ENSG00000197381": "ADARB1", "ENSG00000185736": "ADARB2", "ENSG00000129351": "ILF3"}

def read_quant(f):
    q = pd.read_csv(f, sep="\t", usecols=[0, 1, 6], names=["chrom", "pos", "bc"], header=0, dtype={"chrom": str})
    bc = np.array(q.bc.str.strip("[]").str.split(",").tolist(), dtype=np.int64) if len(q) else np.zeros((0, 4), int)
    i = key.reindex(pd.MultiIndex.from_arrays([q.chrom, q.pos])).to_numpy(); ok = ~np.isnan(i)
    return i[ok].astype(int), bc[ok]

samples = sheet.sample_id.tolist(); n, m = len(U), len(samples)
mats = {mode: (np.zeros((n, m), np.int32), np.zeros((n, m), np.int32)) for mode in ("stranded", "agnostic")}
qc = []
for j, s in enumerate(samples):
    d = W / s
    lt = (d / f"{s}.library_type").read_text().strip()
    for mode in ("stranded", "agnostic"):
        E, R = mats[mode]
        files = [d / f"q_plus/{s}_plus.quant.txt.gz", d / f"q_minus/{s}_minus.quant.txt.gz"] if (mode == "stranded" and lt in ("RF", "FR")) else [d / f"q_all/{s}_all.quant.txt.gz"]
        for f in files:
            i, b = read_quant(f)
            if mode == "stranded" and lt in ("RF", "FR"):     # each file holds only its own strand's sites
                sel = plus[i] if "_plus" in f.name else ~plus[i]; i, b = i[sel], b[sel]
            E[i, j] = np.where(plus[i], b[:, 2], b[:, 1]); R[i, j] = np.where(plus[i], b[:, 0], b[:, 3])
    log = (d / f"{s}.Log.final.out").read_text()
    g = lambda k: float(re.search(re.escape(k) + r"\s*\|\s*([\d.]+)", log).group(1))
    st = pd.read_csv(d / f"{s}.strand.tsv", sep="\t").iloc[0]
    rpg = pd.read_csv(d / f"{s}.ReadsPerGene.out.tab", sep="\t", header=None, skiprows=4, index_col=0)
    col = {"RF": 3, "FR": 2}.get(lt, 1); cnt = rpg[col]; cpm = cnt / cnt.sum() * 1e6
    gid = cpm.index.str.split(".").str[0]; cpm.index = gid
    md = (d / f"{s}.markdup.txt").read_text(); dup = re.search(r"DUPLICATE TOTAL:\s*(\d+)", md); rd = re.search(r"READ:\s*(\d+)", md)
    row = {"sample": s, "condition": sheet.condition[j], "replicate": int(sheet.sample_id[j][-1]), "library_type": lt, "frac_antisense": st.frac_antisense,
           "input_reads": g("Number of input reads"), "uniquely_mapped_pct": g("Uniquely mapped reads %"),
           "duplicate_frac": int(dup.group(1)) / int(rd.group(1)) if dup and rd else np.nan, "assigned_gene_reads": int(cnt.sum())}
    for e, nm in GENES.items(): row[f"cpm_{nm}"] = float(cpm.get(e, np.nan))
    qc.append(row)
qc = pd.DataFrame(qc)
for mode, (E, R) in mats.items():
    np.savez_compressed(W / f"counts_{mode}.npz", edited=E, ref=R, sites=U.index.to_numpy(), samples=np.array(samples))
# library-level editing summaries (stranded): universe mean level over sites measurable (>=10) in all libraries
E, R = mats["stranded"]; C = E + R; meas = C >= 10
allm = meas.all(1); lv = np.where(meas, E / np.maximum(C, 1), np.nan)
qc["sites_measurable"] = meas.sum(0); qc["universe_mean_level_allmeasurable"] = np.nanmean(lv[allm], 0)
qc["sites_measurable_all_libraries"] = int(allm.sum())
# replicate consistency: Spearman correlation of levels (all-measurable sites) and PCA of logits
lg = np.log((E[allm] + .5) / (R[allm] + .5))
rho = pd.DataFrame(lv[allm], columns=samples).corr(method="spearman")
Z = lg - lg.mean(1, keepdims=True); u, sv, vt = np.linalg.svd(Z, full_matrices=False)
qc["PC1"] = vt[0] * sv[0]; qc["PC2"] = vt[1] * sv[1]
ve = (sv ** 2 / (sv ** 2).sum())[:2]
def mad_flag(x):
    out = np.zeros(len(x), bool)
    for c, g in qc.groupby("condition"):
        v = x[g.index]; med = np.median(v); mad = np.median(np.abs(v - med)) * 1.4826
        out[g.index] = np.abs(v - med) > 3 * max(mad, 1e-9) if len(v) >= 3 else False
    return out
qc["outlier_flag_mean_level"] = mad_flag(qc.universe_mean_level_allmeasurable.to_numpy()); qc["outlier_flag_PC1"] = mad_flag(qc.PC1.to_numpy())
qc.to_csv(OUT / f"x01_{cohort}_library_qc.tsv", sep="\t", index=False)
rho.to_csv(OUT / f"x01_{cohort}_spearman_levels.tsv", sep="\t")
json.dump({"pca_var_explained": ve.tolist(), "sites_measurable_all_libraries": int(allm.sum())}, open(OUT / f"x01_{cohort}_pca.json", "w"))
print(qc.drop(columns=["PC1", "PC2"]).to_string()); print("PCA var", ve)
