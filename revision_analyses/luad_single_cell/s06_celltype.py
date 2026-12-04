#!/usr/bin/env python3
"""D-058 S06: Maynard cell QC + analysis groups (plan E0 'Cell typing' + amendment B2). Reads STARsolo NoDedup gene counts of every
finished batch; marker scores = mean z-scored log1p(CPM) per marker set; Maynard labels take precedence for epithelial cells.
Writes s06_cells.tsv (one row per aligned cell) and s06_crosscheck_vs_TableS1.tsv."""
from pathlib import Path
import sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
TAG = sys.argv[1] if len(sys.argv) > 1 else "tier1"; TIERS = {"tier1": {1}, "tier12": {1, 2}}[TAG]
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
D = Path("data/intermediate/luad_singlecell_2026-11-20/maynard")
man = pd.read_csv(OUT / "s02_maynard_manifest.tsv", sep="\t").set_index("run_accession")
MK = {"endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5"], "fibroblast_stromal": ["COL1A1", "COL1A2", "DCN", "LUM"],
      "smooth_muscle_pericyte": ["ACTA2", "MYH11", "RGS5"], "immune": ["PTPRC"], "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
      "AT2": ["SFTPC", "SFTPB", "NAPSA"], "AT1": ["AGER", "RTKN2", "CAV1"]}
GENES = sorted({g for v in MK.values() for g in v} | {"ADAR", "ADARB1", "ADARB2"})
mats, cells, feats = [], [], None
for bd in sorted(D.iterdir()):
    if bd.name.startswith("TEST") or not (bd / "DONE").exists() or not (bd / "site_counts.tsv.gz").exists(): continue
    if int(man[man.batch == bd.name].tier.iloc[0]) not in TIERS: continue
    raw = bd / "solo_gene/raw"; f = pd.read_csv(raw / "features.tsv", sep="\t", header=None)
    if feats is None: feats = f
    m = scipy.io.mmread(raw / "umiDedup-NoDedup.mtx").tocsc(); bc = pd.read_csv(raw / "barcodes.tsv", header=None)[0].tolist()
    mats.append(m); cells += bc
X = sp.hstack(mats).tocsc()                       # genes x cells
sym = feats[1].values; lib = np.asarray(X.sum(0)).ravel(); ngen = np.asarray((X > 0).sum(0)).ravel()
gi = {g: int(np.flatnonzero(sym == g)[0]) for g in GENES if (sym == g).any()}
cpm = {g: np.asarray(X[gi[g], :].todense()).ravel() / np.maximum(lib, 1) * 1e6 for g in gi}
df = man.loc[cells, ["cell_id", "sample", "patient", "tissue", "timepoint", "maynard_epi", "maynard_normepi", "maynard_list", "tier", "batch"]].copy()
df["genes_detected"] = ngen; df["gene_reads"] = lib
for g in ["ADAR", "ADARB1", "ADARB2"]: df[f"{g}_count"] = np.asarray(X[gi[g], :].todense()).ravel() if g in gi else np.nan
listed = df.maynard_epi.notna() | df.maynard_list.isin(["immune", "nonimmune"])
df["qc_pass"] = (df.genes_detected >= 500) & (df.gene_reads >= 50_000) & (listed | df["sample"].str.startswith("AZ_"))
lc = {g: np.log1p(v) for g, v in cpm.items()}
z = {g: (v - v[df.qc_pass.to_numpy()].mean()) / (v[df.qc_pass.to_numpy()].std() + 1e-9) for g, v in lc.items()}
sc = pd.DataFrame({k: np.mean([z[g] for g in v if g in z], axis=0) for k, v in MK.items()}, index=df.index)
df = df.join(sc.add_prefix("score_"))
nonep = ["endothelial", "fibroblast_stromal", "smooth_muscle_pericyte", "immune", "epithelial"]
s = sc[nonep].to_numpy(); o = np.argsort(-s, 1); top = s[np.arange(len(s)), o[:, 0]]; sec = s[np.arange(len(s)), o[:, 1]]
mk = np.where((top > 0.5) & (top - sec > 0.25), np.array(nonep)[o[:, 0]], "unassigned")
grp = []
for (_, r), m in zip(df.iterrows(), mk):
    if isinstance(r.maynard_epi, str):
        if r.maynard_epi.startswith("cancer"): grp.append("malignant_epithelial")
        elif r.maynard_normepi == "alveolar type 2 cell": grp.append("AT2")
        elif r.maynard_normepi == "alveolar type 1 cell": grp.append("AT1")
        else: grp.append("other_nonmalignant_epithelial")
    elif m == "epithelial": grp.append("unassigned")          # epithelial-like without a Maynard epithelial label: not used
    else: grp.append(m)
df["group"] = grp; df["marker_call"] = mk
df.index.name = "run_accession"; df.to_csv(OUT / f"s06_cells_{TAG}.tsv", sep="\t")
# cross-check against Maynard Table S1 sheet 2 counts (per sample)
x = pd.read_excel(ROOT / "data/external/luad_singlecell_2026-11-20/maynard2020/maynard2020_TableS1_mmc1.xlsx", sheet_name="2. Sample Cell Types").set_index("Sample Name")
q = df[df.qc_pass].groupby(["sample", "group"]).size().unstack(fill_value=0)
cmp = q.join(x[["AT1", "AT2", "Endothelial", "Fibroblast", "Cancer cell"]].add_prefix("TableS1_"), how="left")
cmp.to_csv(OUT / f"s06_crosscheck_vs_TableS1_{TAG}.tsv", sep="\t"); print(cmp.to_string()); print(df.groupby(["qc_pass"]).size())
