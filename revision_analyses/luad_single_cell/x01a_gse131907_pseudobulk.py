#!/usr/bin/env python3
"""D-058 X1 step a: stream the GSE131907 raw UMI matrix (genes x 208,506 cells, text) once and write
(1) per-cell library size and ADAR / ADARB1 / ADARB2 UMI counts, (2) pseudobulk UMI sums per (Sample, Cell_type, Cell_subtype)
for every gene, for the lung samples (nLung, tLung, tL/B). Authors' annotation used unchanged."""
import gzip, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; G = ROOT / "data/external/luad_singlecell_2026-11-20/gse131907"
OUT = ROOT / "results/luad_single_cell"; INT = Path("data/intermediate/luad_singlecell_2026-11-20/gse131907")
INT.mkdir(parents=True, exist_ok=True)
ann = pd.read_csv(G / "GSE131907_Lung_Cancer_cell_annotation.txt.gz", sep="\t").set_index("Index")
f = gzip.open(G / "GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz", "rt")
hdr = f.readline().rstrip("\n").split("\t"); cells = hdr[1:] if hdr[0] in ("", "Index") or len(hdr) == len(ann) + 1 else hdr
assert len(cells) == len(ann), (len(cells), len(ann))
a = ann.reindex(cells); assert a.Sample.notna().all()
lung = a.Sample_Origin.isin(["nLung", "tLung", "tL/B"]).to_numpy()
grp = (a.Sample + "|" + a.Sample_Origin + "|" + a.Cell_type + "|" + a.Cell_subtype.fillna("NA")).to_numpy()
gl = pd.Index(sorted(set(grp[lung]))); gidx = gl.get_indexer(grp); gidx[~lung] = -1
sel = np.where(lung)[0]; gsel = gidx[sel]
order = np.argsort(gsel, kind="stable"); gs = gsel[order]; starts = np.r_[0, np.flatnonzero(np.diff(gs)) + 1]; ug = gs[starts]
lib = np.zeros(len(cells)); keep = {"ADAR": None, "ADARB1": None, "ADARB2": None}
rows, sums = [], []
for i, line in enumerate(f):
    t = line.rstrip("\n").split("\t", 1); gene = t[0]
    v = np.fromstring(t[1], sep="\t", dtype=np.float32)
    lib += v
    if gene in keep: keep[gene] = v.copy()
    s = np.add.reduceat(v[sel][order], starts); rows.append(gene); sums.append(s)
    if i % 2000 == 0: print(i, gene, flush=True)
pb = pd.DataFrame(np.vstack(sums), index=rows, columns=gl[ug])
pb.to_parquet(INT / "gse131907_lung_pseudobulk_umi.parquet")
pc = pd.DataFrame({"cell": cells, "lib_umi": lib, **{g: keep[g] for g in keep}}).set_index("cell").join(a[["Sample", "Sample_Origin", "Cell_type", "Cell_subtype"]])
pc.to_csv(INT / "gse131907_percell_adar.tsv.gz", sep="\t")
print("genes", len(rows), "groups", pb.shape[1], {g: keep[g] is not None for g in keep})
