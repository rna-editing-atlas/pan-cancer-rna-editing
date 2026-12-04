#!/usr/bin/env python3
"""SA3 inputs: gene-expression matrix from STAR ReadsPerGene (same alignments as editing) + per-sample
global-activity covariates (protocol v0.1 §0/§1).

Counts column per library type (from strand/<s>.strand.tsv): UNSTRANDED/AMBIGUOUS → col 2; FR → col 3;
RF → col 4. Output: counts (int), log2(CPM+1) (float32) as Parquet, gene annotation (GENCODE v50 id→name/type),
covariates.tsv: sample, patient_id, cohort, cancer_type, tumor_normal, library_type, star_twopass,
usable_read_pairs, log10_pairs, AEI_pct, ADAR_log2cpm, ADARB1_log2cpm, ADARB2_log2cpm, dup_fraction, qc_excluded.
Usage: build_expression.py --sa1_dir DIR --sheet sheet.tsv --exclusions excl.tsv --out DIR
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sa1_dir", required=True); ap.add_argument("--sheet", required=True)
ap.add_argument("--exclusions"); ap.add_argument("--out", required=True)
a = ap.parse_args(); sa1, out = Path(a.sa1_dir), Path(a.out); out.mkdir(parents=True, exist_ok=True)
sheet = pd.read_csv(a.sheet, sep="\t").drop_duplicates("sample_id")
excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"]) if a.exclusions else set()
genes = pd.read_csv(__import__("os").environ.get("GENCODE_GENES_BED", "reference/gencode_v50/genes.bed"), sep="\t", header=None,
                    names=["chrom", "start", "end", "gene_id", "gene_name", "strand", "gene_type"])
cols, counts, cov = [], [], []
gene_index = None
for r in sheet.itertuples():
    s = r.sample_id
    rpg = sa1 / "align" / f"{s}.ReadsPerGene.out.tab"
    st = sa1 / "strand" / f"{s}.strand.tsv"
    if not rpg.exists() or not st.exists():
        print("skip (missing)", s); continue
    lt = pd.read_csv(st, sep="\t").iloc[0].library_type
    col = {"FR": 2, "RF": 3}.get(lt, 1)
    t = pd.read_csv(rpg, sep="\t", header=None)
    t = t[~t[0].str.startswith("N_")]
    if gene_index is None:
        gene_index = t[0].to_numpy()
    counts.append(t[col].to_numpy(np.int64)); cols.append(s)
    fs = (sa1 / "align" / f"{s}.flagstat.final.txt").read_text().split()[0]
    pairs = int(fs) // 2
    ae = pd.read_csv(sa1 / "aei" / f"{s}.aei.tsv", sep="\t").set_index("type")["index_pct"]
    md = (sa1 / "align" / f"{s}.markdup.txt").read_text()
    g = lambda k: int(re.search(rf"^{k}: (\d+)", md, re.M).group(1))
    dup = (g("DUPLICATE PAIR") + g("DUPLICATE SINGLE")) / max(g("READ"), 1)
    log_ = (sa1 / "align" / f"{s}.Log.final.out").read_text()
    twopass = "twopassMode Basic" in (sa1 / "align" / f"{s}.Log.out").read_text()[:4000] if (sa1 / "align" / f"{s}.Log.out").exists() else None
    cov.append({"sample": s, "patient_id": r.patient_id, "cohort": r.cohort, "cancer_type": r.cancer_type, "tumor_normal": r.tumor_normal,
                "library_type": lt, "star_twopass": twopass, "usable_read_pairs": pairs, "log10_pairs": np.log10(pairs),
                "AEI_pct": ae["A2G"], "AEI_SNR": ae["AEI_SNR"], "dup_fraction": dup, "qc_excluded": s in excl})
C = pd.DataFrame(np.column_stack(counts), index=gene_index, columns=cols)
lib = C.sum(axis=0)
cpm = np.log2(C.div(lib, axis=1) * 1e6 + 1).astype(np.float32)
ann = pd.DataFrame({"gene_id": C.index}).merge(genes[["gene_id", "gene_name", "gene_type", "chrom", "start", "end", "strand"]], on="gene_id", how="left")
C.to_parquet(out / "counts.parquet"); cpm.to_parquet(out / "log2cpm.parquet"); ann.to_csv(out / "genes.tsv", sep="\t", index=False)
cv = pd.DataFrame(cov).set_index("sample")
for gid, nm in [("ENSG00000160710", "ADAR"), ("ENSG00000197381", "ADARB1"), ("ENSG00000185736", "ADARB2")]:
    row = [i for i in cpm.index if i.split(".")[0] == gid]
    cv[f"{nm}_log2cpm"] = cpm.loc[row[0], cv.index].to_numpy() if row else np.nan
cv["library_size"] = lib.reindex(cv.index)
cv.reset_index().to_csv(out / "covariates.tsv", sep="\t", index=False)
print("samples", len(cols), "genes", len(C), "| AEI~ADAR spearman:", round(cv[["AEI_pct", "ADAR_log2cpm"]].corr(method="spearman").iloc[0, 1], 3))
print(cv.groupby(["cancer_type", "tumor_normal"]).size().unstack(fill_value=0).to_string())
