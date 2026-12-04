#!/usr/bin/env python3
"""y01: processed-file schema and assembly audit for the ADAR1 binding datasets (spec §5.1).
For each file the coordinates are interpreted two ways — as native GRCh38 and as hg19 lifted to GRCh38 — and the
fraction of intervals falling inside a same-strand GENCODE v50 gene body (sense) or only an opposite-strand gene body
(antisense), and inside a same-strand genic Alu, is computed. RNA-binding data on the correct assembly show strong
sense > antisense enrichment; a wrong assembly shifts coordinates by kilobases and erodes it. GSE55361 (stated and
published hg19) and GSE188937 (stated and published GRCh38) are positive controls of the method. No editing data are
read here. Output: y01_assembly_audit.tsv, y01_schema.json."""
import gzip, json, sys
import numpy as np, pandas as pd
from ylib import OUT, EXT, D, overlaps, lift_intervals, SEED

OUT.mkdir(parents=True, exist_ok=True)
F = EXT / "files"
rng = np.random.default_rng(SEED)
genes = pd.read_csv(D / "reference/gencode_v50/genes.bed", sep="\t", header=None, usecols=[0, 1, 2, 5], names=["chrom", "start", "end", "strand"])
genes["start"] += 1
alu = pd.read_csv(D / "reference/gencode_v50/alu_genic_stranded.bed", sep="\t", header=None, names=["chrom", "start", "end", "strand"])
alu["start"] += 1
flip = {"+": "-", "-": "+"}

def metrics(x):
    x = x[x.strand.isin(["+", "-"])].reset_index(drop=True)
    sense = overlaps(x, genes); anti = overlaps(x.assign(strand=x.strand.map(flip)), genes)
    a = overlaps(x, alu); a_anti = overlaps(x.assign(strand=x.strand.map(flip)), alu)
    return {"n_eval": len(x), "frac_sense_gene": sense.mean(), "frac_antisense_only_gene": (anti & ~sense).mean(),
            "sense_to_antisense_only": sense.mean() / max((anti & ~sense).mean(), 1e-9),
            "frac_sense_genic_alu": a.mean(), "frac_antisense_genic_alu": a_anti.mean()}

def load(name):
    p = F / name
    if name.endswith(".csv.gz"):
        x = pd.read_csv(p); x.columns = [c.strip() for c in x.columns]
        x = x[["chrom", "start", "end", "strand", "peak"]].drop_duplicates("peak")
        x["start"] = x.start + 1                     # BED-like 0-based start -> closed 1-based (checked: Genrich/MACS BED)
    else:
        x = pd.read_csv(p, sep="\t", header=None, comment="#")
        x = x.iloc[:, [0, 1, 2, 5]]; x.columns = ["chrom", "start", "end", "strand"]; x["start"] = x.start + 1
    return x.dropna(subset=["chrom"]).astype({"start": int, "end": int})

files = {"GSE55361_ADAR1_CLIP_U87MG": ("GSE55361_ADAR1_clip_clusters.bed.gz", "hg19 (GEO, paper)"),
         "GSE188937_RIP_p110": ("GSE188937_p110_minus_pei_p0.05_annot.csv.gz", "hg38 (GEO, paper)"),
         "GSE188937_RIP_p150": ("GSE188937_p150_minus_pei_p0.05_annot.csv.gz", "hg38 (GEO, paper)"),
         "GSE230844_iCLIP_ADAR1": ("GSE230844_combined_CITS_0.01_ADAR1.merged_filtered.bed.gz", "GEO: 'Assembly: hg19' but text 'mouse NCBIm37'"),
         "GSE230844_iCLIP_GFP": ("GSE230844_combined_CITS_0.01_GFP.merged_filtered.bed.gz", "as ADAR1 sample"),
         "GSE230844_iCLIP_SMI_input": ("GSE230844_combined_CITS_0.01_Input.merged.bed.gz", "as ADAR1 sample")}
rows, schema = [], {}
for lab, (fn, stated) in files.items():
    x = load(fn)
    chroms = sorted(x.chrom.unique().tolist())
    schema[lab] = {"file": fn, "rows_unique_intervals": len(x), "stated_assembly": stated, "chromosomes": chroms,
                   "has_chr20_22": bool({"chr20", "chr21", "chr22"} & set(chroms)), "strands": x.strand.value_counts().to_dict(),
                   "width_median": float((x.end - x.start + 1).median()), "width_max": int((x.end - x.start + 1).max())}
    sub = x.sample(n=min(len(x), 60000), random_state=SEED).reset_index(drop=True)
    au = []
    lifted = lift_intervals(sub, lab, au)
    m38 = metrics(sub); m19 = metrics(lifted)
    rows.append({"dataset": lab, "stated": stated, "interpretation": "native_GRCh38", **m38})
    rows.append({"dataset": lab, "stated": stated, "interpretation": "hg19_lifted_to_GRCh38", **m19, **{f"lift_{k}": v for k, v in au[0].items() if k != "layer"}})
    print(lab, len(x), "native38", round(m38["sense_to_antisense_only"], 2), round(m38["frac_sense_genic_alu"], 3),
          "| hg19->38", round(m19["sense_to_antisense_only"], 2), round(m19["frac_sense_genic_alu"], 3), flush=True)
A = pd.DataFrame(rows)
A.to_csv(OUT / "y01_assembly_audit.tsv", sep="\t", index=False)
json.dump(schema, open(OUT / "y01_schema.json", "w"), indent=1, default=str)
print(A[["dataset", "interpretation", "n_eval", "frac_sense_gene", "frac_antisense_only_gene", "sense_to_antisense_only", "frac_sense_genic_alu", "frac_antisense_genic_alu"]].round(3).to_string())
