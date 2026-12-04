#!/usr/bin/env python3
"""x02: ADAR2 binding layers for every universe site (spec §3, §10).
CuCLIP/PAR-CLIP (HEK293T, Supplementary Data 5; hg19) -> liftover audit -> background-cluster removal (Supplementary
Data 2) -> replicate reproducibility (>=2 of 3 replicates of a method, same strand) -> per-site category
(overlap / proximal <=100 nt / gene_only / none_detected). HeLa RIP-seq windows (hg38, unstranded) and A549 ILF3 eCLIP
peaks (hg19; ILF3, NOT ADAR2) are separate descriptive layers."""
import gzip, json
import numpy as np, pandas as pd
from pyliftover import LiftOver
from xlib import OUT, EXT, D, overlaps, merge, dist_to

B = EXT / "adar2_binding_2026-11-19"
lo = LiftOver(str(D / "reference/ucsc_liftover/hg19ToHg38.over.chain.gz"))
PAD, NEAR = 1, 100
audit = []

def lift(df, label):
    """Lift closed intervals [start, end] hg19->hg38; keep unique same-chrom, same-orientation, length within 10%."""
    out = []; st = {"mapped": 0, "unmapped": 0, "multi": 0, "chrom_or_orientation_change": 0, "length_change": 0}
    for r in df.itertuples(index=False):
        a = lo.convert_coordinate(r.chrom, int(r.start)); b = lo.convert_coordinate(r.chrom, int(r.end))
        if not a or not b: st["unmapped"] += 1; continue
        if len(a) > 1 or len(b) > 1: st["multi"] += 1; continue
        (ca, pa, sa, _), (cb, pb, sb, _) = a[0], b[0]
        if not (ca == cb == r.chrom) or sa != sb: st["chrom_or_orientation_change"] += 1; continue
        lo_, hi = sorted((pa, pb)); L0 = int(r.end) - int(r.start); L1 = hi - lo_
        if abs(L1 - L0) > max(1, 0.1 * L0): st["length_change"] += 1; continue
        strand = r.strand if sa == "+" else {"+": "-", "-": "+"}.get(r.strand, r.strand)
        d = r._asdict(); d.update(chrom=ca, start=lo_, end=hi, strand=strand); out.append(d); st["mapped"] += 1
    audit.append({"layer": label, "input": len(df), **st}); return pd.DataFrame(out)

def read_sheet(xl, sheet):
    x = pd.read_excel(xl, sheet_name=sheet, header=1)
    x.columns = ["chrom", "start", "end", "strand", "gene", "region"][: x.shape[1]] if x.shape[1] == 6 else ["chrom", "start", "end", "strand"]
    return x.dropna(subset=["chrom"])

xl = B / "cuclip/MOESM7_ESM.xlsx"
bg = read_sheet(B / "cuclip/MOESM4_ESM.xlsx", 0); bg = lift(bg.assign(gene="", region=""), "background_clusters")
reps = {}
for meth in ("CuCLIP", "PAR-CLIP"):
    for k in (1, 2, 3):
        sh = f"ADAR2 {meth}-seq rep{k}"; x = read_sheet(xl, sh)
        x = lift(x, sh).reset_index(drop=True)
        n0 = len(x); x = x[~overlaps(x, bg, 0)].reset_index(drop=True)
        audit[-1]["removed_background"] = n0 - len(x); audit[-1]["kept"] = len(x)
        reps[(meth, k)] = x
rep_cl, genes_any = {}, set()
for meth in ("CuCLIP", "PAR-CLIP"):
    keep = []
    for k in (1, 2, 3):
        x = reps[(meth, k)]; genes_any |= set(x.gene.dropna().astype(str))
        others = pd.concat([reps[(meth, j)] for j in (1, 2, 3) if j != k], ignore_index=True)
        keep.append(x[overlaps(x, others, 0)])
    rep_cl[meth] = merge(pd.concat(keep, ignore_index=True))
    audit.append({"layer": f"{meth}_reproducible_merged", "kept": len(rep_cl[meth])})
union = merge(pd.concat(rep_cl.values(), ignore_index=True)); audit.append({"layer": "union_reproducible_merged", "kept": len(union)})

U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0)
S = U[["chrom", "pos", "strand", "gene_id"]].reset_index()
S["start"] = S.pos; S["end"] = S.pos
for meth, iv in [("CuCLIP", rep_cl["CuCLIP"]), ("PARCLIP", rep_cl["PAR-CLIP"]), ("union", union)]:
    ivp = iv.assign(start=iv.start - PAD, end=iv.end + PAD)
    S[f"dist_{meth}"] = dist_to(S, ivp)
# per-replicate support count (any replicate, either method, padded overlap)
S["n_replicate_sheets_overlap"] = sum(overlaps(S, reps[k].assign(start=reps[k].start - PAD, end=reps[k].end + PAD), 0).astype(int) for k in reps)
gid = S.gene_id.fillna("").astype(str).str.split(";").apply(lambda gs: [g.split(".")[0] for g in gs])
S["gene_has_adar2_cluster"] = [any(g in genes_any for g in gs if g) for gs in gid]
d = S.dist_union
S["binding_category"] = np.select([d == 0, d <= NEAR, S.gene_has_adar2_cluster], ["overlap", "proximal", "gene_only"], "none_detected")
# HeLa RIP-seq (hg38, unstranded 200-nt windows) — transcript/region association
rip = pd.read_excel(B / "rip_genes2017/s001/genes-172915 sups/genes-172915_SUP_TableS2.xlsx", sheet_name="ADAR2_RIP")
ripw = rip.rename(columns={"seqnames": "chrom"})[["chrom", "start", "end"]]
ripg = set(rip.ensembl_gene_id.dropna().astype(str))
S["rip_window"] = False
for c, g in S.groupby("chrom"):
    h = ripw[ripw.chrom == c]
    if h.empty: continue
    p = g.pos.to_numpy()[:, None]; S.loc[g.index, "rip_window"] = ((p >= h.start.to_numpy()) & (p <= h.end.to_numpy())).any(1)
S["rip_gene"] = [any(g in ripg for g in gs if g) for gs in gid]
audit.append({"layer": "HeLa_ADAR2_RIP_windows", "input": len(rip), "kept": len(ripw), "note": "hg38 (verified by ACTG1 position), unstranded"})
# A549 ILF3 eCLIP (hg19; ILF3, NOT ADAR2)
il = pd.read_csv(EXT / "gse147487_processed/GSE147487_ILF3_A549.both_reps_and_alu.gene_annotated.alu_annotated.bed.gz", sep="\t", header=None)
il = il.iloc[:, [0, 1, 2, 5]].drop_duplicates(); il.columns = ["chrom", "start", "end", "strand"]; il["start"] = il.start + 1   # BED -> closed 1-based
il = lift(il.assign(gene="", region=""), "A549_ILF3_eCLIP_peaks")
S["ilf3_eclip_overlap"] = dist_to(S, il) == 0
S = S.set_index("site_id")
S.drop(columns=["start", "end"]).to_csv(OUT / "x02_binding_per_site.tsv.gz", sep="\t")
pd.DataFrame(audit).to_csv(OUT / "x02_binding_mapping_audit.tsv", sep="\t", index=False)
union.to_csv(OUT / "x02_adar2_reproducible_clusters_hg38.bed", sep="\t", header=False, index=False)
print(pd.DataFrame(audit).to_string())
print(S.binding_category.value_counts().to_dict(), "rip_window", int(S.rip_window.sum()), "rip_gene", int(S.rip_gene.sum()), "ilf3", int(S.ilf3_eclip_overlap.sum()))
