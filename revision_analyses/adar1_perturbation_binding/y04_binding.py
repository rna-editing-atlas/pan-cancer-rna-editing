#!/usr/bin/env python3
"""y04: per-site ADAR1 binding layers for every site of U and L (spec §3, §5). Source-level results are kept separate:
GSE55361 CLIP (U87MG, endogenous, hg19 -> GRCh38), GSE230844 iCLIP (HEK293, endogenous, hg19 -> GRCh38; GFP and SMI
input CITS as specificity checks), GSE188937 RIP p110 and p150 (HEK293, FLAG-tagged overexpressed, GRCh38).
Outputs: y04_binding_per_site.tsv.gz, y04_binding_mapping_audit.tsv, y04_binding_intervals_hg38/*.bed.gz."""
import gzip, io, zipfile
import numpy as np, pandas as pd
from pyliftover import LiftOver
from ylib import OUT, EXT, D, overlaps, dist_to, lift_intervals, gene_ids

F = EXT / "files"
audit = []
U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand", "gene_id"])
L = pd.read_csv(OUT / "y00_universe_L.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand", "gene_id"])
S = pd.concat([U, L[~L.index.isin(U.index)]]).reset_index()
genes = pd.read_csv(D / "reference/gencode_v50/genes.bed", sep="\t", header=None, usecols=[0, 1, 2, 3, 5], names=["chrom", "start", "end", "gid", "strand"])
genes["gid"] = genes.gid.str.split(".").str[0]          # column 4 is the versioned gene id (column 5 is the gene NAME)
genes["start"] += 1; genes = genes.reset_index(drop=True)
glen = (genes.end - genes.start + 1).groupby(genes.gid).max()
host = gene_ids(S.gene_id)

def bed(fn, cols=(0, 1, 2, 5)):
    x = pd.read_csv(F / fn, sep="\t", header=None, comment="#", usecols=list(cols)); x.columns = ["chrom", "start", "end", "strand"]
    x["start"] += 1
    return x[x.strand.isin(["+", "-"])].reset_index(drop=True)

def rip(fn):
    x = pd.read_csv(F / fn); x.columns = [c.strip() for c in x.columns]
    x = x.drop_duplicates("peak")[["chrom", "start", "end", "strand"]].copy(); x["start"] += 1
    return x[x.strand.isin(["+", "-"])].reset_index(drop=True)

def genes_with(iv):
    return set(genes.gid[overlaps(genes, iv)])

layers = {}
clip = lift_intervals(bed("GSE55361_ADAR1_clip_clusters.bed.gz"), "GSE55361_CLIP_clusters", audit); layers["clip"] = clip
for k, fn in (("iclip", "GSE230844_combined_CITS_0.01_ADAR1.merged_filtered.bed.gz"), ("iclipGFP", "GSE230844_combined_CITS_0.01_GFP.merged_filtered.bed.gz"),
              ("iclipSMI", "GSE230844_combined_CITS_0.01_Input.merged.bed.gz")):
    layers[k] = lift_intervals(bed(fn), f"GSE230844_{k}_CITS", audit)
for k, fn in (("rip110", "GSE188937_p110_minus_pei_p0.05_annot.csv.gz"), ("rip150", "GSE188937_p150_minus_pei_p0.05_annot.csv.gz")):
    x = rip(fn); layers[k] = x; audit.append({"layer": f"GSE188937_{k}_peaks", "input": len(x), "mapped": len(x), "note": "GRCh38 native; no liftover"})
(OUT / "y04_binding_intervals_hg38").mkdir(exist_ok=True)
for k, x in layers.items():
    if k == "iclipSMI": continue
    y = x[["chrom", "start", "end", "strand"]].copy(); y["start"] -= 1; y["name"] = k; y["score"] = 0
    y[["chrom", "start", "end", "name", "score", "strand"]].sort_values(["chrom", "start"]).to_csv(OUT / f"y04_binding_intervals_hg38/{k}.bed.gz", sep="\t", header=False, index=False)

# evaluability of GRCh38 sites in hg19-based datasets: unique same-chromosome hg38->hg19 conversion
lo = LiftOver(str(D / "reference/ucsc_liftover/hg38ToHg19.over.chain.gz"))
ev19 = np.array([(lambda r: len(r) == 1 and r[0][0] == c)(lo.convert_coordinate(c, int(p) - 1)) for c, p in zip(S.chrom, S.pos)])
S["evaluable_hg19"] = ev19
for k, x in layers.items():
    S[f"{k}_d"] = dist_to(S, x)
for k in ("clip", "iclip", "rip110", "rip150"):
    gw = genes_with(layers[k]); S[f"{k}_gene"] = [bool(h & {g.split('.')[0] for g in gw}) if h else False for h in host]
    # (gene ids in genes.bed are versioned; compare unversioned)
gw10 = {}
for k in ("rip110", "rip150"):
    x = layers[k]; x10 = x[(x.end - x.start + 1) <= 10000].reset_index(drop=True)
    S[f"{k}_d_le10kb"] = dist_to(S, x10); audit.append({"layer": f"GSE188937_{k}_peaks_le10kb", "input": len(x), "kept": len(x10)})
# endpoints (spec §5.2)
S["clip_overlap"] = S.clip_d == 0; S["clip_le100"] = S.clip_d <= 100; S["clip_le1000"] = S.clip_d <= 1000
S["iclip_le10"] = S.iclip_d <= 10; S["iclip_le50"] = S.iclip_d <= 50; S["iclip_le200"] = S.iclip_d <= 200
S["iclipGFP_le50"] = S.iclipGFP_d <= 50; S["iclipSMI_le50"] = S.iclipSMI_d <= 50
for k in ("rip110", "rip150"):
    S[f"{k}_inside"] = S[f"{k}_d"] == 0; S[f"{k}_inside_le10kb"] = S[f"{k}_d_le10kb"] == 0
def cat(ov, prox, gene, evaluable):
    return np.select([~evaluable, ov, prox, gene], ["not_evaluable", "overlap", "proximal", "gene_only"], "none_detected")
S["clip_category"] = cat(S.clip_overlap, S.clip_le100, S.clip_gene, S.evaluable_hg19)
S["iclip_category"] = cat(S.iclip_d == 0, S.iclip_le50, S.iclip_gene, S.evaluable_hg19)
S["rip110_category"] = cat(S.rip110_inside, np.zeros(len(S), bool), S.rip110_gene, np.ones(len(S), bool))
S["rip150_category"] = cat(S.rip150_inside, np.zeros(len(S), bool), S.rip150_gene, np.ones(len(S), bool))
# endpoints are undefined (NaN) where not evaluable
for c in ["clip_overlap", "clip_le100", "clip_le1000", "clip_gene", "iclip_le10", "iclip_le50", "iclip_le200", "iclip_gene", "iclipGFP_le50", "iclipSMI_le50"]:
    S[c] = S[c].astype("boolean").mask(~S.evaluable_hg19)
# HPA detectability (gene level; nTPM, max over host genes) and host-gene length
with zipfile.ZipFile(EXT / "hpa/rna_celline.tsv.zip") as z:
    h = pd.read_csv(z.open("rna_celline.tsv"), sep="\t", usecols=["Gene", "Cell line", "nTPM"])
h = h[h["Cell line"].isin(["U-87MG ATCC", "HEK293"])].pivot_table(index="Gene", columns="Cell line", values="nTPM", aggfunc="max")
u87 = h["U-87MG ATCC"].to_dict(); hek = h["HEK293"].to_dict(); gl = {k.split(".")[0]: v for k, v in glen.items()}
S["hpa_u87_ntpm"] = [max([u87.get(g, np.nan) for g in hs], default=np.nan) if hs else np.nan for hs in host]
S["hpa_hek293_ntpm"] = [max([hek.get(g, np.nan) for g in hs], default=np.nan) if hs else np.nan for hs in host]
S["host_gene_length"] = [max([gl.get(g, np.nan) for g in hs], default=np.nan) if hs else np.nan for hs in host]
S["detect_u87_gene"] = S.hpa_u87_ntpm.fillna(0) >= 1
S = S.set_index("site_id")
S.drop(columns=["gene_id"]).to_csv(OUT / "y04_binding_per_site.tsv.gz", sep="\t")
A = pd.DataFrame(audit); A.to_csv(OUT / "y04_binding_mapping_audit.tsv", sep="\t", index=False)
print(A.to_string()); print("sites", len(S), "evaluable_hg19", int(S.evaluable_hg19.sum()))
print({c: S[c].value_counts().to_dict() for c in ["clip_category", "iclip_category", "rip110_category", "rip150_category"]})
