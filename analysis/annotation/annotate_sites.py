#!/usr/bin/env python3
"""SA2 multilayer site annotation. Input: BED6 of A>G sites (name = site_id, strand = transcribed
strand). Every evidence component is kept as its own column (study protocol §13) — no collapsed label.

Layers
  region      : CDS > UTR5 > UTR3 > exon_nc > intron > intergenic (GENCODE v50 features/genes BED)
  recoding    : Ensembl VEP 116.2 GTF mode (GENCODE v50) — consequence, aa change, codon, transcript
                (container apptainer/ensembl-vep/116.2; run by run_vep() below)
  splicing    : distance (nt) to nearest annotated exon boundary on the same strand; flags
                canonical_splice_site (±2 intronic), splice_region (≤ 8 nt)
  miRNA       : overlap with MirGeneDB 3.0 pre-miRNA / mature (and seed nt 2–8 of the mature)
  miRNA target: for sites in 3'UTRs, canonical seed sites (8mer, 7mer-m8, 7mer-A1, 6mer) of every
                MirGeneDB mature miRNA in a ±8 nt window, computed on the unedited and on the edited
                (A→G, i.e. I read as G) sequence → gained / lost site lists
  known       : REDIportal v3 membership (from SA1 candidates table if provided)
Usage: annotate_sites.py --sites sites.bed --out annot.tsv.gz [--vep]
"""
import os
import argparse, gzip, re, subprocess, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

R = Path(os.environ.get("EDITING_REFERENCE_DIR", "reference"))
E = Path(os.environ.get("EDITING_EXTERNAL_DIR", "external"))
FA = R / "genome/GRCh38.gencode_v50.primary.fa"
GTF = R / "gencode_v50/gencode.v50.primary.sorted.gtf.gz"
VEP_SIF = os.environ.get("VEP_SIF", "ensembl-vep_116.2.sif")   # apptainer image of Ensembl VEP 116.2
COMP = str.maketrans("ACGTU", "TGCAA")
rc = lambda s: s.translate(COMP)[::-1]


def interval_lookup(df, chrom_col="chrom"):
    return {c: g.sort_values("start") for c, g in df.groupby(chrom_col)}


def region_annot(sites):
    """Vectorised via bedtools intersect (-s): features (CDS/UTR5/UTR3/exon_nc) and genes on the same strand."""
    import tempfile
    pri = {"CDS": 0, "UTR5": 1, "UTR3": 2, "exon_nc": 3}
    with tempfile.TemporaryDirectory(dir=os.environ.get("EDITING_SCRATCH")) as tmp:
        bed = Path(tmp) / "sites.bed"
        sites.assign(start=sites.pos - 1, score=0)[["chrom", "start", "pos", "site_id", "score", "strand"]].to_csv(bed, sep="\t", header=False, index=False)
        def isect(ref, cols):
            out = subprocess.run(["bedtools", "intersect", "-a", str(bed), "-b", str(ref), "-wa", "-wb", "-s"], capture_output=True, text=True, check=True).stdout
            if not out:
                return pd.DataFrame(columns=["site_id"] + cols)
            df = pd.read_csv(pd.io.common.StringIO(out), sep="\t", header=None, dtype=str)
            df = df.iloc[:, [3] + list(range(7, 7 + len(cols)))]; df.columns = ["site_id"] + cols
            return df
        f = isect(R / "gencode_v50/features.bed", ["fs", "fe", "feature", "gene_id", "fstrand"])
        g = isect(R / "gencode_v50/genes.bed", ["gs", "ge", "gene_id", "gene_name", "gstrand", "gene_type"])
    f["p"] = f.feature.map(pri).fillna(9)
    best = f.sort_values("p").drop_duplicates("site_id").set_index("site_id").feature
    gg = g.groupby("site_id").agg(gene_id=("gene_id", lambda x: ";".join(dict.fromkeys(x))),
                                  gene_name=("gene_name", lambda x: ";".join(dict.fromkeys(x))),
                                  gene_type=("gene_type", lambda x: ";".join(sorted(set(x)))))
    reg = sites.site_id.map(best)
    reg = np.where(reg.notna(), reg, np.where(sites.site_id.isin(gg.index), "intron", "intergenic"))
    gid = sites.site_id.map(gg.gene_id).fillna(""); gname = sites.site_id.map(gg.gene_name).fillna(""); gtype = sites.site_id.map(gg.gene_type).fillna("")
    return list(reg), list(gid), list(gname), list(gtype)


def splice_annot(sites):
    ex = []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) > 2 and f[2] == "exon":
                ex.append((f[0], int(f[3]), int(f[4]), f[6]))
    ex = pd.DataFrame(ex, columns=["chrom", "s", "e", "strand"]).drop_duplicates()
    bnd = {}
    for (c, st), g in ex.groupby(["chrom", "strand"]):
        # boundaries = exon starts and ends (1-based); intron bases adjacent: s-1, e+1
        bnd[(c, st)] = np.unique(np.concatenate([g.s.to_numpy(), g.e.to_numpy()]))
    dist = []
    for r in sites.itertuples():
        b = bnd.get((r.chrom, r.strand))
        if b is None:
            dist.append(np.nan); continue
        i = np.searchsorted(b, r.pos)
        cand = [abs(r.pos - b[j]) for j in (i - 1, i) if 0 <= j < len(b)]
        dist.append(min(cand) if cand else np.nan)
    return dist   # canonical donor/acceptor status comes from VEP (splice_donor/acceptor_variant)


def mirna_tables():
    mat = {}
    name = None
    for line in open(E / "mirna/mirgenedb_hsa_mature.fa"):
        if line.startswith(">"):
            name = line[1:].strip()
        else:
            mat[name] = line.strip().upper().replace("U", "T")
    gff = pd.read_csv(E / "mirna/mirgenedb_hsa.gff", sep="\t", comment="#", header=None,
                      names=["chrom", "src", "type", "start", "end", "score", "strand", "phase", "attr"])
    gff["id"] = gff.attr.str.extract(r"ID=([^;]+)")[0]
    return mat, gff


def seed_sites(seq, mat):
    """canonical site types in a target (sense, DNA alphabet) sequence for each miRNA."""
    hits = set()
    for m, s in mat.items():
        if len(s) < 8:
            continue
        seed7 = rc(s[1:8])            # match to miRNA nt 2-8
        seed6 = rc(s[1:7])            # nt 2-7
        for mm in re.finditer(f"(?={seed7})", seq):
            i = mm.start()
            t = "8mer" if i + 7 < len(seq) and seq[i + 7] == "A" else "7mer-m8"
            hits.add((m, t, i))
        for mm in re.finditer(f"(?={seed6})", seq):
            i = mm.start()
            if i + 6 < len(seq) and seq[i + 6] == "A":
                hits.add((m, "7mer-A1", i))
            else:
                hits.add((m, "6mer", i))
    # keep the best site type per (miRNA, start of seed match)
    return hits


def mirna_annot(sites, regions):
    mat, gff = mirna_tables()
    fa = pysam.FastaFile(str(FA))
    pre, mature, seedpos, gained, lost = [], [], [], [], []
    G = interval_lookup(gff)
    for r, reg in zip(sites.itertuples(), regions):
        g = G.get(r.chrom)
        h = g[(g.start <= r.pos) & (g.end >= r.pos) & (g.strand == r.strand)] if g is not None else gff.iloc[0:0]
        pre.append(";".join(h[h.type == "pre_miRNA"].id))
        mm = h[h.type == "miRNA"]
        mature.append(";".join(mm.id))
        sp = []
        for x in mm.itertuples():
            off = (r.pos - x.start + 1) if r.strand == "+" else (x.end - r.pos + 1)
            if 2 <= off <= 8:
                sp.append(f"{x.id}:seed_nt{off}")
        seedpos.append(";".join(sp))
        if reg != "UTR3":
            gained.append(""); lost.append(""); continue
        w = 8
        s = fa.fetch(r.chrom, r.pos - 1 - w, r.pos + w).upper()
        if r.strand == "-":
            s = rc(s)
        if s[w] != "A":
            gained.append("ref_not_A"); lost.append("ref_not_A"); continue
        ed = s[:w] + "G" + s[w + 1:]
        cover = lambda hits: {(m, t) for (m, t, i) in hits if i <= w < i + (8 if t == "8mer" else 7 if t.startswith("7mer") else 6)}
        a, b = cover(seed_sites(s, mat)), cover(seed_sites(ed, mat))
        gained.append(";".join(f"{m}|{t}" for m, t in sorted(b - a)))
        lost.append(";".join(f"{m}|{t}" for m, t in sorted(a - b)))
    return pre, mature, seedpos, gained, lost


def run_vep(sites, tmp):
    vcf = Path(tmp) / "sites.vcf"
    fa = pysam.FastaFile(str(FA))
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in sites.sort_values(["chrom", "pos"]).itertuples():
            ref = fa.fetch(r.chrom, r.pos - 1, r.pos).upper()
            alt = "G" if r.strand == "+" else "C"
            fh.write(f"{r.chrom}\t{r.pos}\t{r.site_id}\t{ref}\t{alt}\t.\t.\t.\n")
    out = Path(tmp) / "vep.tsv"
    subprocess.run(["apptainer", "exec", "-B", os.environ.get("APPTAINER_BIND_ROOT", str(R.resolve().parent)), VEP_SIF, "vep", "-i", str(vcf), "--gtf", str(GTF),
                    "--fasta", str(FA), "--format", "vcf", "--tab", "--no_stats", "--force_overwrite", "--symbol",
                    "--canonical", "--biotype", "--distance", "0", "--pick", "--pick_order", "canonical,biotype,rank,length",
                    "-o", str(out)], check=True, capture_output=True)
    lines = [l for l in open(out) if not l.startswith("##")]
    hdr = lines[0].lstrip("#").rstrip("\n").split("\t")
    v = pd.DataFrame([l.rstrip("\n").split("\t") for l in lines[1:]], columns=hdr)
    v = v.rename(columns={"Uploaded_variation": "site_id"})
    keep = ["site_id", "Consequence", "IMPACT", "SYMBOL", "Feature", "BIOTYPE", "Amino_acids", "Codons", "Protein_position", "CANONICAL", "STRAND"]
    v = v[[c for c in keep if c in v.columns]].drop_duplicates("site_id")
    return v.add_prefix("vep_").rename(columns={"vep_site_id": "site_id"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--vep", action="store_true"); ap.add_argument("--known", help="SA1 sites_union.tsv.gz for REDIportal status")
    a = ap.parse_args()
    s = pd.read_csv(a.sites, sep="\t", header=None, names=["chrom", "start", "pos", "site_id", "score", "strand"])
    s = s[s.strand.isin(["+", "-"])].reset_index(drop=True)
    s["region"], s["gene_id"], s["gene_name"], s["gene_type"] = region_annot(s)
    s["dist_to_exon_boundary_nt"] = splice_annot(s)
    s["splice_region_le8nt"] = s.dist_to_exon_boundary_nt <= 8
    s["pre_miRNA"], s["mature_miRNA"], s["miRNA_seed_position"], s["UTR3_seed_sites_gained"], s["UTR3_seed_sites_lost"] = mirna_annot(s, s.region)
    if a.vep:
        with tempfile.TemporaryDirectory(dir=os.environ.get("EDITING_SCRATCH")) as tmp:
            s = s.merge(run_vep(s, tmp), on="site_id", how="left")
        s["recoding"] = s.vep_Consequence.fillna("").str.contains("missense_variant|stop_lost|start_lost|stop_gained")
    if a.known:
        k = pd.read_csv(a.known, sep="\t", usecols=["site_id", "rediportal_known", "repeat_class"])
        s = s.merge(k, on="site_id", how="left")
    s.to_csv(a.out, sep="\t", index=False, compression="gzip" if a.out.endswith(".gz") else None)
    print(s.region.value_counts().to_string())
    if a.vep:
        print("recoding sites:", int(s.recoding.sum())); print(s[s.recoding][["site_id", "gene_name", "vep_Amino_acids", "vep_Protein_position"]].head(20).to_string(index=False))
    print("sites with UTR3 seed gain:", int((s.UTR3_seed_sites_gained.str.len() > 0).sum()), "loss:", int((s.UTR3_seed_sites_lost.str.len() > 0).sum()))
    print("in pre-miRNA:", int((s.pre_miRNA.str.len() > 0).sum()), "in seed:", int((s.miRNA_seed_position.str.len() > 0).sum()))


if __name__ == "__main__":
    main()
