"""GENCODE v50 GTF -> BED resources for site strand assignment and region annotation (SA1).

Outputs (<outdir>/):
  genes.bed           chrom start end gene_id gene_name strand gene_type        (all genes)
  features.bed        chrom start end feature gene_id strand                   (CDS, UTR5, UTR3, exon_nc; transcript-level, merged later)
  strand_unique.bed   chrom start end strand                                    genic intervals covered by genes of ONE strand only
  strand_ambiguous.bed chrom start end                                          intervals covered by genes on BOTH strands
  alu_genic_stranded.bed chrom start end strand                                 Alu ∩ strand_unique (AEI target set)
Usage: python build_gene_annotation.py <gtf.gz> <alu.bed.gz> <outdir>
Requires bedtools on PATH (run inside container/apptainer/rna-editing/1.0).
"""
import gzip, re, subprocess, sys
from pathlib import Path

gtf, alu, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
attr = lambda s, k: (re.search(k + r' "([^"]+)"', s) or [None, None])[1]
genes, feats = [], []
cds_by_tx = {}
with gzip.open(gtf, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        chrom, kind, s, e, strand, a = f[0], f[2], int(f[3]) - 1, int(f[4]), f[6], f[8]
        gid = attr(a, "gene_id")
        if kind == "gene":
            genes.append((chrom, s, e, gid, attr(a, "gene_name"), strand, attr(a, "gene_type")))
        elif kind == "CDS":
            feats.append((chrom, s, e, "CDS", gid, strand))
        elif kind == "UTR":
            # GENCODE labels UTR without 5'/3'; resolve against the transcript's CDS span below
            feats.append((chrom, s, e, "UTR?" + attr(a, "transcript_id"), gid, strand))
        elif kind == "exon":
            tt = attr(a, "transcript_type")
            if tt != "protein_coding":
                feats.append((chrom, s, e, "exon_nc", gid, strand))
        if kind == "CDS":
            tid = attr(a, "transcript_id")
            lo, hi = cds_by_tx.get(tid, (10**12, -1))
            cds_by_tx[tid] = (min(lo, s), max(hi, e))

def resolve(r):
    chrom, s, e, k, gid, strand = r
    if not k.startswith("UTR?"):
        return r
    lo, hi = cds_by_tx.get(k[4:], (None, None))
    if lo is None:
        return (chrom, s, e, "exon_nc", gid, strand)
    upstream = e <= lo
    k2 = ("UTR5" if upstream else "UTR3") if strand == "+" else ("UTR3" if upstream else "UTR5")
    return (chrom, s, e, k2, gid, strand)

feats = [resolve(r) for r in feats]
w = lambda p, rows: Path(p).write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
genes.sort(); feats.sort()
w(out / "genes.bed", genes)
w(out / "features.bed", feats)

sh = lambda c: subprocess.run(c, shell=True, check=True, executable="/bin/bash")
g = out / "genes.bed"
sh(f"awk '$6==\"+\"' {g} | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > {out}/plus.tmp")
sh(f"awk '$6==\"-\"' {g} | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > {out}/minus.tmp")
sh(f"bedtools intersect -a {out}/plus.tmp -b {out}/minus.tmp | sort -k1,1 -k2,2n | bedtools merge > {out}/strand_ambiguous.bed")
sh(f"{{ bedtools subtract -a {out}/plus.tmp -b {out}/minus.tmp | awk 'BEGIN{{OFS=\"\\t\"}}{{print $1,$2,$3,\"+\"}}'; "
   f"bedtools subtract -a {out}/minus.tmp -b {out}/plus.tmp | awk 'BEGIN{{OFS=\"\\t\"}}{{print $1,$2,$3,\"-\"}}'; }} "
   f"| sort -k1,1 -k2,2n > {out}/strand_unique.bed")
sh(f"zcat {alu} | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge | bedtools intersect -a stdin -b {out}/strand_unique.bed -wa -wb "
   f"| awk 'BEGIN{{OFS=\"\\t\"}}{{s=($2>$5?$2:$5); e=($3<$6?$3:$6); print $1,s,e,$7}}' | sort -k1,1 -k2,2n > {out}/alu_genic_stranded.bed")
sh(f"rm -f {out}/plus.tmp {out}/minus.tmp")
for p in ["genes.bed", "features.bed", "strand_unique.bed", "strand_ambiguous.bed", "alu_genic_stranded.bed"]:
    n = sum(1 for _ in open(out / p))
    print(p, n)
