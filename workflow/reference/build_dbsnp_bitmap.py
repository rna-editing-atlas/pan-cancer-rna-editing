"""One-time: dbSNP b157 SNV positions (all alleles, any frequency) as per-chromosome bitmaps for O(1)
membership tests in SA1 candidate filtering (replaces per-site tabix queries; D-025).
Output: <out>/dbsnp157_snv_positions.npz  (key = chr name, value = packed uint8 bit array, 1-based pos)
Usage: python build_dbsnp_bitmap.py <dbsnp.vcf.gz> <chrmap.tsv> <genome.fa.fai> <out_dir>
"""
import subprocess, sys
from pathlib import Path
import numpy as np
vcf, chrmap, fai, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
out.mkdir(parents=True, exist_ok=True)
nc2chr = dict(l.split() for l in open(chrmap) if l.strip())
length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
arrays = {}
for nc, chrom in nc2chr.items():
    if chrom not in length:
        continue
    bits = np.zeros(length[chrom] + 2, dtype=bool)
    p = subprocess.Popen(["bcftools", "query", "-r", nc, "-i", 'INFO/VC="SNV"', "-f", "%POS\n", vcf], stdout=subprocess.PIPE, text=True)
    pos = np.loadtxt(p.stdout, dtype=np.int64) if True else None
    p.wait()
    if pos.size:
        bits[pos] = True
    arrays[chrom] = np.packbits(bits)
    print(chrom, int(bits.sum()), flush=True)
np.savez_compressed(out / "dbsnp157_snv_positions.npz", **arrays)
print("done")
