"""UCSC hg38 rmsk + simpleRepeat -> sorted BED6+ used for Alu / repetitive(non-Alu) /
non-repetitive site classification (SA1). Keeps primary chromosomes chr1-22,X,Y,M
(GENCODE primary-assembly naming). Columns: chrom start end repName strand repClass repFamily.
Usage: python build_repeat_bed.py <rmsk.txt.gz> <simpleRepeat.txt.gz> <out_prefix>"""
import sys
import pandas as pd
rm, sr, pre = sys.argv[1:4]
chroms = [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y", "M"]]
cols = ["bin", "swScore", "milliDiv", "milliDel", "milliIns", "genoName", "genoStart", "genoEnd",
        "genoLeft", "strand", "repName", "repClass", "repFamily", "repStart", "repEnd", "repLeft", "id"]
r = pd.read_csv(rm, sep="\t", header=None, names=cols, usecols=["genoName", "genoStart", "genoEnd",
                "strand", "repName", "repClass", "repFamily"])
r = r[r.genoName.isin(chroms)]
b = r[["genoName", "genoStart", "genoEnd", "repName", "strand", "repClass", "repFamily"]]
b.columns = ["chrom", "start", "end", "name", "strand", "rep_class", "rep_family"]
s = pd.read_csv(sr, sep="\t", header=None, usecols=[1, 2, 3, 16])
s.columns = ["chrom", "start", "end", "seq"]
s = s[s.chrom.isin(chroms)]
s = s.assign(name="trf", strand=".", rep_class="Simple_repeat_TRF", rep_family="trf")[b.columns]
allb = pd.concat([b, s]).sort_values(["chrom", "start", "end"])
allb.to_csv(pre + ".repeats.bed", sep="\t", header=False, index=False)
alu = b[b.rep_family == "Alu"]
alu.to_csv(pre + ".alu.bed", sep="\t", header=False, index=False)
print("repeats", len(allb), "alu", len(alu), "alu_bp", int((alu.end - alu.start).sum()))
