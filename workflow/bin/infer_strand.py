#!/usr/bin/env python3
"""Infer library strandedness from STAR ReadsPerGene.out.tab (column 3 = read1 sense,
column 4 = read1 antisense, htseq-count -s yes / -s reverse). Output TSV:
sample, n_sense, n_antisense, frac_antisense, library_type, reditools_s, jacusa_P
library_type: FR (read1 sense; REDItools -s 1), RF (dUTP; -s 2), UNSTRANDED (-s 0).
Thresholds: >=0.80 of assigned reads on one orientation => stranded; <=0.60 => unstranded;
between => AMBIGUOUS (treated as unstranded, flagged WARN in QC)."""
import sys
sample, tab = sys.argv[1], sys.argv[2]
s = a = 0
for line in open(tab):
    f = line.split("\t")
    if f[0].startswith("N_"):
        continue
    s += int(f[2]); a += int(f[3])
fa = a / (s + a) if s + a else float("nan")
if fa >= 0.8:
    lt, rs, jp = "RF", 2, "RF-FIRSTSTRAND"
elif fa <= 0.2:
    lt, rs, jp = "FR", 1, "FR-SECONDSTRAND"
elif 0.4 <= fa <= 0.6:
    lt, rs, jp = "UNSTRANDED", 0, "UNSTRANDED"
else:
    lt, rs, jp = "AMBIGUOUS", 0, "UNSTRANDED"
print("sample\tn_sense\tn_antisense\tfrac_antisense\tlibrary_type\treditools_s\tjacusa_P")
print(f"{sample}\t{s}\t{a}\t{fa:.4f}\t{lt}\t{rs}\t{jp}")
