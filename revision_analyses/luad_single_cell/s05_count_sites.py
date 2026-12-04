#!/usr/bin/env python3
"""D-058 S05: per-cell base counts at the 3,058 frozen + B0 sites from one batch slice BAM (plan E0 read filters).
Filters: primary, properly paired, MAPQ 255 (STAR unique), not QC-fail; base quality >= 20; >= 6 aligned bases from either read end.
Each fragment (read pair) contributes at most one base per site (mates that disagree are dropped). 'raw' = unique fragments;
'dd' = additionally collapsed to one per (cell, fragment start, mate start, |TLEN|) = per-cell duplicate removal (primary setting).
Bases are on the reference + strand: '+' sites ref A / edit G; '-' sites ref T / edit C. Output: <batch>/site_counts.tsv.gz"""
import sys, gzip
from pathlib import Path
from collections import defaultdict
import pysam, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
D = Path("data/intermediate/luad_singlecell_2026-11-20/maynard")
sites = pd.read_csv(ROOT / "results/luad_single_cell/s01_all_sites.tsv", sep="\t")
REF = {"+": ("A", "G"), "-": ("T", "C")}


def run(batch):
    bd = D / batch; bam = pysam.AlignmentFile(str(bd / "slice.bam"))
    out = gzip.open(bd / "site_counts.tsv.gz.tmp", "wt")
    out.write("site_id\tcell\tA_raw\tG_raw\tother_raw\tA_dd\tG_dd\tother_dd\n")
    for s in sites.itertuples():
        ref, alt = REF[s.strand]; frag = {}
        for col in bam.pileup(s.chrom, s.pos_1based - 1, s.pos_1based, truncate=True, stepper="nofilter", max_depth=10_000_000,
                              min_base_quality=0, ignore_overlaps=False, ignore_orphans=False):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.query_position is None: continue
                r = pr.alignment
                if r.is_secondary or r.is_supplementary or r.is_qcfail or not r.is_proper_pair or r.mapping_quality != 255: continue
                q = pr.query_position
                if r.query_qualities[q] < 20: continue
                if q - r.query_alignment_start < 6 or r.query_alignment_end - 1 - q < 6: continue
                b = r.query_sequence[q]; cls = "A" if b == ref else ("G" if b == alt else "other")
                cell = r.get_tag("RG"); key = (cell, r.query_name)
                if key in frag:
                    if frag[key][0] != cls: frag[key] = ("conflict", frag[key][1])
                else:
                    frag[key] = (cls, (min(r.reference_start, r.next_reference_start), abs(r.template_length)))
        if not frag: continue
        cnt = defaultdict(lambda: [0, 0, 0, 0, 0, 0]); seen = set()
        for (cell, qn), (cls, fk) in frag.items():
            if cls == "conflict": continue
            i = {"A": 0, "G": 1, "other": 2}[cls]; cnt[cell][i] += 1
            if (cell, fk) not in seen:
                seen.add((cell, fk)); cnt[cell][3 + i] += 1
        for cell, v in cnt.items(): out.write(f"{s.site_id}\t{cell}\t" + "\t".join(map(str, v)) + "\n")
    out.close(); (bd / "site_counts.tsv.gz.tmp").rename(bd / "site_counts.tsv.gz")


if __name__ == "__main__":
    for b in sys.argv[1:]: run(b); print("counted", b, flush=True)
