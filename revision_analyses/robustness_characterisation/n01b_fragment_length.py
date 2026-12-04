#!/usr/bin/env python3
"""D-062 B2b (amendment A3): unspliced fragment length (median |TLEN| of properly paired primary read-1 alignments with no N
in their own or mate CIGAR) for GSE140343 and GSE87340 LUAD pairs; paired tumour - normal comparison per cohort.
Read-only BAM access on the compute node."""
import sys
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam
from scipy import stats as ss
import nlib as n

log = n.Log("n01b"); t0 = n.now()
ALN = {"GSE140343": n.D / "intermediate/gse140343_persample/align", "GSE87340": n.D / "intermediate/persample/align"}


def frag(arg):
    coh, s = arg
    b = pysam.AlignmentFile(str(ALN[coh] / f"{s}.bam")); tl = []; seen = 0
    for r in b.fetch(until_eof=True):
        if not (r.is_proper_pair and r.is_read1) or r.is_secondary or r.is_supplementary or r.template_length == 0:
            continue
        seen += 1
        if "N" in r.cigarstring or "N" in (r.get_tag("MC") if r.has_tag("MC") else "N"):
            continue
        tl.append(abs(r.template_length))
        if len(tl) >= 2_000_000: break
    tl = np.array(tl)
    return {"cohort": coh, "sample": s, "frag_unspliced_median": float(np.median(tl)), "frag_unspliced_iqr": float(np.subtract(*np.percentile(tl, [75, 25]))),
            "n_unspliced": len(tl), "unspliced_fraction_of_seen": len(tl) / max(seen, 1)}


if __name__ == "__main__":
    jobs, pairs = [], {}
    for coh in ALN:
        co = n.v.CohortData(coh, sites=list(n.CAND.index)[:5]); pairs[coh] = co.pairs
        jobs += [(coh, s) for s in sorted(set(co.pairs.tumour) | set(co.pairs.normal))]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        F = pd.DataFrame(p.map(frag, jobs)).set_index("sample")
    F.to_csv(n.OUT / "n01b_fragment_length.tsv", sep="\t")
    out = {}
    for coh, pr in pairs.items():
        x = F.loc[pr.tumour, "frag_unspliced_median"].to_numpy(); y = F.loc[pr.normal, "frag_unspliced_median"].to_numpy()
        out[coh] = {"pairs": len(pr), "median_T": float(np.median(x)), "median_N": float(np.median(y)), "median_T_minus_N": float(np.median(x - y)),
                    "pairs_T_gt_N": int((x > y).sum()), "wilcoxon_p": float(ss.wilcoxon(x - y).pvalue),
                    "range_T": [float(x.min()), float(x.max())], "range_N": [float(y.min()), float(y.max())]}
    log("B2b", out); log.save()
    n.ledger("N01b", "B2b (A3)", "n01b_fragment_length.py", "done",
             "; ".join(f"{c}: T {o['median_T']:.0f} vs N {o['median_N']:.0f}, T>N {o['pairs_T_gt_N']}/{o['pairs']}" for c, o in out.items()),
             "n01b_fragment_length.tsv", started=t0)
