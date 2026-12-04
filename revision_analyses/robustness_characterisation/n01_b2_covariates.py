#!/usr/bin/env python3
"""D-062 B2: GSE140343 library-level technical covariates, tumour vs normal (paired; Wilcoxon signed-rank, BH within B2).
Sources (read-only): results/qc/gse140343/sample_metrics.tsv (pipeline QC), STAR ReadsPerGene (no-feature and mitochondrial
fractions, unstranded column), BAM insert size (median TLEN of the first 2,000,000 properly paired primary read-1 alignments),
median coverage at testable decreases (editing matrix). Plan §3 B2."""
import sys
from multiprocessing import Pool
import numpy as np, pandas as pd, pyarrow.parquet as pq, pysam
from scipy import stats as ss
import nlib as n
from nlib import fu

log = n.Log("n01"); t0 = n.now()
ALN = n.D / "intermediate/gse140343_persample/align"
QC = pd.read_csv(n.ROOT / "results/qc/gse140343/sample_metrics.tsv", sep="\t").set_index("sample")
co = n.v.CohortData("GSE140343", sites=list(n.CAND.index))
pairs = co.pairs
libs = sorted(set(pairs.tumour) | set(pairs.normal))
G = pd.read_csv(n.D / "reference/gencode_v50/genes.bed", sep="\t", header=None, usecols=[0, 3])
MT = set(G[G[0] == "chrM"][3])


def rpg(s):
    t = pd.read_csv(ALN / f"{s}.ReadsPerGene.out.tab", sep="\t", header=None, index_col=0)[1]
    genes = t[~t.index.str.startswith("N_")]
    assigned = genes.sum(); nf = t["N_noFeature"]; amb = t["N_ambiguous"]
    return {"sample": s, "nofeature_frac": nf / (assigned + nf + amb), "mito_frac": genes[genes.index.isin(MT)].sum() / assigned}


def insert(s, nmax=2_000_000):
    b = pysam.AlignmentFile(str(ALN / f"{s}.bam")); tl = []
    for r in b.fetch(until_eof=True):
        if r.is_proper_pair and r.is_read1 and not r.is_secondary and not r.is_supplementary and r.template_length != 0:
            tl.append(abs(r.template_length))
            if len(tl) >= nmax: break
    tl = np.array(tl)
    return {"sample": s, "insert_median": float(np.median(tl)), "insert_iqr": float(np.subtract(*np.percentile(tl, [75, 25]))), "insert_n": len(tl)}


if __name__ == "__main__":
    R = pd.DataFrame([rpg(s) for s in libs]).set_index("sample")
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        I = pd.DataFrame(p.map(insert, libs)).set_index("sample")
    # median coverage at testable decreases (>=20 reads in both members of a pair at >=10 pairs; v01 testability)
    r140 = pd.read_csv(n.V61 / "V1_site_results.tsv.gz", sep="\t", index_col=0).reindex(co.sites)
    tst = (r140.testability == "testable").to_numpy() & n.DECM[np.isin(n.CAND.index, co.sites)]
    covT = np.nanmedian(np.where(co.ct[tst] > 0, co.ct[tst], np.nan), 0); covN = np.nanmedian(np.where(co.cn[tst] > 0, co.cn[tst], np.nan), 0)
    M = QC[["input_read_pairs", "usable_read_pairs_after_filters", "star_unique_mapped_pct", "star_multi_mapped_pct", "star_mismatch_rate_pct",
            "duplicate_fraction", "frac_antisense", "AEI_pct", "aei_signal_to_noise", "measurable", "hc_AG_sites", "AG_fraction_all_hc_sites"]].join(R).join(I)
    M.to_csv(n.OUT / "n01_library_covariates.tsv", sep="\t")
    rows = []
    for c in M.columns:
        if c == "insert_n": continue
        x = M.loc[pairs.tumour, c].to_numpy(float); y = M.loc[pairs.normal, c].to_numpy(float)
        rows.append({"variable": c, "median_tumour": np.median(x), "median_normal": np.median(y), "median_T_minus_N": np.median(x - y),
                     "pairs_T_gt_N": int((x > y).sum()), "pairs": len(x), "wilcoxon_p": ss.wilcoxon(x - y).pvalue})
    rows.append({"variable": "median_coverage_testable_decreases", "median_tumour": np.median(covT), "median_normal": np.median(covN),
                 "median_T_minus_N": np.median(covT - covN), "pairs_T_gt_N": int((covT > covN).sum()), "pairs": len(covT),
                 "wilcoxon_p": ss.wilcoxon(covT - covN).pvalue})
    B = pd.DataFrame(rows); B["bh_within_B2"] = fu.bh(B.wilcoxon_p.to_numpy())
    B.to_csv(n.OUT / "n01_B2_paired_differences.tsv", sep="\t", index=False)
    pc = pd.DataFrame({"patient": pairs.patient, "tumour": pairs.tumour, "normal": pairs.normal, "cov_T": covT, "cov_N": covN})
    pc.to_csv(n.OUT / "n01_pair_coverage.tsv", sep="\t", index=False)
    log("B2", B.round(5).to_dict("records")); log.save()
    n.ledger("N01", "B2", "n01_b2_covariates.py", "done", f"{len(B)} paired covariates; BH<0.05: {int((B.bh_within_B2 < 0.05).sum())}",
             "n01_library_covariates.tsv; n01_B2_paired_differences.tsv", started=t0)
