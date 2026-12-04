#!/usr/bin/env python3
"""D-063 C, completion step. c01_structure.py (job 9902) wrote c01_site_structure.tsv.gz and printed its set tests, then spent
>1 h folding clusters single-threaded and was cancelled. This script recomputes the set tests from the saved site table with the
identical code and seed (results must equal the printed c01 values) and folds the 22 clusters in parallel. Deviation: each cluster
uses its own RNG stream (seed + cluster index) instead of one shared stream; the stochastic draws therefore differ from what the
cancelled job would have produced, the definition does not."""
import os, sys
sys.path[:0] = [p for p in [__import__("os").environ.get("VIENNARNA_SITE")] if p]   # optional site dir of the ViennaRNA 2.8.0 Python bindings
import numpy as np, pandas as pd
from multiprocessing import Pool
import RNA
import dlib as d

log = d.Log("c01"); t0 = d.now()
T = d.site_table()
M = {k: pd.read_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t") for k in ("R172", "R420")}
S = pd.read_csv(d.OUT / "c01_site_structure.tsv.gz", sep="\t", index_col=0)
FLANKS = (50, 100, 200)
log("viennarna", RNA.__version__); log("n_sites", len(S)); log("errors", int(S.get("error", pd.Series(dtype=object)).notna().sum()))
log("ref_not_A", int(S.get("ref_not_A", pd.Series(dtype=object)).notna().sum()))
res = {}
for k in ("R172", "R420"):
    res[k] = {}
    for fl in FLANKS:
        for col in (f"ppaired_ref_{fl}", f"partnerC_{fl}", f"ddG_ens_{fl}"):
            res[k][col] = d.set_test(S[col], T, k, M[k])
        keep = ~S[f"boundary_within_{fl}"]
        res[k][f"ppaired_ref_{fl}_noboundary"] = d.set_test(S[f"ppaired_ref_{fl}"].where(keep), T, k, M[k])
    res[k]["plfold_unpaired"] = d.set_test(S.plfold_unpaired, T, k, M[k])
    res[k]["inverted_alu_2kb"] = d.set_test(S.inverted_alu_2kb, T, k, M[k])
    res[k]["partnerU_100"] = d.set_test(S.partnerU_100, T, k, M[k])
log("C_set_tests", res)
log("note_partnerC", "undefined by construction (A.C is not an allowed pair in the nearest-neighbour model); amendment A5")
md = RNA.md(); md.temperature = 37.0
R = T[T.R172].copy(); R["chrom_"] = R.index.str.split(":").str[0]; R["pos_"] = R.index.str.split(":").str[1].astype(int); R["str_"] = R.index.str.split(":").str[2]
clusters = []
for (ch, st), g in R.groupby(["chrom_", "str_"]):
    p = g.sort_values("pos_"); arr = p.pos_.to_numpy(); ids = p.index.to_numpy(); i = 0
    while i < len(arr):
        j = i
        while j + 1 < len(arr) and arr[j + 1] - arr[i] <= 500: j += 1
        if j - i + 1 >= 3: clusters.append((ch, st, list(ids[i:j + 1]))); i = j + 1
        else: i += 1


def fold_cluster(args):
    ci, (ch, st, ids) = args
    rng = np.random.default_rng(d.SEED + ci)
    ps = [int(x.split(":")[1]) for x in ids]; a, b = min(ps) - 100, max(ps) + 100
    seq = d.fetch(ch, a - 1, b); offs = [p - a for p in ps]
    if st == "-": seq = d.revcomp(seq); offs = [len(seq) - 1 - o for o in offs]
    seq = seq.replace("T", "U")
    if any(seq[o] != "A" for o in offs): return {"cluster": ids[0], "error": "ref_not_A"}
    lv = np.nan_to_num(T.level_N140.reindex(ids).to_numpy(), nan=0.0)

    def ens(edits):
        s = list(seq)
        for o, e in zip(offs, edits):
            if e: s[o] = "G"
        fc = RNA.fold_compound("".join(s), md); _, m = fc.mfe(); fc.exp_params_rescale(m); return fc.pf()[1]
    g0 = ens([0] * len(offs)); g1 = ens([1] * len(offs))
    sto = [ens(rng.random(len(offs)) < lv) - g0 for _ in range(200)]
    return {"cluster": f"{ch}:{a}-{b}:{st}", "gene": T.gene.get(ids[0]), "n_sites": len(ids), "length": len(seq), "ens_unedited": g0,
            "ddG_fully_edited": g1 - g0, "ddG_observed_levels_median": float(np.median(sto)), "ddG_observed_levels_q05": float(np.quantile(sto, 0.05)),
            "ddG_observed_levels_q95": float(np.quantile(sto, 0.95)), "mean_level_normal": float(lv.mean())}


if __name__ == "__main__":
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))) as pool:
        crow = pool.map(fold_cluster, list(enumerate(clusters)), chunksize=1)
    C = pd.DataFrame(crow); C.to_csv(d.OUT / "c01_clusters.tsv", sep="\t", index=False)
    log("C_clusters", {"n": len(C), "genes": C.get("gene", pd.Series(dtype=object)).tolist()})
    log.save()
    r = res["R172"]
    d.ledger("C", "P (completion of cancelled job 9902; parallel cluster folding)", "c01b_tests_clusters.py", "done",
             f"R172 ppaired100 {r['ppaired_ref_100']['observed']:.3f} vs {r['ppaired_ref_100']['null_mean']:.3f} p={r['ppaired_ref_100']['p_two_sided']:.3g}; "
             f"ddG100 p={r['ddG_ens_100']['p_two_sided']:.3g}; invAlu {r['inverted_alu_2kb']['observed']:.3f} vs {r['inverted_alu_2kb']['null_mean']:.3f} p={r['inverted_alu_2kb']['p_two_sided']:.3g}; "
             f"partnerC undefined (A5); clusters {len(C)}", "c01_log.json; c01_clusters.tsv",
             deviation="cluster RNG streams per cluster (seed+index); set tests recomputed from saved site table", started=t0)
