#!/usr/bin/env python3
"""D-057 Family 4 S1 (+ S2, S3 descriptive): power-matched per-cancer decreases across discovery cancers. Plan §Family 4.
Subsample each cancer to n pairs (100 subsamples, seed 20261120); per-cancer two-sided one-sample t-test of within-patient Δlogit
over that cancer's frozen eligible universe (r01_per_cancer_tests), testable if >=10 pairs measurable (>=20 reads) in the subsample;
BH over the testable sites of that subsample. Gate: the full-sample recomputation reproduces the frozen per-cancer counts."""
import warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
import qlib as q
from qlib import fu, OUT
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q05"); rng = np.random.default_rng(q.SEED); t1 = q.now()
PCT = pd.read_csv(q.R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
P = pd.read_csv(q.R49 / "r03_pairs_discovery.tsv", sep="\t"); st = pd.read_csv(q.MAT["discovery"] / "sites.tsv", sep="\t", usecols=["site_id"]).site_id
CANCERS = ["STAD", "LUAD", "HNSC", "THCA", "LIHC", "BRCA", "KIRC"]


def test(dy):
    s = fu.stats_m0(dy); ok = ((s.n >= 10) & (s.se > 0)).to_numpy(); p = np.full(len(s), np.nan)
    p[ok] = 2 * stats.t.sf(np.abs(s.effect.to_numpy()[ok] / s.se.to_numpy()[ok]), s.n.to_numpy()[ok] - 1); qq = q.bh(p); sig = qq < 0.05; e = s.effect.to_numpy()
    return int(ok.sum()), int((sig & (e < 0)).sum()), int((sig & (e > 0)).sum())


DY = {}; gate = []
for c in CANCERS:
    pc = P[P.cancer == c]; smp = list(pc.tumour) + list(pc.normal); n = len(pc)
    el = PCT[PCT.cancer == c]; rows = st.isin(el.site_id).to_numpy()
    lv = pq.read_table(q.MAT["discovery"] / "level_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)[rows]
    er = pq.read_table(q.MAT["discovery"] / "er_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)[rows]
    DY[c] = np.where((er[:, :n] >= 20) & (er[:, n:] >= 20), fu.logit(lv[:, :n]) - fu.logit(lv[:, n:]), np.nan); del lv, er
    tt, nd, ni = test(DY[c]); fz = el[el.fdr_within_cancer < 0.05]
    gate.append({"cancer": c, "pairs": n, "eligible_sites": int(rows.sum()), "testable": tt, "decreases": nd, "increases": ni,
                 "frozen_decreases": int((fz.effect < 0).sum()), "frozen_increases": int((fz.effect > 0).sum())})
G = pd.DataFrame(gate); log("gate", G.to_dict("records"))
assert (G.decreases == G.frozen_decreases).all() and (G.increases == G.frozen_increases).all(), "S1 gate failed"
rows = []
for n_sub in (11, 50):
    for c in CANCERS:
        npair = DY[c].shape[1]
        if npair < n_sub: continue
        for b in range(100):
            idx = np.sort(rng.choice(npair, n_sub, replace=False)); tt, nd, ni = test(DY[c][:, idx])
            rows.append({"n_pairs": n_sub, "cancer": c, "subsample": b, "testable": tt, "decreases": nd, "increases": ni, "frac_decrease": nd / (nd + ni) if nd + ni else np.nan,
                         "decreases_per_1000_testable": 1000 * nd / tt if tt else np.nan})
S1 = pd.DataFrame(rows); S1.to_csv(OUT / "q05_S1_subsamples.tsv.gz", sep="\t", index=False, compression="gzip")
q025 = lambda x: float(np.nanpercentile(x, 2.5)); q975 = lambda x: float(np.nanpercentile(x, 97.5))
SS = S1.groupby(["n_pairs", "cancer"]).agg(testable_median=("testable", "median"), dec_median=("decreases", "median"), dec_q025=("decreases", q025), dec_q975=("decreases", q975),
                                            inc_median=("increases", "median"), fracdec_median=("frac_decrease", "median"), fracdec_q025=("frac_decrease", q025), fracdec_q975=("frac_decrease", q975),
                                            dec_per1000_median=("decreases_per_1000_testable", "median")).reset_index()
SS.to_csv(OUT / "q05_S1_summary.tsv", sep="\t", index=False); log("S1", SS.round(3).to_dict("records"))
verdict = {}
for n_sub, g in SS.groupby("n_pairs"):
    lu = g[g.cancer == "LUAD"].iloc[0]; oth = g[g.cancer != "LUAD"]
    verdict[int(n_sub)] = {"LUAD_median_decreases": float(lu.dec_median), "max_other_upper95": float(oth.dec_q975.max()), "cancer_with_max_upper": oth.loc[oth.dec_q975.idxmax(), "cancer"],
                           "LUAD_exceeds_all": bool(lu.dec_median > oth.dec_q975.max())}
log("S1_rule", verdict)
rule = all(v["LUAD_exceeds_all"] for v in verdict.values())
q.ledger("S1", "P", "q05_specificity.py", "done", "gate reproduced; " + "; ".join(f"n={k}: LUAD median {v['LUAD_median_decreases']:.0f} decreases vs highest other upper 95% {v['max_other_upper95']:.0f} ({v['cancer_with_max_upper']})" for k, v in verdict.items()) +
         f"; rule 'observed most clearly in LUAD' {'met' if rule else 'not met'}", "q05_S1_*.tsv*", started=t1)
# S2 (descriptive): same-cancer replication of cancer-level decreases (D-051 table)
t2 = q.now(); sc = pd.read_csv(q.ROOT / "results/replication_audit/a01_same_cancer_replication.tsv", sep="\t"); sc.to_csv(OUT / "q05_S2_same_cancer_copy.tsv", sep="\t", index=False)
log("S2_columns", sc.columns.tolist()); log("S2", sc.to_dict("records"))
q.ledger("S2", "D", "q05_specificity.py", "done", "copied D-051 same-cancer replication table (see q05_S2_same_cancer_copy.tsv); interpreted in the results matrix", "q05_S2_same_cancer_copy.tsv", started=t2)
q.ledger("S3", "D", "(none)", "not re-run (by plan)", "D-051 cross-cancer table (a02_luad_cross_cancer.tsv) used unchanged; selection caveat retained")
q.ledger("S5", "D", "(none)", "not re-run (by plan)", "network rewiring not revisited: no new data or resolution gain (permutation floor and cohort sizes unchanged)")
log.save()
