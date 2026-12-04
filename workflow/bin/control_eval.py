#!/usr/bin/env python3
"""Negative-control evaluation per cell line (Q12/Q13/Q13b + replicate concordance), Gate 1.
Inputs: --sa1_dir (controls per-sample outputs), --cohort_dir (controls cohort.nf outdir), --sheet controls_v2.tsv.
For each cell line (patient_id): mean AEI (unstranded and, when present, strand-aware), HC A>G sites per
1e6 usable pairs, non-A>G HC sites per 1e6, KO/WT ratios; replicate concordance = pairwise Spearman of site
levels among WT replicates on sites measurable (edited+ref >= quant_min_cov) in both replicates.
Output: results/qc/controls/control_eval.tsv (+ replicate_concordance.tsv)
"""
import argparse, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--sa1_dir", required=True); ap.add_argument("--cohort_dir", required=True)
ap.add_argument("--sheet", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
sa1, coh, out = Path(a.sa1_dir), Path(a.cohort_dir), Path(a.out); out.mkdir(parents=True, exist_ok=True)
sheet = pd.read_csv(a.sheet, sep="\t")
qc = pd.read_csv(coh / "candidates/qc_spectrum.tsv", sep="\t")
rows = []
for r in sheet.itertuples():
    s = r.sample_id
    pairs = int(open(sa1 / "align" / f"{s}.flagstat.final.txt").readline().split()[0]) // 2
    ae = pd.read_csv(sa1 / "aei" / f"{s}.aei.tsv", sep="\t").set_index("type")["index_pct"]
    st = sa1 / "aei_stranded" / f"{s}.aei_stranded.tsv"
    aes = pd.read_csv(st, sep="\t").set_index("type")["index_pct"] if st.exists() else None
    q = qc[qc["sample"] == s].iloc[0] if (qc["sample"] == s).any() else None
    nonag = sum(q[c] for c in qc.columns if c.startswith("n_") and c != "n_AG") if q is not None else np.nan
    rows.append({"sample": s, "cell_line": r.patient_id, "group": r.tumor_normal, "usable_pairs": pairs,
                 "AEI_unstranded": ae["A2G"], "SNR_unstranded": ae["AEI_SNR"],
                 "AEI_stranded": aes["A2G"] if aes is not None else np.nan,
                 "SNR_stranded": aes["AEI_SNR"] if aes is not None else np.nan,
                 "hc_AG_per_1e6": (q["hc_AG_sites"] / pairs * 1e6) if q is not None else np.nan,
                 "nonAG_hc_per_1e6": nonag / pairs * 1e6 if q is not None else np.nan,
                 "AG_fraction": q["AG_fraction_all_hc_sites"] if q is not None else np.nan})
m = pd.DataFrame(rows)
summ = []
for cl, g in m.groupby("cell_line"):
    wt, ko = g[g.group == "control_wt"], g[g.group == "control_adar1ko"]
    rec = {"cell_line": cl, "n_wt": len(wt), "n_ko": len(ko)}
    for col, gate in [("AEI_unstranded", "Q12"), ("AEI_stranded", "Q12s"), ("hc_AG_per_1e6", "Q13"), ("nonAG_hc_per_1e6", "Q13b")]:
        w, k = wt[col].mean(), ko[col].mean()
        ratio = k / w if w else np.nan
        rec[f"{col}_wt"] = w; rec[f"{col}_ko"] = k; rec[f"{col}_ratio"] = ratio
        if gate == "Q13b":
            rec[gate] = "NA" if pd.isna(ratio) else ("PASS" if ratio > 0.5 else "WARN")
        else:
            rec[gate] = "NA" if pd.isna(ratio) else ("PASS" if ratio <= 0.30 else ("WARN" if ratio <= 0.60 else "FAIL"))
    summ.append(rec)
summ = pd.DataFrame(summ)
m.to_csv(out / "control_samples.tsv", sep="\t", index=False)
summ.to_csv(out / "control_eval.tsv", sep="\t", index=False)

prm = json.load(open(Path(__file__).resolve().parents[3] / "config/editing_params.json"))
L = pd.read_csv(coh / "matrix/editing_long.tsv.gz", sep="\t", usecols=["site_id", "sample", "level", "missing_reason"])
wide = L[L.missing_reason.fillna("") == ""].pivot(index="site_id", columns="sample", values="level")
rc = []
for cl, g in m.groupby("cell_line"):
    for grp in ("control_wt", "control_adar1ko"):
        ss = g[g.group == grp]["sample"].tolist()
        for x, y in itertools.combinations(ss, 2):
            d = wide[[x, y]].dropna()
            d = d[(d > 0).any(axis=1)]
            rho = stats.spearmanr(d[x], d[y]).statistic if len(d) > 50 else np.nan
            pr = stats.pearsonr(d[x], d[y]).statistic if len(d) > 50 else np.nan
            rc.append({"cell_line": cl, "group": grp, "a": x, "b": y, "shared_measurable_sites": len(d), "spearman": rho, "pearson": pr})
rc = pd.DataFrame(rc); rc.to_csv(out / "replicate_concordance.tsv", sep="\t", index=False)
print(m.round(3).to_string(index=False)); print(summ.round(3).to_string(index=False)); print(rc.round(3).to_string(index=False))
