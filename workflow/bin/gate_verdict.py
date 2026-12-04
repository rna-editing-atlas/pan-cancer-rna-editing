#!/usr/bin/env python3
"""Automatic gate verdict + exclusion manifest (rule fixed before results were seen, D-022).
Exclude a sample that FAILs any of Q01, Q02, Q05, Q06, Q10. Gate passes when <= 10 % of samples are
excluded and no cohort loses > 50 % of its samples. Writes <out>/verdict.txt and <out>/exclusions.tsv.
Usage: gate_verdict.py --qc_dir results/qc/gate2 --sheet sheet.tsv --out results/qc/gate2
"""
import argparse
from pathlib import Path
import pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--qc_dir", required=True); ap.add_argument("--sheet", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
g = pd.read_csv(Path(a.qc_dir) / "gate_results.tsv", sep="\t"); sh = pd.read_csv(a.sheet, sep="\t")
crit = g[g.gate.isin(["Q01", "Q02", "Q05", "Q06", "Q10"]) & g.status.str.startswith("FAIL")]
if len(crit):
    ex = crit.groupby("sample").apply(lambda d: ";".join(f"{r.gate}:{r.metric}={r.value:.3g}" for r in d.itertuples())).rename("reason").reset_index()
else:                                            # zero exclusions: build the empty manifest explicitly (pandas cannot rename an empty groupby result)
    ex = pd.DataFrame({"sample": pd.Series(dtype=str), "reason": pd.Series(dtype=str)})
ex = ex.merge(sh[["sample_id", "cohort", "cancer_type", "patient_id"]].rename(columns={"sample_id": "sample"}), on="sample", how="left")
ex["excluded_by"] = "gate_verdict.py (D-022 rule)"
ex.to_csv(out / "exclusions.tsv", sep="\t", index=False)
n = sh.sample_id.nunique(); frac = len(ex) / n if n else 0
coh = sh.groupby("cohort").sample_id.nunique(); exc = ex.groupby("cohort")["sample"].nunique().reindex(coh.index).fillna(0)
worst = (exc / coh).max() if len(coh) else 0
verdict = "PASS" if (frac <= 0.10 and worst <= 0.5) else "FAIL"
txt = f"{verdict}\nsamples={n} excluded={len(ex)} ({frac:.1%}) worst_cohort_excluded_fraction={worst:.2f}\n"
(out / "verdict.txt").write_text(txt); print(txt); print(ex.to_string(index=False) if len(ex) else "no exclusions")
