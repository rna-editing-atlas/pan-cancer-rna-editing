#!/usr/bin/env python3
"""x07: null calibration of the set-level tests (spec amendment A4; QA only, changes no test).
Usage: x07_null_calibration.py <cohort> <n_sim> [rho=0.01]
Each simulation draws, for every universe site and library, coverage ~ Poisson(observed per-library coverage) and
edited ~ beta-binomial(level = observed four-arm mean level, intra-class correlation rho) - identical true level in all
arms. x03 (primary, no GLM) and x04 run unchanged on the simulated cohort 'nullcal'; H1 and the secondary rows are
collected. Output: x07_<cohort>_null_calibration.tsv and _summary.json."""
import sys, json, subprocess, shutil
import numpy as np, pandas as pd
from xlib import OUT, WORK

cohort, NS = sys.argv[1], int(sys.argv[2]); RHO = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
PY = sys.executable; HERE = __file__.rsplit("/", 1)[0]
z = np.load(WORK / cohort / "counts_stranded.npz", allow_pickle=True)
E, Rr, sites, samples = z["edited"].astype(float), z["ref"].astype(float), z["sites"], list(z["samples"])
C = E + Rr
qc = pd.read_csv(OUT / f"x01_{cohort}_library_qc.tsv", sep="\t").set_index("sample").loc[samples]
arm = qc.condition.to_numpy(); ARMS = ["control", "siADAR1", "siADAR2", "siADAR1_ADAR2"]
with np.errstate(invalid="ignore", divide="ignore"):
    L = np.where(C >= 10, E / C, np.nan)
    lvl = np.nanmean(np.stack([np.nanmean(L[:, arm == a], 1) for a in ARMS], 1), 1)
lvl = np.clip(np.nan_to_num(lvl, nan=0.0), 1e-4, 1 - 1e-4)
(WORK / "nullcal").mkdir(exist_ok=True)
pd.DataFrame({"sample": samples, "condition": arm}).to_csv(OUT / "x01_nullcal_library_qc.tsv", sep="\t", index=False)
rng = np.random.default_rng(20261119); rows = []
a_ = lvl * (1 / RHO - 1); b_ = (1 - lvl) * (1 / RHO - 1)
for k in range(NS):
    Cs = rng.poisson(C)
    p = rng.beta(a_[:, None].repeat(len(samples), 1), b_[:, None].repeat(len(samples), 1))
    Es = rng.binomial(Cs, p)
    for m in ("stranded",):
        np.savez_compressed(WORK / "nullcal" / f"counts_{m}.npz", edited=Es, ref=Cs - Es, sites=sites, samples=np.array(samples))
    subprocess.run([PY, f"{HERE}/x03_site_stats.py", "nullcal", "stranded", "10", "2", "0.05", "primary"], check=True, capture_output=True)
    r = subprocess.run([PY, f"{HERE}/x04_sets.py", "nullcal"], check=True, capture_output=True)
    s = pd.read_csv(OUT / "x04_nullcal_set_level.tsv", sep="\t"); s["sim"] = k; rows.append(s)
    print(k, s.set_index("label").loc["H1_primary", ["D", "p_D"]].to_dict(), flush=True)
R = pd.concat(rows)
R.to_csv(OUT / f"x07_{cohort}_null_calibration.tsv", sep="\t", index=False)
summ = {"cohort": cohort, "n_sim": NS, "rho": RHO,
        "rejection_rate_alpha0.05": R.groupby("label").p_D.apply(lambda p: float((p < 0.05).mean())).to_dict(),
        "mean_D": R.groupby("label").D.mean().to_dict(), "sd_D": R.groupby("label").D.std().to_dict(),
        "mean_CI_width": (R.D_hi - R.D_lo).groupby(R.label).mean().to_dict()}
json.dump(summ, open(OUT / f"x07_{cohort}_null_calibration_summary.json", "w"), indent=1)
for f in OUT.glob("x0[134]_nullcal_*"): f.unlink()
shutil.rmtree(WORK / "nullcal", ignore_errors=True)
print(json.dumps(summ["rejection_rate_alpha0.05"], indent=1))
