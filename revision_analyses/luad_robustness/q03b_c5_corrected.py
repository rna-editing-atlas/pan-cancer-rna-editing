#!/usr/bin/env python3
"""D-057 amendment A4: C5 recomputed with uncentred composition PC scores (ΔX = 0 means no change), plus SE ratio and covariate-range
(extrapolation) diagnostics for every C5 model. Validation PD; primary BH family. Supersedes the C5(c) row of q03."""
import warnings
import numpy as np, pandas as pd
import qlib as q
from qlib import fu, CAND, DECM, OUT, UNIV, rep, cstats, summarise
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q03b"); t1 = q.now()
PT = pd.read_csv(OUT / "q03_per_patient.tsv", sep="\t")
SIGN = ["endothelial", "capillary endothelial", "AT1", "AT2", "fibroblast", "smooth muscle/pericyte", "macrophage", "lymphocyte", "lymphatic", "ciliated/club", "proliferation"]


def uncentred_pcs(t):
    Z = t[["d_" + s for s in SIGN]].to_numpy(); sd = Z.std(0, ddof=1); Zc = (Z - Z.mean(0)) / sd
    _, _, Vt = np.linalg.svd(Zc, full_matrices=False); V = Vt[:2].T
    V = V * np.sign(V[SIGN.index("endothelial")])                       # orient: positive = more endothelial
    return (Z / sd) @ V                                                  # no centring: 0 = no change in any signature


co = fu.Cohort("validation", "LUAD", sites=list(CAND.index)); tv = PT[PT.set == "validation"].reset_index(drop=True); assert list(tv.patient) == list(co.patients)
td = PT[PT.set == "discovery"].reset_index(drop=True)
cv = pd.read_csv(q.D / "processed/validation/expression/covariates.tsv", sep="\t").set_index("sample")
prim = cv.loc[co.pairs.tumour, fu.COVCOLS].to_numpy(float) - cv.loc[co.pairs.normal, fu.COVCOLS].to_numpy(float)
pcs = uncentred_pcs(tv); s0 = cstats(co, "M0"); e0 = s0.effect.to_numpy(); se0 = s0.se.to_numpy()
log("uncentred_pc_scores_validation", {"PC1_median": float(np.median(pcs[:, 0])), "PC1_below0": int((pcs[:, 0] < 0).sum()), "PC2_median": float(np.median(pcs[:, 1])), "PC2_below0": int((pcs[:, 1] < 0).sum())})
SPEC = {"PD primary (reference)": (prim, fu.COVCOLS), "(a) ΔADARB1": (tv[["d_ADARB1"]].to_numpy(), ["ΔADARB1"]),
        "(b) Δendothelial + ΔAT1 + ΔAT2": (tv[["d_endothelial", "d_AT1", "d_AT2"]].to_numpy(), ["Δendothelial", "ΔAT1", "ΔAT2"]),
        "(c) composition PC1 + PC2 (uncentred scores; corrected)": (pcs, ["compPC1", "compPC2"]),
        "(d) primary + Δendothelial": (np.column_stack([prim, tv.d_endothelial]), fu.COVCOLS + ["Δendothelial"]),
        "(e) primary + ΔADARB1": (np.column_stack([prim, tv.d_ADARB1]), fu.COVCOLS + ["ΔADARB1"])}
rows = []
for nm, (dX, names) in SPEC.items():
    s = fu.stats_pd(co.dy(), dX); s.index = co.sites; s.loc[~UNIV["PD1"], ["effect", "se", "n"]] = np.nan; rr = rep(s)
    r = s.effect.to_numpy() / e0; k = s.se.to_numpy() / se0
    rng_ = "; ".join(f"{n_}: {int((dX[:, j] > 0).sum())} above / {int((dX[:, j] < 0).sum())} below 0 (median {np.median(dX[:, j]):+.2f})" for j, n_ in enumerate(names))
    rows.append({"model": nm, "covariates": dX.shape[1], "testable_decreases": summarise(rr)["testable"], "replicated_decreases": summarise(rr)["replicated"],
                 "replicated_increases": summarise(rr, ~DECM)["replicated"], "median_retention_decreases": float(np.nanmedian(r[DECM])),
                 "median_se_ratio_decreases": float(np.nanmedian(k[DECM])), "median_retention_increases": float(np.nanmedian(r[~DECM])),
                 "patients_with_covariate_change_above_below_zero": rng_})
C5 = pd.DataFrame(rows); C5.to_csv(OUT / "q03b_C5_corrected.tsv", sep="\t", index=False); log("C5_corrected", C5.round(3).to_dict("records"))
q.ledger("C5-A4", "S (corrected) + X diagnostic", "q03b_c5_corrected.py", "done", "; ".join(f"{r.model.split(' (')[0] if r.model.startswith('(c)') else r.model}: {r.replicated_decreases}/{r.testable_decreases} (ret {r.median_retention_decreases:.2f}, SE ratio {r.median_se_ratio_decreases:.2f})" for r in C5.itertuples()),
         "q03b_C5_corrected.tsv", deviation="supersedes q03 C5(c) (centred PC scores, invalid)", started=t1)
log.save()
