#!/usr/bin/env python3
"""D-057 A3: compare the original D-040 adjustment audit (results/tables/audit) with the sentinel-fixed rerun (q09). Non-LOCO models must be
identical (control); M6, M7 and PD6 (LOCO-chromosome index) are the affected models."""
import numpy as np, pandas as pd
import qlib as q
OLD = q.A; NEW = q.OUT / "q09_d040_sentinel_fixed"; log = q.Log("q09b"); t1 = q.now(); rows = []
for S in ("discovery", "validation"):
    o = pd.read_csv(OLD / f"adjustment_sensitivity_{S}.tsv", sep="\t").set_index("model"); n = pd.read_csv(NEW / f"adjustment_sensitivity_{S}.tsv", sep="\t").set_index("model")
    for m in o.index:
        num = [c for c in o.columns if c != "set" and pd.api.types.is_numeric_dtype(o[c])]
        diff = float(np.nanmax(np.abs(o.loc[m, num].to_numpy(float) - n.loc[m, num].to_numpy(float))))
        rows.append({"set": S, "model": m, "loco_model": "LOCO" in m, "meta_fdr05_original": int(o.loc[m, "meta_fdr05"]), "meta_fdr05_fixed": int(n.loc[m, "meta_fdr05"]),
                     "overlap_with_primary_original": o.loc[m, "overlap_with_primary_sig"], "overlap_with_primary_fixed": n.loc[m, "overlap_with_primary_sig"], "max_abs_diff_any_column": diff})
CMP = pd.DataFrame(rows); CMP.to_csv(q.OUT / "q09b_d040_original_vs_fixed.tsv", sep="\t", index=False); log("compare", CMP.to_dict("records"))
ctrl = CMP[~CMP.loco_model]; assert (ctrl.max_abs_diff_any_column < 1e-9).all(), "non-LOCO models changed: fix is not isolated"
other = {}
for f in ("null_calibration_discovery.tsv", "spikein_recovery_discovery.tsv", "observed_retention_discovery.tsv", "collinearity_discovery.tsv", "collinearity_validation.tsv"):
    a = pd.read_csv(OLD / f, sep="\t"); b = pd.read_csv(NEW / f, sep="\t"); other[f] = bool(a.equals(b)) or (a.shape == b.shape and all(
        np.allclose(a[c].to_numpy(float), b[c].to_numpy(float), equal_nan=True) if pd.api.types.is_numeric_dtype(a[c]) else (a[c].astype(str) == b[c].astype(str)).all() for c in a.columns))
log("other_outputs_identical", other)
lo = CMP[CMP.loco_model]
q.ledger("A3-D040", "correction", "q09_d040_adjustment_sensitivity_sentinel_fixed.py + q09b_compare_d040.py", "done",
         "non-LOCO models identical (control passed); " + "; ".join(f"{r.set} {r.model}: {r.meta_fdr05_original} -> {r.meta_fdr05_fixed} sites at meta FDR<0.05" for r in lo.itertuples()) +
         f"; other audit outputs identical: {other}", "q09b_d040_original_vs_fixed.tsv; q09_d040_sentinel_fixed/", started=t1)
log.save()
