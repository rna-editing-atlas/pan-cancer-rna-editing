#!/usr/bin/env python3
"""D-061 gate V0: the matrix-level implementation (vlib) must reproduce GSE87340 exactly before GSE140343 is analysed.
Checks: frozen universe membership per model, per-site effect/se/n against per_cancer_effects_validation.tsv.gz (M0, PD1, M1),
and the replication counts 196/318 (M0) plus the PD1/M1 counts given by the frozen-table path (luad_robustness qlib)."""
import sys
import numpy as np, pandas as pd
import vlib as v
from vlib import fu, CAND, DECM

log = v.Log("v00"); t0 = v.now()
co = v.CohortData("GSE87340", sites=list(CAND.index))
log("pairs", len(co.pairs)); log("excluded", co.excluded)
PV = pd.read_csv(fu.A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
ok = True; res = {}
for m in ("M0", "PD1", "M1"):
    s = v.stats(co, m); T = fu.table_stats(PV, m, "LUAD").reindex(CAND.index)
    univ_tab = T.n.notna().to_numpy(); univ_new = s.n.notna().to_numpy() & co.in_univ
    # the frozen table has n for every site in the universe (n may be < 10); compare universe membership
    d_univ = int((univ_tab != co.in_univ).sum())
    both = univ_tab & co.in_univ
    de = np.nanmax(np.abs(s.effect.to_numpy()[both] - T.effect.to_numpy()[both]))
    ds = np.nanmax(np.abs(s.se.to_numpy()[both] - T.se.to_numpy()[both]))
    dn = int(np.nansum(s.n.to_numpy()[both] != T.n.to_numpy()[both]))
    r_new = v.summarise(v.rep({"LUAD": s})); r_tab = v.summarise(v.rep({"LUAD": T}))
    res[m] = {"universe_mismatch": d_univ, "max_abs_effect_diff": float(de), "max_abs_se_diff": float(ds), "n_mismatch": dn, "new": r_new, "frozen_table": r_tab}
    log(m, res[m])
    ok &= d_univ == 0 and de < 1e-5 and ds < 1e-5 and dn == 0 and r_new == r_tab
ok &= res["M0"]["new"] == {"testable": 318, "replicated": 196, "same_direction": 296}
# precision diagnostic: the frozen table was computed from a float32 level matrix (estimator_sensitivity.py). Recompute M0 with
# the same float32 logit; if the residual difference vanishes, the 1e-6-scale differences above are float32 rounding only.
L32 = lambda L: np.log((L.astype(np.float32) + 0.01) / 1.02 / (1 - (L.astype(np.float32) + 0.01) / 1.02)).astype(np.float64)
c32 = co.keep(np.arange(len(co.pairs))); c32.yt = np.where(co.mt, L32(co.lt), np.nan); c32.yn = np.where(co.mn, L32(co.ln), np.nan)
s32 = v.stats(c32, "M0"); T0 = fu.table_stats(PV, "M0", "LUAD").reindex(CAND.index); b = T0.n.notna().to_numpy() & co.in_univ
log("float32_M0_max_abs_effect_diff", float(np.nanmax(np.abs(s32.effect.to_numpy()[b] - T0.effect.to_numpy()[b]))))
log("GATE_V0", "PASS" if ok else "FAIL"); log.save()
pd.DataFrame([{"model": m, **{k: (json if False else val) for k, val in r.items() if k not in ("new", "frozen_table")},
               **{f"new_{k}": val for k, val in r["new"].items()}, **{f"table_{k}": val for k, val in r["frozen_table"].items()}} for m, r in res.items()]
             ).to_csv(v.OUT / "v00_gate.tsv", sep="\t", index=False)
v.ledger("V0", "P (gate)", "v00_gate.py", "PASS" if ok else "FAIL",
         "; ".join(f"{m}: {r['new']['replicated']}/{r['new']['testable']} vs table {r['frozen_table']['replicated']}/{r['frozen_table']['testable']}, universe mismatch {r['universe_mismatch']}, max |Δeffect| {r['max_abs_effect_diff']:.1e}" for m, r in res.items()),
         "v00_gate.tsv; v00_log.json", started=t0)
sys.exit(0 if ok else 1)
