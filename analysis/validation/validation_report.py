#!/usr/bin/env python3
"""Gate 3b deliverables: replication matrix and per-set verdicts from the frozen validation output (protocol v0.7/v0.8).
Inputs: results/tables/validation/validation_candidates.tsv (+summary), discovery tables, SA2 annotation.
Outputs (--out, default results/tables/validation):
  replication_matrix.tsv      one row per candidate, one column block per validation cohort: testable / n pairs /
                              validation effect / one-sided p / verdict (replicated | not_replicated | inconclusive_power |
                              not_testable), plus discovery effect and set membership
  set_verdicts.tsv            per candidate set and test: testable, sign agreement, binomial p, replication rate, verdict
  hub_evidence_updated.tsv    hub audit joined with V4 outcomes
  decision_inputs.json        the quantities the v0.8 decision rule consumes
Verdict rule (frozen v0.7 §3): replicated = same sign AND one-sided p < 0.05; not_replicated = testable, wrong sign or
p >= 0.05 AND the cohort's MDE is below the discovery effect size (adequately powered); inconclusive_power otherwise.
Usage: sa3_validation_report.py --validation DIR --tables DIR --annot FILE --out DIR
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--validation", required=True); ap.add_argument("--tables", required=True); ap.add_argument("--annot", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--sd_logit", type=float, default=0.5)
a = ap.parse_args(); G = Path(a.validation); T = Path(a.tables); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
V = pd.read_csv(G / "validation_candidates.tsv", sep="\t")
ann = pd.read_csv(a.annot, sep="\t", usecols=["site_id", "gene_name", "region", "repeat_class", "recoding", "splice_region_le8nt", "UTR3_seed_sites_gained", "UTR3_seed_sites_lost", "miRNA_seed_position"], low_memory=False).set_index("site_id")
ann["functional"] = ann.recoding.astype(str).eq("True") | ann.splice_region_le8nt.astype(str).eq("True") | ann.miRNA_seed_position.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_gained.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_lost.fillna("").astype(str).ne("")


def mde(n, sd=a.sd_logit):
    """minimum detectable paired effect, 80 % power, one-sided alpha 0.05"""
    return (stats.t.ppf(0.95, max(n - 1, 1)) + stats.t.ppf(0.8, max(n - 1, 1))) * sd / np.sqrt(max(n, 1))


def verdict(r):
    if r.status != "tested":
        return "not_testable"
    if bool(r.get("success", False)):
        return "replicated"
    n = r.get("n", 0)
    if r.test.startswith("V2"):
        return "not_replicated" if n >= 10 and abs(r.disc_effect) >= mde(n) else "inconclusive_power"
    if r.test.startswith("V3"):
        rmin = (stats.norm.ppf(0.95) + stats.norm.ppf(0.8)) / np.sqrt(max(n - 3, 1))
        return "not_replicated" if n >= 10 and abs(np.tanh(r.disc_effect)) >= np.tanh(rmin) else "inconclusive_power"
    return "not_replicated" if n >= 10 else "inconclusive_power"


V["verdict"] = V.apply(verdict, axis=1)
V = V.join(ann[["region", "repeat_class", "recoding", "functional"]], on="site_id")
V.to_csv(out / "validation_candidates_scored.tsv", sep="\t", index=False)
# replication matrix: candidate x (cohort, test)
piv = V.pivot_table(index=["set", "site_id", "gene_name", "region", "repeat_class", "functional"], columns=["test", "cancer"],
                    values=["verdict"], aggfunc="first")
piv.columns = ["_".join([c for c in col if c]) for col in piv.columns.to_flat_index()]
eff = V.pivot_table(index=["set", "site_id"], columns=["test", "cancer"], values="val_effect", aggfunc="first")
eff.columns = ["eff_" + "_".join([c for c in col if c]) for col in eff.columns.to_flat_index()]
disc = V.groupby(["set", "site_id"]).disc_effect.first().rename("discovery_effect")
RM = piv.reset_index().merge(eff.reset_index(), on=["set", "site_id"], how="left").merge(disc.reset_index(), on=["set", "site_id"], how="left")
RM["n_replicated"] = RM.filter(regex="^verdict_").apply(lambda r: int((r == "replicated").sum()), axis=1)
RM["n_testable"] = RM.filter(regex="^verdict_").apply(lambda r: int((r != "not_testable").sum()), axis=1)
RM.to_csv(out / "replication_matrix.tsv", sep="\t", index=False)
# set verdicts
rows = []
for (s, t), d in V.groupby(["set", "test"]):
    te = d[d.status == "tested"]; n = len(te)
    rec = {"set": s, "test": t, "candidates": len(d), "testable": n, "frac_testable": round(n / len(d), 3)}
    if n:
        ss = int(te.get("same_sign", pd.Series(dtype=bool)).fillna(False).sum()) if "same_sign" in te else np.nan
        rep = int((te.verdict == "replicated").sum()); notrep = int((te.verdict == "not_replicated").sum()); inc = int((te.verdict == "inconclusive_power").sum())
        rec.update({"same_sign": ss, "sign_agreement": round(ss / n, 3) if n and not np.isnan(ss) else np.nan,
                    "binomial_p": stats.binomtest(int(ss), n, 0.5, alternative="greater").pvalue if n and not np.isnan(ss) else np.nan,
                    "replicated": rep, "not_replicated": notrep, "inconclusive_power": inc, "replication_rate": round(rep / n, 3)})
    rows.append(rec)
SV = pd.DataFrame(rows); SV.to_csv(out / "set_verdicts.tsv", sep="\t", index=False)
# hub evidence updated
hub = pd.read_csv(T / "hub_audit.tsv", sep="\t")
v4 = V[V.test == "V4_hub"].groupby("site_id").agg(v4_cohorts=("cancer", lambda x: ",".join(sorted(set(x)))), v4_testable=("status", lambda x: int((x == "tested").sum())),
                                                  v4_replicated=("verdict", lambda x: int((x == "replicated").sum())), v4_best_z=("val_effect", "max"), v4_best_degpct=("val_degree_pct", "max"))
HE = hub.merge(v4, left_on="site_id", right_index=True, how="left")
HE["validation_status"] = np.where(HE.v4_testable.fillna(0) == 0, "no validation cohort (cancer not covered)",
                                   np.where(HE.v4_replicated.fillna(0) > 0, "network properties replicated", "network properties not replicated"))
HE.to_csv(out / "hub_evidence_updated.tsv", sep="\t", index=False)


def g(s, t, col, default=np.nan):
    r = SV[(SV.set == s) & (SV.test == t)]
    return float(r[col].iloc[0]) if len(r) and col in r and pd.notna(r[col].iloc[0]) else default


dec = {"A1_discovery_edge_fdr05": 0,
       "A2_rep_R_c": g("R_c", "V5_rewiring", "replication_rate", 0.0), "A2_binom_R_c": g("R_c", "V5_rewiring", "binomial_p", 1.0),
       "A3_hub_network_replications": int(V[(V.test == "V4_hub") & (V.verdict == "replicated")].site_id.nunique()),
       "B1_sign_S_TN": g("S_TN", "V2_adjusted", "sign_agreement", 0.0), "B1_binom_S_TN": g("S_TN", "V2_adjusted", "binomial_p", 1.0), "B1_rep_S_TN": g("S_TN", "V2_adjusted", "replication_rate", 0.0),
       "B2_sign_S_TN_u": g("S_TN_u", "V2_unadjusted", "sign_agreement", 0.0), "B2_binom_S_TN_u": g("S_TN_u", "V2_unadjusted", "binomial_p", 1.0),
       "B3_named_site_multi_cohort": int((V[(V.test == "V2_adjusted") & (V.verdict == "replicated")].groupby("site_id").cancer.nunique() >= 2).sum()),
       "C1_replicated_any": int(V[(V.verdict == "replicated") & (V.set.isin(["S_TN", "C_cis", "C_cis_all", "H_robust", "control_adj", "control_unadj"]))].site_id.nunique()),
       "C2_replicated_functional": int(V[(V.verdict == "replicated") & (V.functional.fillna(False))].site_id.nunique()),
       "C3_cis_replications": int(V[(V.test.str.startswith("V3")) & (V.verdict == "replicated")].site_id.nunique()),
       "testable_fraction_overall": round(float((V.status == "tested").mean()), 3)}
json.dump(dec, open(out / "decision_inputs.json", "w"), indent=1)
pd.set_option("display.width", 250)
print(SV.to_string(index=False)); print(json.dumps(dec, indent=1))
