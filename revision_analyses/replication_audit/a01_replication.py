#!/usr/bin/env python3
"""Follow-up a01: validation of discovery candidates — legacy reproduction (L), primary procedure P (Amendment A;
conventional fixed-effect meta-analysis, cohort t test when one cohort is testable), P-value-combination sensitivity (F),
old-to-new audit,
cohort dependence (leave-one-validation-cohort-out), fixed vs random effects, levels of replication, same-cancer
replication, locus/gene summaries, technical-exclusion sensitivity. Spec: analysis_specification_2026-11-18.md."""
import json
import numpy as np, pandas as pd
from scipy import stats
import fu_lib as fu
from fu_lib import OUT, R49, R50, A, VC, REP, bh
log = {}
def say(k, v):
    log[k] = v; print(k, "=", v, flush=True)
PV = pd.read_csv(A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
W = pd.read_csv(A / "meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0)
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
C1 = pd.read_csv(R49 / "r01_C1_sites.tsv", sep="\t").site_id; C2 = pd.read_csv(R49 / "r01_C2_site_cancer.tsv", sep="\t")
PCT = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
MAP = pd.read_csv(R50 / "v03_mapping_ambiguity.tsv", sep="\t").set_index("site_id")
cand1 = pd.DataFrame({"direction": np.sign(W.loc[C1, fu.M0 + "__effect_re"].to_numpy())}, index=pd.Index(C1, name="site_id"))
TS = {m: {c: fu.table_stats(PV, m, c) for c in VC} for m in ("M0", "M1", "PD1")}

# ---------------------------------------------------------------- 1. legacy reproduction (identities, P, Q, class)
rep_rows = []
def compare(new, old, label):
    old = old.reindex(new.index); r = {"analysis": label, "rows": len(new)}
    r["class_identical"] = bool((new.val_class == old.val_class).all())
    for c in ("val_pooled_p1", "val_pooled_fdr1", "val_pooled_effect"):
        a, b = new[c].to_numpy(float), old[c].to_numpy(float)
        r[c + "_nan_pattern_identical"] = bool((np.isnan(a) == np.isnan(b)).all())
        k = ~np.isnan(a) & ~np.isnan(b); r[c + "_max_rel_diff"] = float(np.max(np.abs(a[k] - b[k]) / np.maximum(np.abs(b[k]), 1e-300))) if k.any() else 0.0
    r["replicated_new"] = int(new.replicated.sum()); r["replicated_old"] = int(old.val_class.isin(REP).sum()); rep_rows.append(r)
L1 = {}; F1 = {}; A1 = {}; A1c = {}
for m in ("M0", "M1", "PD1"):
    L1[m] = fu.replication_table(cand1, TS[m], "L"); F1[m] = fu.replication_table(cand1, TS[m], "F"); A1[m] = fu.replication_table(cand1, TS[m], "P")
    A1c[m] = fu.replication_table(cand1, TS[m], "P", df_col="df_conservative")
    compare(L1[m], pd.read_csv(R49 / f"r04_validation_C1_{m}.tsv.gz", sep="\t", index_col=0), f"C1 {m} legacy")
V2old = pd.read_csv(R49 / "r04_validation_C2.tsv.gz", sep="\t")
L2 = {}; F2 = {}; F2c = {}; A2 = {}
for c in VC:
    sub = C2[C2.cancer == c]; cd = pd.DataFrame({"direction": np.sign(sub.effect.to_numpy())}, index=pd.Index(sub.site_id, name="site_id"))
    for m in ("M0", "M1", "PD1"):
        L2[c, m] = fu.replication_table(cd, {c: TS[m][c]}, "L"); F2[c, m] = fu.replication_table(cd, {c: TS[m][c]}, "F")
        A2[c, m] = fu.replication_table(cd, {c: TS[m][c]}, "P")
        F2c[c, m] = fu.replication_table(cd, {c: TS[m][c]}, "P", df_col="df_conservative")
        assert (A2[c, m].val_class == F2[c, m].val_class).all()          # k = 1: P and F coincide by construction
        compare(L2[c, m], V2old[(V2old.cancer == c) & (V2old.model == m)].set_index("site_id"), f"C2 {c} {m} legacy")
REPRO = pd.DataFrame(rep_rows); REPRO.to_csv(OUT / "a01_legacy_reproduction.tsv", sep="\t", index=False); print(REPRO.to_string())
say("legacy_reproduced_all", bool(REPRO.class_identical.all() and (REPRO.val_pooled_p1_max_rel_diff < 1e-9).all() and (REPRO.val_pooled_fdr1_max_rel_diff < 1e-9).all()))

# ---------------------------------------------------------------- 2. old-to-new audit (legacy L -> primary P; F = sensitivity)
def counts(V):
    t = V[V.val_cohorts_testable > 0]; vc = V.val_class.value_counts()
    return {"candidates": len(V), "testable": len(t), "not_testable": int((V.val_cohorts_testable == 0).sum()), "replicated": int(V.replicated.sum()),
            "strong_ge2_nominal": int(vc.get("strong", 0)), "fdr_only": int(vc.get("fdr", 0)), "nominal": int(vc.get("nominal", 0)),
            "direction": int(vc.get("direction", 0)), "opposite": int(vc.get("opposite", 0)), "same_direction_pooled": int(t.val_same_direction.sum())}
o2n = []
def o2n_row(label, Lv, Fv, extra=None, sel=None, Sv=None, Cv=None):
    """Lv legacy, Fv primary P, Sv sensitivity F (P-value combination), Cv conservative-df P."""
    pick = lambda X: X if (X is None or sel is None) else X[sel.reindex(X.index).to_numpy()]
    Lv, Fv, Sv, Cv = pick(Lv), pick(Fv), pick(Sv), pick(Cv)
    a, b = counts(Lv), counts(Fv); r = {"analysis": label}
    for k in a: r[f"legacy_{k}"] = a[k]; r[f"primary_{k}"] = b[k]
    r["replicated_both"] = int((Lv.replicated & Fv.replicated).sum()); r["lost_under_primary"] = int((Lv.replicated & ~Fv.replicated).sum())
    r["gained_under_primary"] = int((~Lv.replicated & Fv.replicated).sum())
    if Sv is not None: r["sensitivity_F_replicated"] = int(Sv.replicated.sum())
    if Cv is not None: r["sensitivity_conservative_df_replicated"] = int(Cv.replicated.sum())
    if extra: r.update(extra)
    o2n.append(r)
for m in ("M0", "M1", "PD1"):
    o2n_row(f"C1 pan-cancer candidates, {m}", L1[m], A1[m], Sv=F1[m], Cv=A1c[m] if m == "M1" else None)
    inc = cand1.direction > 0
    o2n_row(f"C1 increases, {m}", L1[m], A1[m], sel=inc, Sv=F1[m]); o2n_row(f"C1 decreases, {m}", L1[m], A1[m], sel=~inc, Sv=F1[m])
for c in VC:
    for m in ("M0", "M1", "PD1"):
        d = A2[c, m].direction; cv = F2c[c, m] if m == "M1" else None
        o2n_row(f"C2 {c} all, {m}", L2[c, m], A2[c, m], Cv=cv); o2n_row(f"C2 {c} increases, {m}", L2[c, m], A2[c, m], sel=d > 0, Cv=cv)
        o2n_row(f"C2 {c} decreases, {m}", L2[c, m], A2[c, m], sel=d < 0, Cv=cv)
O2N = pd.DataFrame(o2n); O2N.to_csv(OUT / "a01_old_to_new_replication.tsv", sep="\t", index=False)
print(O2N[["analysis", "legacy_testable", "legacy_replicated", "primary_replicated", "lost_under_primary", "gained_under_primary", "primary_strong_ge2_nominal", "primary_same_direction_pooled"]].to_string())
# sensitivity analyses of the pooled test (C1, M0): P-value combination with 1/SE or sqrt(n) weights
Fs = fu.replication_table(cand1, TS["M0"], "F", weights="sqrtn")
say("C1_M0_primary_P_replicated", int(A1["M0"].replicated.sum())); say("C1_M0_sensF_invvar_replicated", int(F1["M0"].replicated.sum()))
say("C1_M0_sensF_sqrtn_replicated", int(Fs.replicated.sum()))
say("C1_M0_primary_and_sensF_invvar", int((A1["M0"].replicated & F1["M0"].replicated).sum())); say("C1_M0_primary_and_sensF_sqrtn", int((A1["M0"].replicated & Fs.replicated).sum()))
V = A1["M0"].copy(); Lg = L1["M0"]
V["sensF_invvar_fdr"] = F1["M0"].val_pooled_fdr1; V["sensF_sqrtn_fdr"] = Fs.val_pooled_fdr1; V["legacy_fdr"] = Lg.val_pooled_fdr1; V["legacy_class"] = Lg.val_class
V.to_csv(OUT / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", compression="gzip")
for m in ("M1", "PD1"): A1[m].assign(legacy_class=L1[m].val_class, sensF_class=F1[m].val_class).to_csv(OUT / f"a01_validation_C1_{m}_primary.tsv.gz", sep="\t", compression="gzip")
pd.concat([A2[c, m].assign(cancer=c, model=m, legacy_class=L2[c, m].val_class, legacy_fdr=L2[c, m].val_pooled_fdr1, legacy_p=L2[c, m].val_pooled_p1).reset_index()
           for c in VC for m in ("M0", "M1", "PD1")]).to_csv(OUT / "a01_validation_C2_primary.tsv.gz", sep="\t", index=False, compression="gzip")

# ---------------------------------------------------------------- 3. levels of replication, overlaps (C1, M0)
t = V[V.val_cohorts_testable > 0]
P1 = pd.DataFrame({c: t[f"val_{c}_p1"] for c in VC}); EF = pd.DataFrame({c: t[f"val_{c}_effect"] for c in VC}); SE = pd.DataFrame({c: t[f"val_{c}_se"] for c in VC})
same = np.sign(EF).eq(t.direction, axis=0) & EF.notna()
CQ = P1.apply(lambda p: pd.Series(bh(p.to_numpy()), index=p.index)); cohF = (CQ < 0.05) & same; cohN = (P1 < 0.05) & same
lev = []
for c in VC:
    lev.append({"cohort": c, "pairs_in_cohort": int(pd.read_csv(R49 / "r03_pairs_validation.tsv", sep="\t").cancer.eq(c).sum()), "C1_testable": int(P1[c].notna().sum()),
                "same_direction": int(same[c].sum()), "nominal_same_direction": int(cohN[c].sum()), "cohort_fdr05_same_direction": int(cohF[c].sum()),
                "median_pairs_measurable": float(t[f"val_{c}_n"].median()),
                "only_cohort_with_fdr_support": int((cohF[c] & (cohF.sum(1) == 1)).sum())})
LEV = pd.DataFrame(lev); LEV.to_csv(OUT / "a01_C1_cohort_specific.tsv", sep="\t", index=False); print(LEV.to_string())
nF = cohF.sum(1); nN = cohN.sum(1)
re, se_re, t2, I2, fe, se_fe, kk = fu.dl_pool(EF.to_numpy(), SE.to_numpy())
d0 = t.direction.to_numpy()
p_re_legacy = stats.norm.sf(d0 * re / se_re); q_re_legacy = bh(p_re_legacy)
p_re_F = np.where(kk == 1, t.val_pooled_p1.to_numpy(), p_re_legacy); q_re_F = bh(p_re_F)     # k = 1: cohort t test (as in P)
p_fe_legacy = Lg.loc[t.index, "val_pooled_p1"].to_numpy()
RE = pd.DataFrame({"k": kk, "direction": d0, "fe_effect": fe, "fe_se": se_fe, "re_effect": re, "re_se": se_re, "tau2": t2, "I2": I2,
                   "fe_q_legacy": Lg.loc[t.index, "val_pooled_fdr1"].to_numpy(), "fe_q_primary": t.val_pooled_fdr1.to_numpy(),
                   "fe_q_sensF": F1["M0"].loc[t.index, "val_pooled_fdr1"].to_numpy(),
                   "re_q_legacy": q_re_legacy, "re_q_primary_k1_t": q_re_F, "n_cohorts_nominal": nN.to_numpy(), "n_cohorts_fdr": nF.to_numpy()}, index=t.index)
RE.to_csv(OUT / "a01_C1_fixed_vs_random.tsv.gz", sep="\t", compression="gzip")
say("C1_legacy_FE_replicated", int((RE.fe_q_legacy < 0.05).sum())); say("C1_primary_FE_replicated", int((RE.fe_q_primary < 0.05).sum()))
say("C1_legacy_RE_replicated", int((RE.re_q_legacy < 0.05).sum())); say("C1_primary_RE_replicated", int((RE.re_q_primary_k1_t < 0.05).sum()))
fr = []
for kv in sorted(RE.k.unique()):
    s = RE[RE.k == kv]
    fr.append({"cohorts_testable": int(kv), "sites": len(s), "FE_legacy": int((s.fe_q_legacy < 0.05).sum()), "FE_primary": int((s.fe_q_primary < 0.05).sum()),
               "RE_legacy": int((s.re_q_legacy < 0.05).sum()), "RE_primary": int((s.re_q_primary_k1_t < 0.05).sum()), "FE_and_RE_primary": int(((s.fe_q_primary < 0.05) & (s.re_q_primary_k1_t < 0.05)).sum()),
                "median_I2": float(s.I2.median()), "I2_ge_50": int((s.I2 >= 50).sum()), "median_FE_effect_dirsigned": float((s.fe_effect * s.direction).median()),
               "median_RE_effect_dirsigned": float((s.re_effect * s.direction).median()), "nominal_ge2": int((s.n_cohorts_nominal >= 2).sum()), "cohortFDR_ge2": int((s.n_cohorts_fdr >= 2).sum())})
FR = pd.DataFrame(fr); FR.to_csv(OUT / "a01_C1_fixed_vs_random_by_k.tsv", sep="\t", index=False); print(FR.to_string())
repF = RE.fe_q_primary < 0.05; repL = RE.fe_q_legacy < 0.05
ov = {"C1": len(V), "testable": len(t), "not_testable": len(V) - len(t), "testable_in_ge2_cohorts": int((RE.k >= 2).sum()),
      "legacy": {"pooled_FE_replicated": int(repL.sum()), "of_which_ge2_cohorts_nominal": int((repL & (RE.n_cohorts_nominal >= 2)).sum()),
                 "of_which_ge2_cohorts_cohortFDR": int((repL & (RE.n_cohorts_fdr >= 2)).sum()), "RE_replicated": int((RE.re_q_legacy < 0.05).sum()),
                 "RE_and_FE": int((repL & (RE.re_q_legacy < 0.05)).sum())},
      "primary": {"pooled_FE_replicated": int(repF.sum()), "of_which_ge2_cohorts_nominal": int((repF & (RE.n_cohorts_nominal >= 2)).sum()),
                 "of_which_ge2_cohorts_cohortFDR": int((repF & (RE.n_cohorts_fdr >= 2)).sum()), "RE_replicated": int((RE.re_q_primary_k1_t < 0.05).sum()),
                 "RE_and_FE": int((repF & (RE.re_q_primary_k1_t < 0.05)).sum()),
                 "replicated_testable_in_1_cohort_only": int((repF & (RE.k == 1)).sum()),
                 "replicated_with_any_cohortFDR": int((repF & (RE.n_cohorts_fdr >= 1)).sum()),
                 "replicated_cohortFDR_only_in_HNSC": int((repF & cohF["HNSC"] & (RE.n_cohorts_fdr == 1)).sum()),
                 "replicated_no_single_cohort_FDR": int((repF & (RE.n_cohorts_fdr == 0)).sum()),
                 "replicated_cohortFDR_in_nonHNSC_cohort": int((repF & cohF.drop(columns="HNSC").any(axis=1)).sum())},
      "sites_cohortFDR_ge1_any": int((RE.n_cohorts_fdr >= 1).sum()), "sites_cohortFDR_ge2_any": int((RE.n_cohorts_fdr >= 2).sum()),
      "cohort_pairs_with_both_FDR": {f"{a}+{b}": int((cohF[a] & cohF[b]).sum()) for i, a in enumerate(VC) for b in VC[i + 1:]}}
say("C1_levels_overlap", ov)
# C1-universe LUAD cohort count vs C2 LUAD decreases: identity check (same count 199, different sites?)
luadC1 = set(cohF.index[cohF["LUAD"]]); c2dec = A2["LUAD", "M0"]; c2dec = c2dec[(c2dec.direction < 0)]
say("identity_C1_LUADcohort_fdr_sites", len(luadC1)); say("identity_C2_LUAD_decrease_replicated_legacy", int(L2["LUAD", "M0"].loc[c2dec.index].replicated.sum()))
say("identity_overlap_C1LUADcohort_vs_C2LUADdecrease_sites", len(luadC1 & set(c2dec.index)))
say("identity_C1_LUADcohort_fdr_direction", {"increase": int((t.loc[list(luadC1), "direction"] > 0).sum()), "decrease": int((t.loc[list(luadC1), "direction"] < 0).sum())})

# ---------------------------------------------------------------- 4. leave-one-validation-cohort-out (C1, M0)
loco = []; LOCO_SITE = pd.DataFrame(index=V.index)
def loco_row(label, sub, excl):
    Vx = fu.replication_table(cand1, {c: TS["M0"][c] for c in sub}, "P"); Lx = fu.replication_table(cand1, {c: TS["M0"][c] for c in sub}, "L")
    Sx = fu.replication_table(cand1, {c: TS["M0"][c] for c in sub}, "F")
    tx = Vx[Vx.val_cohorts_testable > 0]; base = V.replicated
    E_ = np.column_stack([tx[f"val_{c}_effect"] for c in sub]); S_ = np.column_stack([tx[f"val_{c}_se"] for c in sub])
    re_, sre_, _, I2_, fe_, sfe_, k_ = fu.dl_pool(E_, S_); d_ = tx.direction.to_numpy()
    pre = np.where(k_ == 1, tx.val_pooled_p1.to_numpy(), stats.norm.sf(d_ * re_ / sre_)); qre = bh(pre)
    lost = base & ~Vx.replicated
    r = {"analysis": label, "cohorts_used": "+".join(sub), "excluded": excl, "candidates": len(Vx), "testable": len(tx), "untestable": len(Vx) - len(tx),
         "same_direction": int(tx.val_same_direction.sum()), "frac_same_direction": float(tx.val_same_direction.mean()),
         "replicated_FE_primary": int(Vx.replicated.sum()), "replicated_FE_legacy": int(Lx.replicated.sum()), "replicated_sensF": int(Sx.replicated.sum()), "replicated_RE_primary": int((qre < 0.05).sum()),
         "rate_FE_primary": float(Vx.replicated.sum() / len(tx)), "nominal_p05": int((tx.val_pooled_p1 < 0.05).sum()),
         "replicated_increases": int((Vx.replicated & (Vx.direction > 0)).sum()), "testable_increases": int((tx.direction > 0).sum()),
         "replicated_decreases": int((Vx.replicated & (Vx.direction < 0)).sum()), "testable_decreases": int((tx.direction < 0).sum()),
         "median_dirsigned_FE_effect_logit": float((tx.val_pooled_effect * tx.direction).median()),
         "iqr_dirsigned_FE_effect_logit": "%.3f to %.3f" % tuple(np.percentile(tx.val_pooled_effect * tx.direction, [25, 75])),
         "median_pooled_se": float(tx.val_pooled_se.median()), "median_pairs_total": float(tx.val_pairs_total.median()),
         "baseline_replicated_lost": int(lost.sum()), "lost_now_untestable": int((lost & (Vx.val_cohorts_testable == 0)).sum()),
         "lost_testable_same_direction": int((lost & (Vx.val_cohorts_testable > 0) & Vx.val_same_direction).sum()),
         "lost_testable_opposite_direction": int((lost & (Vx.val_cohorts_testable > 0) & ~Vx.val_same_direction).sum()),
         "gained_vs_baseline": int((~base & Vx.replicated).sum())}
    # effect concordance with the excluded cohort on sites testable in both (direction-signed)
    loco.append(r); LOCO_SITE[f"{label}__class"] = Vx.val_class; LOCO_SITE[f"{label}__effect"] = Vx.val_pooled_effect; LOCO_SITE[f"{label}__fdr"] = Vx.val_pooled_fdr1
    return Vx
loco_row("all four cohorts", VC, "none")
VX = {c: loco_row(f"without {c}", [x for x in VC if x != c], c) for c in VC}
for c in VC: loco_row(f"{c} only", [c], "all others")
LOCO = pd.DataFrame(loco); LOCO.to_csv(OUT / "a01_C1_leave_one_cohort_out.tsv", sep="\t", index=False); print(LOCO.T.to_string())
LOCO_SITE.to_csv(OUT / "a01_C1_leave_one_cohort_out_sites.tsv.gz", sep="\t", compression="gzip")
# effect agreement between HNSC and the pooled non-HNSC estimate on sites testable in both
vx = VX["HNSC"]; both = (vx.val_cohorts_testable > 0) & V.val_HNSC_effect.notna()
a_ = (V.val_HNSC_effect * V.direction)[both]; b_ = (vx.val_pooled_effect * vx.direction)[both]
say("HNSC_vs_nonHNSC_sites_testable_in_both", int(both.sum())); say("HNSC_vs_nonHNSC_spearman_dirsigned", round(float(stats.spearmanr(a_, b_)[0]), 3))
say("HNSC_vs_nonHNSC_median_dirsigned_effect", [round(float(a_.median()), 3), round(float(b_.median()), 3)])
say("HNSC_vs_nonHNSC_same_direction_frac", [round(float((a_ > 0).mean()), 3), round(float((b_ > 0).mean()), 3)])
rr = V.replicated[both]
say("HNSC_vs_nonHNSC_among_baseline_replicated", {"n": int(rr.sum()), "nonHNSC_same_direction": int((b_[rr] > 0).sum()), "nonHNSC_replicated": int(vx.replicated[both][rr].sum()),
     "nonHNSC_nominal": int((vx.val_pooled_p1[both][rr] < 0.05).sum()), "median_effect_HNSC": round(float(a_[rr].median()), 3), "median_effect_nonHNSC": round(float(b_[rr].median()), 3)})

# ---------------------------------------------------------------- 5. independent same-cancer validation (S_c)
sc = []; SCT = []
for c in VC:
    S = PCT[(PCT.cancer == c) & (PCT.fdr_within_cancer < 0.05)].set_index("site_id")
    cd = pd.DataFrame({"direction": np.sign(S.effect)}); cd["in_C1"] = cd.index.isin(set(C1))
    for m in ("M0",):
        Vc = fu.replication_table(cd, {c: TS[m][c]}, "P"); Lc = fu.replication_table(cd, {c: TS[m][c]}, "L")
        Vc["cancer"] = c; Vc["in_C1"] = cd.in_C1; Vc["disc_effect"] = S.effect; Vc["disc_p"] = S.p; Vc["legacy_class"] = Lc.val_class; SCT.append(Vc.reset_index())
        for lab, sel in (("all", slice(None)), ("increase", cd.direction > 0), ("decrease", cd.direction < 0), ("C1 members", cd.in_C1), ("cancer-level only (C2)", ~cd.in_C1),
                         ("C2 increase", ~cd.in_C1 & (cd.direction > 0)), ("C2 decrease", ~cd.in_C1 & (cd.direction < 0))):
            v = Vc.loc[sel] if not isinstance(sel, slice) else Vc; l = Lc.loc[sel] if not isinstance(sel, slice) else Lc; tv = v[v.val_cohorts_testable > 0]
            sc.append({"cancer": c, "subset": lab, "discovery_sig_sites": len(v), "testable": len(tv), "untestable": len(v) - len(tv), "same_direction": int(tv.val_same_direction.sum()),
                       "nominal": int((tv.val_pooled_p1 < 0.05).sum()), "replicated_primary": int(v.replicated.sum()), "replicated_legacy": int(l.replicated.sum()),
                       "rate_primary": float(v.replicated.sum() / len(tv)) if len(tv) else np.nan,
                       "median_val_effect_dirsigned": float((tv.val_pooled_effect * tv.direction).median()) if len(tv) else np.nan,
                       "median_disc_effect_abs": float(S.effect.reindex(tv.index).abs().median()) if len(tv) else np.nan, "validation_pairs": int(LEV.set_index("cohort").pairs_in_cohort[c])})
SC = pd.DataFrame(sc); SC.to_csv(OUT / "a01_same_cancer_replication.tsv", sep="\t", index=False); print(SC.to_string())
SCT = pd.concat(SCT); SCT.to_csv(OUT / "a01_same_cancer_replication_sites.tsv.gz", sep="\t", index=False, compression="gzip")
# C1 sites: same-cancer replication in any cancer vs pooled only
sct1 = SCT[SCT.in_C1]; g = sct1.groupby("site_id")
c1sc = pd.DataFrame({"n_cancers_disc_sig": g.size(), "n_same_cancer_testable": g.apply(lambda x: int((x.val_cohorts_testable > 0).sum())),
                     "n_same_cancer_replicated": g.replicated.sum(), "cancers_replicated": g.apply(lambda x: ",".join(x.cancer[x.replicated]))})
c1sc.to_csv(OUT / "a01_C1_same_cancer_support.tsv.gz", sep="\t", compression="gzip")
x = c1sc.reindex(V.index).fillna({"n_cancers_disc_sig": 0, "n_same_cancer_testable": 0, "n_same_cancer_replicated": 0})
say("C1_same_cancer", {"C1_sites_disc_sig_in_ge1_validation_cancer": int((x.n_cancers_disc_sig >= 1).sum()), "of_which_same_cancer_testable": int((x.n_same_cancer_testable >= 1).sum()),
     "same_cancer_replicated_ge1": int((x.n_same_cancer_replicated >= 1).sum()), "same_cancer_replicated_ge2": int((x.n_same_cancer_replicated >= 2).sum()),
     "pooled_replicated_and_same_cancer_replicated": int((V.replicated & (x.n_same_cancer_replicated >= 1)).sum()),
     "pooled_replicated_without_same_cancer_replication": int((V.replicated & (x.n_same_cancer_replicated == 0)).sum()),
     "same_cancer_replicated_by_cancer": sct1[sct1.replicated].groupby("cancer").size().to_dict(),
     "same_cancer_replicated_only_HNSC": int(((x.n_same_cancer_replicated >= 1) & (x.cancers_replicated == "HNSC")).sum()),
     "same_cancer_replicated_in_nonHNSC": int(x.cancers_replicated.fillna("").str.contains("KIRC|LIHC|LUAD").sum())})

# ---------------------------------------------------------------- 6. locus- and gene-level summaries
def locus_summary(df, Vt, pcol, ecol, label, rows):
    df = df.copy(); df["locus"] = fu.locus_ids(df); df["testable"] = Vt.val_cohorts_testable.reindex(df.index).to_numpy() > 0
    df["replicated"] = Vt.replicated.reindex(df.index).to_numpy(); df["same_dir"] = Vt.val_same_direction.reindex(df.index).to_numpy()
    for grp, gl in (("locus", "locus (1 kb)"), ("gene_name", "gene")):
        d = df[df[grp].notna()]
        lead = fu.lead_sites(d, grp, pcol, ecol); lt_ = fu.lead_sites(d[d.testable], grp, pcol, ecol)
        anyrep = d[d.testable].groupby(grp).replicated.any()
        rows.append({"set": label, "unit": gl, "sites": len(d), "units": int(d[grp].nunique()), "units_with_gt1_site": int((d.groupby(grp).size() > 1).sum()),
                     "max_sites_per_unit": int(d.groupby(grp).size().max()),
                     "strict_lead_testable": int(d.loc[lead, "testable"].sum()), "strict_lead_replicated": int(d.loc[lead, "replicated"].sum()),
                     "units_with_testable_site": int(d[d.testable][grp].nunique()), "lead_among_testable_replicated": int(d.loc[lt_, "replicated"].sum()),
                     "lead_among_testable_same_direction": int(d.loc[lt_, "same_dir"].sum()), "units_any_site_replicated": int(anyrep.sum()),
                     "site_level_testable": int(d.testable.sum()), "site_level_replicated": int(d.replicated.sum())})
    return df
rows = []
c1d = T.loc[C1, ["chrom", "pos", "gene_name", "M0_p", "M0_effect"]]
locus_summary(c1d, V, "M0_p", "M0_effect", "C1 pan-cancer candidates (pooled validation)", rows)
locus_summary(c1d[c1d.M0_effect > 0], V, "M0_p", "M0_effect", "C1 increases", rows); locus_summary(c1d[c1d.M0_effect < 0], V, "M0_p", "M0_effect", "C1 decreases", rows)
locus_summary(c1d, VX["HNSC"], "M0_p", "M0_effect", "C1 pan-cancer candidates, validation without HNSC", rows)
for c in VC:
    d2 = T2[T2.cancer == c].set_index("site_id")[["chrom", "pos", "gene_name", "disc_p", "disc_effect"]]
    for lab, sel in (("increases", d2.disc_effect > 0), ("decreases", d2.disc_effect < 0)):
        if sel.sum(): locus_summary(d2[sel], A2[c, "M0"], "disc_p", "disc_effect", f"C2 {c} {lab} (same-cancer validation)", rows)
LOC = pd.DataFrame(rows); LOC.to_csv(OUT / "a01_locus_gene_summary.tsv", sep="\t", index=False); print(LOC.to_string())

# ---------------------------------------------------------------- 7. technical-exclusion sensitivity
amb1 = MAP.mapping_ambiguous.reindex(V.index).fillna(False).astype(bool); tc1 = T.technical_concern.reindex(V.index).fillna(False).astype(bool)
luadM0 = A2["LUAD", "M0"]; t2l = T2[T2.cancer == "LUAD"].set_index("site_id")
amb2 = MAP.mapping_ambiguous.reindex(luadM0.index).fillna(False).astype(bool); tc2 = t2l.technical_concern.reindex(luadM0.index).fillna(False).astype(bool)
say("flags_C1", {"mapping_ambiguous": int(amb1.sum()), "technical_concern": int(tc1.sum()), "both": int((amb1 & tc1).sum()), "union": int((amb1 | tc1).sum()),
                 "genotype_suspect": int(T.flag_snp_genotype_suspect.reindex(V.index).sum()), "measurement_coupled": int(T.flag_measurement_coupled_change.reindex(V.index).sum())})
dec = luadM0.direction < 0
say("flags_LUAD_decreases", {"sites": int(dec.sum()), "mapping_ambiguous": int((amb2 & dec).sum()), "technical_concern": int((tc2 & dec).sum()), "both": int((amb2 & tc2 & dec).sum()),
     "union": int(((amb2 | tc2) & dec).sum()), "genotype_suspect": int(t2l.flag_snp_genotype_suspect.reindex(luadM0.index)[dec].sum()),
     "measurement_coupled": int(t2l.flag_measurement_coupled_change.reindex(luadM0.index)[dec].sum())})
SA = T.shortlist.reindex(V.index).eq("A")
say("flags_ShortlistA", {"sites": int(SA.sum()), "mapping_ambiguous": int((amb1 & SA).sum()), "technical_concern": int((tc1 & SA).sum()),
                         "ambiguous_sites": {s: T.at[s, "gene_name"] for s in V.index[amb1 & SA]}})
tech = []
def tech_rows(label, cand, stats_by, Vfull, flags, subset=None):
    sub = pd.Series(True, index=cand.index) if subset is None else subset
    for nm, ex in flags.items():
        keep = ~ex
        inh = Vfull[keep & sub]; ti = inh[inh.val_cohorts_testable > 0]
        Vr = fu.replication_table(cand[keep], stats_by, "P"); rs = Vr[sub[keep]]; tr = rs[rs.val_cohorts_testable > 0]
        tech.append({"set": label, "exclusion": nm, "excluded_in_set": int((ex & sub).sum()), "excluded_testable": int((ex & sub & (Vfull.val_cohorts_testable > 0)).sum()),
                     "excluded_replicated_baseline": int((ex & sub & Vfull.replicated).sum()), "remaining": int((keep & sub).sum()), "testable": len(ti),
                     "replicated_inherited_fdr": int(inh.replicated.sum()), "rate_inherited": float(inh.replicated.sum() / len(ti)),
                     "replicated_recomputed_fdr": int(rs.replicated.sum()), "rate_recomputed": float(rs.replicated.sum() / len(tr)),
                     "family_size_recomputed": int((Vr.val_cohorts_testable > 0).sum()), "same_direction": int(ti.val_same_direction.sum()),
                     "median_dirsigned_effect": float((ti.val_pooled_effect * ti.direction).median())})
fl1 = {"none (baseline)": pd.Series(False, index=V.index), "mapping-ambiguous": amb1, "technical concern (genotype-suspect or measurement-coupled)": tc1, "union": amb1 | tc1}
tech_rows("C1 pan-cancer candidates", cand1, TS["M0"], V, fl1)
tech_rows("C1 increases", cand1, TS["M0"], V, fl1, cand1.direction > 0)
tech_rows("C1, validation without HNSC", cand1, {c: TS["M0"][c] for c in VC if c != "HNSC"}, VX["HNSC"], fl1)
cl = pd.DataFrame({"direction": luadM0.direction})
fl2 = {"none (baseline)": pd.Series(False, index=cl.index), "mapping-ambiguous": amb2, "technical concern (genotype-suspect or measurement-coupled)": tc2, "union": amb2 | tc2}
tech_rows("LUAD cancer-level decreases", cl, {"LUAD": TS["M0"]["LUAD"]}, luadM0, fl2, dec)
tech_rows("LUAD cancer-level increases", cl, {"LUAD": TS["M0"]["LUAD"]}, luadM0, fl2, ~dec)
TECH = pd.DataFrame(tech); TECH.to_csv(OUT / "a01_technical_exclusion_sensitivity.tsv", sep="\t", index=False); print(TECH.to_string())
# Shortlists under the primary procedure P (rule unchanged; replication class recomputed)
subst = T["substantial_dfrac_ge_0.05"].reindex(V.index).astype(bool)
newA = V.replicated & ~tc1 & subst; oldA = SA
say("ShortlistA", {"legacy": int(oldA.sum()), "primary": int(newA.sum()), "dropped": int((oldA & ~newA).sum()), "added": int((newA & ~oldA).sum()),
                   "dropped_sites": {s: T.at[s, "gene_name"] for s in V.index[oldA & ~newA]}, "primary_increases": int((newA & (V.direction > 0)).sum()),
                   "primary_genes": int(T.loc[V.index[newA], "gene_name"].nunique()), "primary_mapping_ambiguous": int((newA & amb1).sum())})
V["shortlist_A_primary"] = newA; V["shortlist_A_legacy"] = oldA; V["mapping_ambiguous"] = amb1; V["technical_concern"] = tc1
V.to_csv(OUT / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", compression="gzip")
scn = []
for c in VC:
    v = A2[c, "M0"]; l = L2[c, "M0"]; t2c = T2[T2.cancer == c].set_index("site_id").reindex(v.index)
    ok = ~t2c.technical_concern.astype(bool) & (t2c.disc_dfrac.abs() >= 0.05)
    scn.append({"cancer": c, "legacy_shortlist_C": int((l.replicated & ok).sum()), "legacy_recorded": int(t2c.shortlist_C.astype(bool).sum()), "primary_shortlist_C": int((v.replicated & ok).sum()),
                "primary_increases": int((v.replicated & ok & (v.direction > 0)).sum()), "primary_decreases": int((v.replicated & ok & (v.direction < 0)).sum())})
SCN = pd.DataFrame(scn); SCN.to_csv(OUT / "a01_shortlist_C_old_new.tsv", sep="\t", index=False); print(SCN.to_string())
json.dump(log, open(OUT / "a01_log.json", "w"), indent=1, default=str)
