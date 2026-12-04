#!/usr/bin/env python3
"""y05: matched set-level binding and perturbation contrasts, integration, robustness (spec §7).
D = p_cand - p_bg,w (background re-weighted to the candidate stratum distribution); gene-clustered multinomial
bootstrap (B=2000, seed 20261120; clusters resampled separately within candidates and background); two-sided bootstrap
P; stratified CMH OR (descriptive; ignores clustering). Families F1-F4, secondary (BH), sensitivity (nominal).
Outputs: y05_set_level.tsv, y05_concentration.tsv, y05_summary.json."""
import json
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.contingency_tables import StratifiedTable
from ylib import OUT, SEED

B = 2000
U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(OUT / "y00_universe_L.tsv.gz", sep="\t", index_col=0)
BD = pd.read_csv(OUT / "y04_binding_per_site.tsv.gz", sep="\t", index_col=0)
A = pd.read_csv(OUT / "y03_a549_stranded_site_stats.tsv.gz", sep="\t", index_col=0)
AA = pd.read_csv(OUT / "y03_a549_agnostic_site_stats.tsv.gz", sep="\t", index_col=0)
H = pd.read_csv(OUT / "y03_hek_agnostic_site_stats.tsv.gz", sep="\t", index_col=0)

def prep(T):
    T = T.join(BD.drop(columns=["chrom", "pos", "strand"], errors="ignore"))
    T["repeat3"] = T.repeat_class.fillna("nonrepetitive")
    T["region4"] = T.region.map({"UTR3": "UTR3", "intron": "intron", "CDS": "exonic_other", "UTR5": "exonic_other", "exon_nc": "exonic_other"}).fillna("other")
    T["pt_base_bin"] = pd.cut(T.pt_level_baseline, [-1, 0.05, 0.15, 0.30, 2], right=False, labels=False)
    T["pt_cov_t"] = pd.qcut(T.pt_median_cov.rank(method="first"), 3, labels=False)
    T["hek_detect"] = H.hek_wt_pooled_cov.reindex(T.index).fillna(0) >= 10
    T["glen_t"] = pd.qcut(T.host_gene_length.rank(method="first"), 3, labels=False)
    gid = T.gene_id.fillna("").astype(str)
    T["cluster"] = np.where(gid != "", gid, T.chrom + ":" + (T.pos // 10000).astype(str))
    for nm, P in (("a549", A), ("a549ag", AA), ("hek", H)):
        P = P.reindex(T.index)
        T[f"{nm}_dl"] = P.delta_logit.where(P.informative.fillna(False).astype(bool))
        T[f"{nm}_dl_b002"] = P.delta_logit.where(P.informative_b002.fillna(False).astype(bool))
        T[f"{nm}_resp"] = ((P.fdr_universe_informative < 0.10) & (P.delta_logit < 0)).astype(float).where(P.informative.fillna(False).astype(bool))
        T[f"{nm}_base_bin"] = pd.cut(P.baseline_pair, [0.05, 0.10, 0.20, 0.40, 2], right=False, labels=False)
        T[f"{nm}_cov_t"] = pd.qcut(P.meancov_pair.where(P.informative.fillna(False).astype(bool)).rank(method="first"), 3, labels=False)
        T[f"{nm}_base_bin002"] = pd.cut(P.baseline_pair, [0.02, 0.05, 0.10, 0.20, 0.40, 2], right=False, labels=False)
        T[f"{nm}_cov_t002"] = pd.qcut(P.meancov_pair.where(P.informative_b002.fillna(False).astype(bool)).rank(method="first"), 3, labels=False)
    return T

U = prep(U); L = prep(L)
# loci: chain sites within 1 kb on the same strand (per universe); lead = smallest discovery P (candidates) / random (background)
rng = np.random.default_rng(SEED)
def loci(T):
    lid = pd.Series(-1, index=T.index); k = 0
    for (c, s), g in T.sort_values("pos").groupby(["chrom", "strand"]):
        p = g.pos.to_numpy(); brk = np.r_[True, np.diff(p) > 1000]; ids = np.cumsum(brk) + k; k = ids.max()
        lid[g.index] = ids
    return lid
U["locus"] = loci(U); L["locus"] = loci(L)
U["rand"] = rng.random(len(U)); L["rand"] = rng.random(len(L))
U["disc_p_"] = U.disc_p; L["disc_p_"] = L.luad_p

def lead_mask(T, cand):
    t = T[cand].sort_values("disc_p_"); keep_c = set(t.drop_duplicates("locus").index)
    t2 = T[~cand].sort_values("rand"); keep_b = set(t2.drop_duplicates("locus").index)
    return T.index.isin(keep_c | keep_b)

def contrast(T, cand, bg, y, strata_cols, B=B, seed=SEED):
    y = T[y] if isinstance(y, str) else y
    ok = y.notna().to_numpy()
    for c in strata_cols: ok &= T[c].notna().to_numpy()
    c_m = cand & ok; b_m = bg & ok & ~cand
    st = T[strata_cols].astype(str).agg("|".join, axis=1) if strata_cols else pd.Series("all", index=T.index)
    sc = st[c_m]; sb = st[b_m]
    shared = sorted(set(sc) & set(sb))
    dropped = int((~sc.isin(shared)).sum())
    c_m = c_m & st.isin(shared).to_numpy(); b_m = b_m & st.isin(shared).to_numpy()
    nc, nb = int(c_m.sum()), int(b_m.sum())
    if nc == 0 or nb == 0: return {"n_cand": nc, "n_bg": nb, "dropped_cand": dropped}
    si = {s: i for i, s in enumerate(shared)}; yv = y.to_numpy(dtype=float)
    def agg(m):
        cl = T.cluster[m].to_numpy(); s_ = st[m].map(si).to_numpy(); v = yv[m]
        cu, ci = np.unique(cl, return_inverse=True)
        S_ = np.zeros((len(cu), len(shared))); N_ = np.zeros_like(S_)
        np.add.at(S_, (ci, s_), v); np.add.at(N_, (ci, s_), 1)
        return S_, N_
    Sc, Nc = agg(c_m); Sb, Nb = agg(b_m)
    def est(sc_, nc_, sb_, nb_):
        okk = (nc_ > 0) & (nb_ > 0); w = np.where(okk, nc_, 0); w = w / w.sum(-1, keepdims=True)
        pc = np.where(okk, sc_ / np.where(nc_ > 0, nc_, 1), 0); pb = np.where(okk, sb_ / np.where(nb_ > 0, nb_, 1), 0)
        return (w * pc).sum(-1), (w * pb).sum(-1)
    pc0, pb0 = est(Sc.sum(0), Nc.sum(0), Sb.sum(0), Nb.sum(0))
    g = np.random.default_rng(seed)
    wc = g.multinomial(Sc.shape[0], np.full(Sc.shape[0], 1 / Sc.shape[0]), size=B).astype(float)
    wb = g.multinomial(Sb.shape[0], np.full(Sb.shape[0], 1 / Sb.shape[0]), size=B).astype(float)
    pcb, pbb = est(wc @ Sc, wc @ Nc, wb @ Sb, wb @ Nb)
    Db = pcb - pbb; D = pc0 - pb0
    P = min(1.0, max(2 * min((Db <= 0).mean(), (Db >= 0).mean()), 1 / B))
    out = {"n_cand": nc, "n_bg": nb, "dropped_cand": dropped, "n_cand_clusters": int(Sc.shape[0]), "n_bg_clusters": int(Sb.shape[0]),
           "cand_value": float(yv[c_m].mean()), "bg_value_raw": float(yv[b_m].mean()), "bg_value_weighted": float(pb0),
           "D": float(D), "D_lo": float(np.quantile(Db, 0.025)), "D_hi": float(np.quantile(Db, 0.975)),
           "ratio": float(pc0 / pb0) if pb0 > 0 else np.nan, "P_boot": float(P)}
    vals = np.unique(yv[c_m | b_m])
    if set(vals) <= {0.0, 1.0}:
        out["n_cand_pos"] = int(yv[c_m].sum()); out["n_bg_pos"] = int(yv[b_m].sum())
        tabs = []
        for s in shared:
            mc = c_m & (st == s).to_numpy(); mb = b_m & (st == s).to_numpy()
            a, b_ = yv[mc].sum(), mc.sum() - yv[mc].sum(); c_, d_ = yv[mb].sum(), mb.sum() - yv[mb].sum()
            if (a + c_) > 0 and (b_ + d_) > 0: tabs.append(np.array([[a, b_], [c_, d_]]))
        if tabs:
            try:
                stt = StratifiedTable(tabs); out["cmh_or"] = float(stt.oddsratio_pooled); out["cmh_p"] = float(stt.test_null_odds(correction=True).pvalue)
            except Exception: pass
    return out

BIND_PRIMARY = {"clip_overlap": ("F1", "detect_u87_gene"), "iclip_le50": ("F2", "hek_detect"), "rip110_inside": ("F2", "hek_detect"), "rip150_inside": ("F2", "hek_detect")}
BIND_SENS = {"clip_le100": "detect_u87_gene", "clip_le1000": "detect_u87_gene", "clip_gene": "detect_u87_gene", "iclip_le10": "hek_detect", "iclip_le200": "hek_detect",
             "iclip_gene": "hek_detect", "rip110_inside_le10kb": "hek_detect", "rip150_inside_le10kb": "hek_detect", "rip110_gene": "hek_detect", "rip150_gene": "hek_detect",
             "iclipGFP_le50": "hek_detect", "iclipSMI_le50": "hek_detect"}
PT = ["repeat3", "region4", "pt_base_bin", "pt_cov_t"]
def pstrata(nm, b002=False): return [f"{nm}_base_bin002", f"{nm}_cov_t002", "repeat3", "region4"] if b002 else [f"{nm}_base_bin", f"{nm}_cov_t", "repeat3", "region4"]
def num(T, col): return T[col].astype(float) if T[col].dtype != float else T[col]

rows = []
def run(family, setname, bgname, T, cand, bg, endpoint, variant, strata, y=None):
    r = contrast(T, cand, bg, num(T, endpoint) if y is None else y, strata)
    rows.append({"family": family, "set": setname, "background": bgname, "endpoint": endpoint, "variant": variant, **r})
    return r

S1 = U.S1.to_numpy(); BU = U.B.to_numpy()
# ---- F1/F2 primary binding; F3 perturbation (S1 vs B_U) ----
for ep, (fam, det) in BIND_PRIMARY.items():
    run(fam, "S1", "B_U", U, S1, BU, ep, "primary", PT + [det])
for nm in ("hek", "a549"):
    run("F3", "S1", "B_U", U, S1, BU, f"{nm}_dl", "primary", pstrata(nm))
# ---- F4 integration: within informative S1, CLIP-overlap vs not (perturbation strata) ----
for nm in ("hek", "a549"):
    co = U.clip_overlap.astype("boolean")
    run("F4", "S1 CLIP-overlap", "S1 no CLIP overlap", U, S1 & co.fillna(False).to_numpy(), S1 & (co == False).fillna(False).to_numpy(), f"{nm}_dl", "primary", pstrata(nm))
# ---- secondary sets ----
sec = [("SA", "B_U", U, U.SA.to_numpy(), BU), ("S1n", "B_U", U, U.S1n.to_numpy(), BU), ("S1", "S1n", U, S1, U.S1n.to_numpy()),
       ("C1d_rep", "B_U", U, U.C1d_rep.to_numpy(), BU), ("L_inc_rep", "B_L", L, L.L_inc_rep.to_numpy(), L.B_L.to_numpy()),
       ("L_dec_rep", "B_L", L, L.L_dec_rep.to_numpy(), L.B_L.to_numpy())]
for sname, bname, T, c, b in sec:
    for ep, (fam, det) in BIND_PRIMARY.items():
        run("secondary", sname, bname, T, c, b, ep, "primary", PT + [det])
    for nm in ("hek", "a549"):
        run("secondary", sname, bname, T, c, b, f"{nm}_dl", "primary", pstrata(nm))
# ---- sensitivity (S1 vs B_U) ----
for ep, det in BIND_SENS.items():
    run("sensitivity", "S1", "B_U", U, S1, BU, ep, "threshold", PT + [det])
lead = lead_mask(U, U.S1)
techx = ~(U.technical_concern.fillna(False).astype(bool) | U.mapping_ambiguous.fillna(False).astype(bool)).to_numpy()
for ep, (fam, det) in BIND_PRIMARY.items():
    run("sensitivity", "S1", "B_U", U, S1, BU, ep, "no_detectability_strata", PT)
    run("sensitivity", "S1", "B_U", U, S1, BU, ep, "plus_gene_length_strata", PT + [det, "glen_t"])
    run("sensitivity", "S1", "B_U", U, S1 & lead, BU & lead, ep, "one_site_per_locus", PT + [det])
    run("sensitivity", "S1", "B_U", U, S1 & techx, BU, ep, "exclude_technical_flags", PT + [det])
    run("sensitivity", "S1", "B_U", U, S1 & (U.repeat3 == "Alu").to_numpy(), BU, ep, "Alu_only", PT + [det])
    run("sensitivity", "S1", "B_U", U, S1 & (U.repeat3 != "Alu").to_numpy(), BU, ep, "non_Alu_only", PT + [det])
for nm in ("hek", "a549"):
    run("sensitivity", "S1", "B_U", U, S1 & lead, BU & lead, f"{nm}_dl", "one_site_per_locus", pstrata(nm))
    run("sensitivity", "S1", "B_U", U, S1 & techx, BU, f"{nm}_dl", "exclude_technical_flags", pstrata(nm))
    run("sensitivity", "S1", "B_U", U, S1, BU, f"{nm}_dl_b002", "baseline_ge_0.02", pstrata(nm, True))
    run("sensitivity", "S1", "B_U", U, S1, BU, f"{nm}_resp", "responder_fraction_FDR0.10", pstrata(nm))
run("sensitivity", "S1", "B_U", U, S1, BU, "a549ag_dl", "a549_strand_agnostic", pstrata("a549ag"))
# cross-dataset concordance (descriptive): crosslink support in both CLIP (overlap) and iCLIP (<=50 nt)
both = (U.clip_overlap.astype("boolean") & U.iclip_le50.astype("boolean")).astype(float)
run("concordance", "S1", "B_U", U, S1, BU, "clip_overlap_AND_iclip_le50", "descriptive", PT + ["hek_detect", "detect_u87_gene"], y=both)
anyx = (U.clip_overlap.astype("boolean") | U.iclip_le50.astype("boolean")).astype(float)
run("concordance", "S1", "B_U", U, S1, BU, "clip_overlap_OR_iclip_le50", "descriptive", PT + ["hek_detect", "detect_u87_gene"], y=anyx)

R = pd.DataFrame(rows)
R["P_adj"] = np.nan; R["adj_method"] = ""
for fam, meth in (("F1", None), ("F2", "holm"), ("F3", "holm"), ("F4", "holm"), ("secondary", "fdr_bh")):
    m = (R.family == fam) & R.P_boot.notna()
    if meth is None: R.loc[m, "P_adj"] = R.loc[m, "P_boot"]; R.loc[m, "adj_method"] = "none (single primary test)"
    else: R.loc[m, "P_adj"] = multipletests(R.loc[m, "P_boot"], method=meth)[1]; R.loc[m, "adj_method"] = meth
R.loc[R.family.isin(["sensitivity", "concordance"]), "adj_method"] = "nominal (descriptive)"
R.to_csv(OUT / "y05_set_level.tsv", sep="\t", index=False)

# ---- gene concentration and leave-top-gene-out for the primary endpoints ----
conc = []
for ep, (fam, det) in list(BIND_PRIMARY.items()):
    y = num(U, ep); pos = U[S1 & (y == 1).to_numpy()]
    if len(pos) == 0: continue
    by = pos.groupby("gene_name").size().sort_values(ascending=False)
    top = by.index[0]
    r = contrast(U, S1 & (U.gene_name != top).to_numpy(), BU & (U.gene_name != top).to_numpy(), y, PT + [det])
    full = R[(R.family == fam) & (R.endpoint == ep) & (R.set == "S1") & (R.background == "B_U")].iloc[0]
    conc.append({"endpoint": ep, "S1_positive_sites": int(len(pos)), "S1_positive_genes": int(by.size), "top_gene": top, "top_gene_sites": int(by.iloc[0]),
                 "share_top5_genes": float(by.iloc[:5].sum() / len(pos)), "share_top10_genes": float(by.iloc[:10].sum() / len(pos)),
                 "D_full": float(full.D), "D_leave_top_gene_out": r.get("D", np.nan), "D_ltgo_lo": r.get("D_lo", np.nan), "D_ltgo_hi": r.get("D_hi", np.nan),
                 "retained_fraction": r.get("D", np.nan) / full.D if full.D else np.nan})
spg_c = U[S1].groupby("cluster").size(); spg_b = U[BU].groupby("cluster").size()
C = pd.DataFrame(conc); C.to_csv(OUT / "y05_concentration.tsv", sep="\t", index=False)
summ = {"sites_per_cluster_S1_median": float(spg_c.median()), "sites_per_cluster_S1_mean": float(spg_c.mean()),
        "sites_per_cluster_BU_median": float(spg_b.median()), "sites_per_cluster_BU_mean": float(spg_b.mean()),
        "S1_loci": int(U[U.S1].locus.nunique()), "S1_clusters": int(spg_c.size)}
json.dump(summ, open(OUT / "y05_summary.json", "w"), indent=1)
pd.set_option("display.width", 250)
cols = ["family", "set", "background", "endpoint", "variant", "n_cand", "n_cand_pos", "n_bg", "n_bg_pos", "cand_value", "bg_value_weighted", "D", "D_lo", "D_hi", "ratio", "P_boot", "P_adj", "dropped_cand"]
print(R[cols].round(4).to_string()); print(C.round(3).to_string()); print(summ)
