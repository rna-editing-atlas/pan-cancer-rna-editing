#!/usr/bin/env python3
"""Step 6 — FOLLOW-UP EXPLORATION (not pre-specified; labelled as such in the report): biological patterns among the
candidate sets: increase vs decrease classes and their ADAR1/ADARB1 association and adjustment behaviour; per-cancer
ADARB1 change; cancer-specific decreases; host-transcript abundance and an edited-molecule proxy for shortlisted sites;
sensitivity of the shortlist to the genotype-like criterion (criterion itself unchanged)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]; D = Path("data")
OUT = ROOT / "results/adjustment_reassessment"; NL = D / "processed/reassessment_2026-11-18"
T = pd.read_csv(OUT / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(OUT / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t", index_col=0)
rep = lambda s: s.isin(["strong", "fdr"])
lines = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)
# 1. increase vs decrease classes (C1)
C["direction"] = np.where(C.M0_effect > 0, "increase", "decrease")
rows = []
for d, g in C.groupby("direction"):
    t = g[g.M0v_val_class != "not_testable"]
    rows.append({"class": d, "sites": len(g), "testable": len(t), "replicated": int(rep(t.M0v_val_class).sum()),
                 "replication_rate": rep(t.M0v_val_class).mean(), "opposite_rate": (t.M0v_val_class == "opposite").mean(),
                 **{f"median_{k}": g[k].median() for k in ("assoc_rho_dADAR1", "assoc_rho_dADARB1", "assoc_rho_dAEI", "assoc_rho_dIMM", "assoc_rho_dSTRO",
                                                          "M1_retention", "PD1_retention", "M5_retention", "PD5_retention", "PD1_se_ratio", "disc_dfrac_pooled")},
                 "M1_retained_fdr": int((g.M1_fdr_cu < 0.05).sum()), "PD1_retained_fdr": int((g.PD1_fdr_cu < 0.05).sum()), "PD5_retained_fdr": int((g.PD5_fdr_cu < 0.05).sum())})
R1 = pd.DataFrame(rows); R1.to_csv(OUT / "r06_direction_classes.tsv", sep="\t", index=False); say(R1.round(3).T.to_string())
for k in ("assoc_rho_dADAR1", "assoc_rho_dADARB1", "PD1_retention"):
    a, b = C.loc[C.direction == "increase", k].dropna(), C.loc[C.direction == "decrease", k].dropna()
    say(f"MWU increase vs decrease {k}: P = {stats.mannwhitneyu(a, b).pvalue:.2e}")
ok = C[["assoc_rho_dADAR1", "PD1_retention"]].dropna(); ok = ok[ok.PD1_retention.between(-2, 3)]
say("Spearman(assoc ΔADAR1, PD1 retention) over C1:", stats.spearmanr(ok.assoc_rho_dADAR1, ok.PD1_retention))
ok = C[["assoc_rho_dAEI", "M1_retention"]].dropna(); ok = ok[ok.M1_retention.between(-2, 3)]
say("Spearman(assoc ΔAEI, M1 retention) over C1:", stats.spearmanr(ok.assoc_rho_dAEI, ok.M1_retention))
# 2. per-cancer ADAR1/ADARB1/AEI paired change
pc = []
for SET in ("discovery", "validation"):
    cov = pd.read_csv(D / f"processed/{SET}/expression/covariates.tsv", sep="\t").set_index("sample")
    P = pd.read_csv(OUT / f"r03_pairs_{SET}.tsv", sep="\t")
    for c, g in P.groupby("cancer"):
        rec = {"set": SET, "cancer": c, "pairs": len(g)}
        for k, col in (("ADAR1", "ADAR_log2cpm"), ("ADARB1", "ADARB1_log2cpm"), ("AEI", "AEI_pct")):
            dv = cov.loc[g.tumour, col].to_numpy() - cov.loc[g.normal, col].to_numpy()
            rec[f"median_d{k}"] = np.median(dv); rec[f"wilcoxon_p_d{k}"] = stats.wilcoxon(dv).pvalue
        pc.append(rec)
PCH = pd.DataFrame(pc); PCH.to_csv(OUT / "r06_per_cancer_enzyme_change.tsv", sep="\t", index=False); say(PCH.round(4).to_string(index=False))
# 3. cancer-specific (C2) direction x ADARB1 association x replication
rows = []
for (c, up), g in T2.groupby(["cancer", T2.disc_effect > 0]):
    t = g[g.val_class.notna() & (g.val_class != "not_testable")]
    rows.append({"cancer": c, "direction": "increase" if up else "decrease", "sites": len(g), "testable": len(t), "replicated": int(rep(t.val_class).sum()),
                 "replication_rate": rep(t.val_class).mean() if len(t) else np.nan, "technical_concern": int(g.technical_concern.sum()),
                 "shortlist_C": int(g.shortlist_C.sum()), "median_rho_dADAR1": g.assoc_rho_dADAR1.median(), "median_rho_dADARB1": g.assoc_rho_dADARB1.median(),
                 "median_rho_dAEI": g.assoc_rho_dAEI.median(), "median_dfrac": g.disc_dfrac.median(), "frac_nonAlu": (g.repeat_class != "Alu").mean(),
                 "frac_CDS": (g.region == "CDS").mean(), "recoding": int(g.recoding.astype(bool).sum())})
R3 = pd.DataFrame(rows); R3.to_csv(OUT / "r06_cancer_specific_direction.tsv", sep="\t", index=False); say(R3.round(3).to_string(index=False))
# 4. host-transcript abundance and edited-molecule proxy for Shortlist A and C sites
def host_effects(site_cancers, SET="discovery"):
    E = D / f"processed/{SET}/expression"; cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t")
    sym = genes.drop_duplicates("gene_name").set_index("gene_name").gene_id
    L = pd.read_parquet(NL / f"{SET}_level.parquet"); R = pd.read_parquet(NL / f"{SET}_cov.parquet"); P = pd.read_csv(OUT / f"r03_pairs_{SET}.tsv", sep="\t")
    out = []
    for s, gene, cancers in site_cancers:
        g0 = next((x for x in str(gene).split(";") if x in sym.index), None)
        if g0 is None: continue
        dl, dm = [], []
        for c in cancers:
            p = P[P.cancer == c]
            if not len(p): continue
            lt, ln = L.loc[s, p.tumour].to_numpy(), L.loc[s, p.normal].to_numpy(); rt, rn = R.loc[s, p.tumour].to_numpy(), R.loc[s, p.normal].to_numpy()
            ct, cn = cpm.loc[sym[g0], p.tumour].to_numpy(), cpm.loc[sym[g0], p.normal].to_numpy(); m = (rt >= 20) & (rn >= 20)
            dl += list((ct - cn)[m]); dm += list(((ct - cn) + np.log2((lt + 0.01) / (ln + 0.01)))[m])
        if len(dl) >= 10:
            out.append({"site_id": s, "host_gene": g0, "pairs": len(dl), "median_dlog2cpm_host": np.median(dl), "median_dlog2_edited_molecule_proxy": np.median(dm),
                        "frac_pairs_proxy_up": float(np.mean(np.array(dm) > 0))})
    return pd.DataFrame(out)
A = C[C.shortlist == "A"]
sc = [(s, r.gene_name, r.cancers_tested.split(",")) for s, r in A.iterrows()]
HA = host_effects(sc); HA["set"] = "shortlist_A"
CC = T2[T2.shortlist_C]; HC = host_effects([(s, r.gene_name, [r.cancer]) for s, r in CC.iterrows()]); HC["set"] = "shortlist_C"
H = pd.concat([HA, HC]); H.to_csv(OUT / "r06_host_abundance_edited_molecule_proxy.tsv", sep="\t", index=False)
for k, g in H.groupby("set"):
    say(k, "sites", len(g), "median Δlog2CPM host", round(g.median_dlog2cpm_host.median(), 3), "| host down (median<0):", int((g.median_dlog2cpm_host < 0).sum()),
        "| editing-fraction up but proxy down:", int((g.median_dlog2_edited_molecule_proxy < 0).sum()))
# 5. sensitivity of shortlist A to the genotype-like criterion (criterion unchanged; reported only)
alt = C.flag_snp_genotype_suspect & ~((C.hek_ko_class == "ADAR1_dependent") & (C.disc_tn_pearson_r_pooled < 0.9))
sens = C[rep(C.M0v_val_class) & ~(alt | C.flag_measurement_coupled_change) & C["substantial_dfrac_ge_0.05"]]
say("Sensitivity: genotype flag waived for HEK ADAR1-dependent sites with r<0.9 ->", len(sens), "sites (vs", int((C.shortlist == 'A').sum()), "pre-specified)")
# 6. robustness of shortlist A
say("Shortlist A: LOCO max P < 0.05:", int((A.M0_loco_max_p < 0.05).sum()), "/", len(A), "; I2 >= 50%:", int((A.M0_I2 >= 50).sum()),
    "; median k:", A.M0_k.median(), "; cancers with nominal opposite sign >0:", int((A.cancers_opposite_nominal > 0).sum()))
say("Shortlist A HEK KO:", A.hek_ko_class.value_counts().to_dict())
say("Shortlist A region:", A.region.value_counts().to_dict(), "repeat:", A.repeat_class.value_counts().to_dict())
say("Shortlist A genes (distinct):", A.gene_name.nunique())
(OUT / "r06_patterns_log.txt").write_text("\n".join(lines) + "\n")
