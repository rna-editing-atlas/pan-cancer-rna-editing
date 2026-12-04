#!/usr/bin/env python3
"""Step 7: focused reassessment figures (project figure style; written to results/adjustment_reassessment/figures, never
to results/figures). R1 adjustment: effects and uncertainty before/after; R2 independent validation; R3 enzyme-associated
components (follow-up exploration); R4 paired changes at representative sites."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
import matplotlib.pyplot as plt
OUT = ROOT / "results/adjustment_reassessment"; FIG = OUT / "figures"; FIG.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
NL = Path("data/processed/reassessment_2026-11-18")
C = fs.C
T = pd.read_csv(OUT / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C1 = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(OUT / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t", index_col=0)
DEC = pd.read_csv(OUT / "r04_common_universe_decomposition.tsv.gz", sep="\t", index_col=0)
up = C1.M0_effect > 0

# ---------------- R1 ----------------
fig = fs.figure(177, 120); gs = fig.add_gridspec(2, 3, wspace=0.45, hspace=0.6)
for j, (tag, lab) in enumerate((("M1", "Pooled-residual (pre-specified)"), ("PD1", "Paired-difference"))):
    ax = fig.add_subplot(gs[0, j]); x = C1.M0_effect; y = C1[f"{tag}_effect"]
    ax.scatter(x[up], y[up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="Higher in tumour")
    ax.scatter(x[~up], y[~up], s=5, c=C["neg"], alpha=0.8, lw=0, label="Lower in tumour")
    lim = 2.2; ax.plot([-lim, lim], [-lim, lim], c=C["grey"], lw=0.6, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.axvline(0, c=C["lgrey"], lw=0.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel("Unadjusted effect (logit)"); ax.set_ylabel(f"Adjusted effect (logit)")
    ax.set_title(lab); fs.panel_label(ax, "ab"[j])
    if j == 0: ax.legend(loc="upper left", markerscale=3)
ax = fig.add_subplot(gs[0, 2]); d = C1[["PD1_retention", "PD1_se_ratio", "PD1_fdr_cu"]].copy()
lost = d.PD1_fdr_cu >= 0.05
ax.scatter(d.PD1_retention[lost].clip(-1, 2), d.PD1_se_ratio[lost].clip(0.3, 4), s=2, c=C["lgrey"], lw=0, rasterized=True, label="Lost (PD1)")
ax.scatter(d.PD1_retention[~lost].clip(-1, 2), d.PD1_se_ratio[~lost].clip(0.3, 4), s=6, c=C["adj"], lw=0, label="Retained (PD1)")
rr = np.linspace(0.05, 1, 50); ax.plot(rr, 1 / rr, c=C["ink"], lw=0.6, ls=":")
ax.axvline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.set_yscale("log"); ax.set_ylim(0.3, 4); ax.set_yticks([0.5, 1, 2, 4]); ax.set_yticklabels(["0.5", "1", "2", "4"]); ax.minorticks_off()
ax.set_xlabel("Effect retention r (PD1 / unadjusted)"); ax.set_ylabel("SE ratio κ (PD1 / unadjusted)"); ax.set_title("Attenuation vs uncertainty")
ax.text(0.98, 0.04, "dotted: equal shares\n(r = 1/κ)", transform=ax.transAxes, ha="right", fontsize=6); ax.legend(loc="upper right", markerscale=2); fs.panel_label(ax, "c")
S = pd.read_csv(OUT / "r04_attenuation_vs_uncertainty_summary.tsv", sep="\t").set_index("model").loc[["M1", "PD1", "M5", "PD5", "M3", "M4"]]
ax = fig.add_subplot(gs[1, 0]); xs = np.arange(len(S))
ax.bar(xs, S.lost_attenuation_dominant, color=C["dependent"], width=0.7, label="Attenuation-dominant")
ax.bar(xs, S.lost_uncertainty_dominant, bottom=S.lost_attenuation_dominant, color=C["val"], width=0.7, label="Uncertainty-dominant")
ax.bar(xs, S.kept, bottom=S.lost, color=C["adj"], width=0.7, label="Still FDR < 0.05")
ax.set_xticks(xs); ax.set_xticklabels(["PR", "PD", "PR + ADARB1", "PD + ADARB1", "ADAR1 only", "Depth only"], rotation=45, ha="right")
ax.set_ylabel("Unadjusted-significant sites"); ax.set_title("Why significance was lost"); ax.legend(loc="lower left", fontsize=6); fs.panel_label(ax, "d")
ax = fig.add_subplot(gs[1, 1]); ok = C1.PD1_retention.between(-1, 2)
ax.scatter(C1.assoc_rho_dADAR1[ok & up], C1.PD1_retention[ok & up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True)
ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["neg"], lw=0)
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5)
ax.set_xlabel("Spearman ρ, Δediting vs ΔADAR1"); ax.set_ylabel("PD1 effect retention"); ax.set_title("Retention falls with ADAR1 tracking"); fs.panel_label(ax, "e")
pc = pd.read_csv(OUT / "r04_per_cancer_retention_se.tsv", sep="\t")
ax = fig.add_subplot(gs[1, 2])
for tag, col, mk in (("M1", C["dependent"], "o"), ("PD1", C["val"], "s")):
    p = pc[pc.model == tag]; ax.scatter(p.retention_slope, p.median_se_ratio, c=col, marker=mk, s=14, label=tag.replace("M1", "PR").replace("PD1", "PD"), zorder=3)
    for r in (p.itertuples() if tag == "PD1" else []): ax.annotate(r.cancer, (r.retention_slope, r.median_se_ratio), fontsize=6, xytext=(2, -9) if r.cancer == "LUAD" else (2, 2), textcoords="offset points")
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.set_xlim(0, 1); ax.set_xlabel("Effect retention (slope)"); ax.set_ylabel("Median SE ratio"); ax.set_title("Per cancer"); ax.legend(loc="upper left"); fs.panel_label(ax, "f")
fs.save(fig, "FigR1_adjustment_effect_vs_uncertainty")

# ---------------- R2 ----------------
order = ["strong", "fdr", "nominal", "direction", "opposite", "not_testable"]
cols = {"strong": C["adj"], "fdr": "#7FB5B2", "nominal": C["dependent"], "direction": "#E3C48F", "opposite": C["ink"], "not_testable": C["lgrey"]}
fig = fs.figure(177, 64); gs = fig.add_gridspec(1, 3, wspace=0.85, width_ratios=[1, 1.25, 0.9])
ax = fig.add_subplot(gs[0, 0]); t = C1[C1.M0v_val_class != "not_testable"]
for k in order[::-1]:
    s = t[t.M0v_val_class == k]
    if len(s): ax.scatter(s.M0_effect, s.M0v_val_pooled_effect, s=2.5, c=cols[k], lw=0, rasterized=True, label=k.replace("_", " ").replace("fdr", "FDR"))
ax.axhline(0, c=C["lgrey"], lw=0.5); ax.axvline(0, c=C["lgrey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-1.6, 2); ax.set_ylim(-2, 2.5); ax.set_xlabel("Discovery effect (logit)"); ax.set_ylabel("Validation pooled effect (logit)")
ax.set_title(f"Pan-cancer sites (n = {len(t)} testable)"); ax.legend(loc="upper left", markerscale=3, fontsize=6); fs.panel_label(ax, "a")
ax = fig.add_subplot(gs[0, 1]); groups = []
for lab, cl in (("C1 higher", C1[up].M0v_val_class), ("C1 lower", C1[~up].M0v_val_class)): groups.append((lab, cl))
for c in ("HNSC", "LUAD", "LIHC", "KIRC"):
    for dname, m in (("higher", T2.disc_effect > 0), ("lower", T2.disc_effect < 0)):
        cl = T2[(T2.cancer == c) & m].val_class
        if len(cl) >= 10: groups.append((f"{c} {dname}", cl))
y = np.arange(len(groups))[::-1]
for yi, (lab, cl) in zip(y, groups):
    vc = cl.fillna("not_testable").value_counts(); left = 0; n = vc.sum()
    for k in order:
        v = vc.get(k, 0) / n; ax.barh(yi, v, left=left, color=cols[k], height=0.7); left += v
    tt = cl[cl != "not_testable"]; ax.text(1.02, yi, f"{(tt.isin(['strong','fdr'])).mean():.0%} of {len(tt)}", va="center", fontsize=6)
ax.set_yticks(y); ax.set_yticklabels([g[0] for g in groups]); ax.set_xlim(0, 1); ax.set_xlabel("Fraction of sites")
ax.set_title("Validation class (replicated of testable)"); fs.panel_label(ax, "b", dx=-0.32)
ax = fig.add_subplot(gs[0, 2]); A = C1[C1.M0v_val_class != "not_testable"]
vals = [A[f"{m}v_val_class"].isin(["strong", "fdr"]).mean() for m in ("M0", "M1", "PD1")]
ax.bar([0, 1, 2], vals, color=[C["unadj"], C["adj"], C["val"]], width=0.6)
for i, v in enumerate(vals): ax.text(i, v + 0.02, f"{v:.0%}", ha="center", fontsize=6)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Unadjusted", "PR", "PD"]); ax.set_ylim(0, 1.1); ax.set_ylabel("Replicated in validation")
ax.set_title(f"Same {len(A)} sites,\nby validation model"); fs.panel_label(ax, "c")
fs.save(fig, "FigR2_independent_validation")

# ---------------- R3 (follow-up exploration) ----------------
E = pd.read_csv(OUT / "r06_per_cancer_enzyme_change.tsv", sep="\t")
fig = fs.figure(177, 62); gs = fig.add_gridspec(1, 3, wspace=0.5)
ax = fig.add_subplot(gs[0, 0]); cans = ["BRCA", "HNSC", "KIRC", "LIHC", "LUAD", "STAD", "THCA"]
for i, c in enumerate(cans):
    for SET, mk, off in (("discovery", "o", -0.15), ("validation", "D", 0.15)):
        r = E[(E.set == SET) & (E.cancer == c)]
        if not len(r): continue
        ax.scatter(i + off, r.median_dADAR1.iloc[0], c=C["dependent"], marker=mk, s=14, zorder=3)
        ax.scatter(i + off, r.median_dADARB1.iloc[0], c=C["independent"], marker=mk, s=14, zorder=3)
ax.axhline(0, c=C["grey"], lw=0.5); ax.set_xticks(range(len(cans))); ax.set_xticklabels(cans, rotation=45, ha="right")
ax.set_ylabel("Median Δlog2 CPM (tumour − normal)"); ax.set_title("Enzyme change per cancer")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], c=C["dependent"], marker="s", ls="", label="ADAR1"), Line2D([], [], c=C["independent"], marker="s", ls="", label="ADARB1"),
                   Line2D([], [], c=C["grey"], marker="o", ls="", label="Discovery"), Line2D([], [], c=C["grey"], marker="D", ls="", label="Validation")], loc="lower left", fontsize=6)
fs.panel_label(ax, "a")
ax = fig.add_subplot(gs[0, 1])
L = T2[T2.cancer == "LUAD"]
for nm, s, col, sz in (("Pan-cancer higher", C1[up], C["pos"], 2), ("LUAD-specific lower", L[L.disc_effect < 0], C["normal"], 3), ("Pan-cancer lower", C1[~up], C["ink"], 6)):
    ax.scatter(s.assoc_rho_dADAR1, s.assoc_rho_dADARB1, s=sz, c=col, alpha=0.5 if sz < 5 else 0.9, lw=0, rasterized=True, label=nm)
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-0.8, 0.9)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("ρ, Δediting vs ΔADARB1"); ax.set_title("Two enzyme-associated components"); ax.legend(loc="upper right", markerscale=3, fontsize=6)
fs.panel_label(ax, "b")
ax = fig.add_subplot(gs[0, 2]); s = L[L.val_class.notna() & (L.val_class != "not_testable")]
for nm, m, col in (("Higher in tumour", s.disc_effect > 0, C["pos"]), ("Lower in tumour", s.disc_effect < 0, C["neg"])):
    ax.scatter(s.disc_effect[m], s.val_effect[m], s=3, c=col, lw=0, alpha=0.6, rasterized=True, label=f"{nm} (n = {int(m.sum())})")
for g in ("COG3", "COPA"):
    r = s[s.gene_name == g]
    if len(r): ax.scatter(r.disc_effect, r.val_effect, s=18, facecolor="none", edgecolor=C["ink"], lw=0.8); ax.annotate(g, (r.disc_effect.iloc[0], r.val_effect.iloc[0]), xytext=(4, -6), textcoords="offset points", fontsize=6)
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-2, 2); ax.set_ylim(-2.2, 2.2); ax.set_xlabel("LUAD discovery effect"); ax.set_ylabel("LUAD validation effect"); ax.set_title("LUAD-specific sites"); ax.legend(loc="upper left", markerscale=2.5, fontsize=6)
fs.panel_label(ax, "c")
fs.save(fig, "FigR3_enzyme_components_exploratory")

# ---------------- R4 paired changes at representative sites ----------------
F = T[T.focus_subset].sort_values("rank").drop_duplicates("gene_name")
reps = [("chrX:154351582:-:T>C", "FLNA Q2341R (reference)"), ("chr8:102829408:-:T>C", "AZIN1 S367G (reference)")]
for s, r in F.head(4).iterrows(): reps.append((s, f"{r.gene_name} {r.region} ({s.split(':')[0]}:{s.split(':')[1]})"))
for g in ("COG3", "COPA"):
    r = T2[(T2.cancer == "LUAD") & (T2.gene_name == g)]
    reps.append((r.index[0], f"{g} {r.vep_Amino_acids.iloc[0].replace('/', '>')} (LUAD-specific)"))
Lv = {k: pd.read_parquet(NL / f"{k}_level.parquet") for k in ("discovery", "validation")}; Cv = {k: pd.read_parquet(NL / f"{k}_cov.parquet") for k in ("discovery", "validation")}
P = {k: pd.read_csv(OUT / f"r03_pairs_{k}.tsv", sep="\t") for k in ("discovery", "validation")}
fig = fs.figure(177, 175); gs = fig.add_gridspec(4, 2, hspace=1.0, wspace=0.25)
src = []
for i, (s, lab) in enumerate(reps):
    ax = fig.add_subplot(gs[i // 2, i % 2]); x0 = 0; ticks, tl = [], []
    for SET in ("discovery", "validation"):
        for c, p in P[SET].groupby("cancer"):
            lt, ln = Lv[SET].loc[s, p.tumour].to_numpy(), Lv[SET].loc[s, p.normal].to_numpy()
            ok = (Cv[SET].loc[s, p.tumour].to_numpy() >= 20) & (Cv[SET].loc[s, p.normal].to_numpy() >= 20)
            if ok.sum() < 10: continue
            col = C["disc"] if SET == "discovery" else C["val"]
            for a_, b_ in zip(ln[ok], lt[ok]): ax.plot([x0, x0 + 0.6], [a_, b_], c=col, lw=0.3, alpha=0.35)
            ax.plot([x0, x0 + 0.6], [np.mean(ln[ok]), np.mean(lt[ok])], c=C["pos"] if np.mean(lt[ok]) > np.mean(ln[ok]) else C["neg"], lw=1.6)
            ticks.append(x0 + 0.3); tl.append(f"{c}{'*' if SET == 'validation' else ''} ({ok.sum()})")
            src += [{"site": s, "label": lab, "set": SET, "cancer": c, "normal": a_, "tumour": b_} for a_, b_ in zip(ln[ok], lt[ok])]
            x0 += 1
    ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=6, rotation=90); ax.set_ylabel("Editing level"); ax.set_title(lab); ax.set_ylim(bottom=0)
    fs.panel_label(ax, "abcdefgh"[i], dx=-0.09, dy=1.2)
fig.text(0.5, 0.005, "Each panel: normal (left) → tumour (right) per patient; thick line, mean; charcoal, discovery; violet with *, validation; numbers, pairs.", ha="center", fontsize=6)
fs.save(fig, "FigR4_paired_changes_representative_sites")
pd.DataFrame(src).to_csv(FIG / "FigR4_source_data.tsv.gz", sep="\t", index=False, compression="gzip")
