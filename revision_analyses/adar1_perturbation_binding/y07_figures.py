#!/usr/bin/env python3
"""y07: figures for the ADAR1 integration study (deliverable C). Writes results/adar1_perturbation_binding/figures
(+ source_data/) with the project figstyle (output redirected; figstyle unchanged).
  AdFig5   ADAR1 depletion and binding at the representative reproducible increases (locus-specific; main-text candidate)
  AdFigS1  set-level integration: testability, matched enrichment, perturbation response, QC and assembly audit"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, figure, panel_label
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ylib import OUT
fs._KEEP = re.compile(fs._KEEP.pattern[:-1] + r"|si[A-Z]|iCLIP|p1[15]0|vs\b)")
FIG = OUT / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG

T = pd.read_csv(OUT / "y06_candidate_evidence_table.tsv", sep="\t", index_col=0)
A = pd.read_csv(OUT / "y03_a549_stranded_site_stats.tsv.gz", sep="\t", index_col=0)
H = pd.read_csv(OUT / "y03_hek_agnostic_site_stats.tsv.gz", sep="\t", index_col=0)
BD = pd.read_csv(OUT / "y04_binding_per_site.tsv.gz", sep="\t", index_col=0)
R = pd.read_csv(OUT / "y05_set_level.tsv", sep="\t")
QC = pd.read_csv(OUT / "y03_library_qc.tsv", sep="\t")
AU = pd.read_csv(OUT / "y01_assembly_audit.tsv", sep="\t")
U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "S1", "B", "gene_name"])
LIT = pd.read_csv(OUT / "y08_literature_F11R.tsv", sep="\t")

REP = T[T.set_REP].copy()
order = ["F11R", "SCD", "OIP5-AS1", "FLNB", "GM2A", "OTUD7B"]
REP["lab"] = REP.gene_name.str.split(";").str[0]
REP = REP.set_index("lab").loc[order]
AZIN1 = "chr8:102829408:-:T>C"
loci = list(REP.site_id if "site_id" in REP else REP.index)
REP["site"] = T.index[T.set_REP].to_series().set_axis(T.loc[T.set_REP, "gene_name"].str.split(";").str[0]).loc[order].values
sites = list(REP.site) + [AZIN1]; labs = order + ["AZIN1 (ref.)"]
asamp = {"control": [f"A549_control_R{i}" for i in (1, 2, 3)], "siADAR1": [f"A549_siADAR1_R{i}" for i in (1, 2, 3)]}
hsamp = {"WT": [f"GSE99249_HEK_WT_mock{i}" for i in (1, 2, 3)], "KO": [f"GSE99249_HEK_ADAR1KO_mock{i}" for i in (1, 2, 3)]}
CTRL, KD = C["grey"], C["tumor"]

def reps(P, s, cols, mincov=10):
    out = []
    for c in cols:
        cv, lv = P.loc[s, f"{c}_cov"], P.loc[s, f"{c}_level"]
        out.append((c, cv, lv if cv >= mincov else np.nan))
    return out

# ======================= AdFig5 =======================
fig = figure(fs.WIDTH, 168)
gt = fig.add_gridspec(1, 2, wspace=0.28, left=0.07, right=0.99, top=0.95, bottom=0.70)
gm = fig.add_gridspec(1, 1, left=0.16, right=0.99, top=0.60, bottom=0.42)
gb = fig.add_gridspec(1, 2, wspace=0.38, left=0.12, right=0.99, top=0.31, bottom=0.08)
src = []
for k, (P, smp, ttl, pl) in enumerate(((A, asamp, "A549: siADAR1 vs control (GSE147487)", "a"), (H, hsamp, "HEK293T: ADAR1-KO vs WT (GSE99249)", "b"))):
    ax = fig.add_subplot(gt[0, k]); (a, b) = list(smp)
    for i, s in enumerate(sites):
        for j, (arm, col) in enumerate(((a, CTRL), (b, KD))):
            r = reps(P, s, smp[arm]); v = [x[2] for x in r]
            xs = i + (-0.17 if j == 0 else 0.17) + np.array([-0.06, 0, 0.06])
            ax.scatter(xs, v, s=9, color=col, edgecolor="white", linewidth=0.3, zorder=3)
            if np.isfinite(np.nanmean(v)) if np.any(np.isfinite(v)) else False:
                ax.plot([xs[0] - 0.04, xs[-1] + 0.04], [np.nanmean(v)] * 2, color=C["ink"], lw=0.8)
            src += [{"panel": pl.upper(), "locus": labs[i], "site_id": s, "arm": arm, "library": lib, "coverage": int(cv), "level_if_cov_ge10": lv} for lib, cv, lv in r]
        cls = P.loc[s, "class"]
        if cls != "informative":
            ax.text(i, -0.03, {"low_baseline": "low base", "inadequate_coverage": "low cov", "not_quantified": "n.q."}[cls], ha="center", va="top", fontsize=6, color=C["grey"])
        elif k == 0:
            q = T.loc[s, "a549_fdr_set"] if s in T.index else P.loc[s, "fdr_universe_informative"]
            ax.text(i, ax.get_ylim()[1] if False else 0.40, fs.stars(q / 2 if False else q) if np.isfinite(q) else "", ha="center", fontsize=7)
        if k == 1 and s in T.index and T.loc[s, "set_REP"]:
            ax.text(i, 0.40, "†", ha="center", fontsize=7, color=C["grey"])
    ax.set_xticks(range(len(sites))); ax.set_xticklabels(labs, rotation=35, ha="right")
    ax.set_ylim(-0.06, 0.43); ax.set_ylabel("Editing level"); ax.set_title(ttl, fontsize=7, pad=12)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", color=CTRL, label="control" if k == 0 else "WT"), Line2D([], [], ls="", marker="o", color=KD, label="siADAR1" if k == 0 else "ADAR1-KO")],
              loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=6, borderaxespad=0.1)
    panel_label(ax, pl, dx=-0.13, dy=1.12)
pd.DataFrame(src).to_csv(SD / "AdFig5_AB_replicate_levels.tsv", sep="\t", index=False)
# C evidence matrix
ax = fig.add_subplot(gm[0, 0]); cols = ["Patient\nreplication", "A549\nsiADAR1", "HEK293T\nKO†", "CLIP U87MG\n(nearest, nt)", "iCLIP HEK293\n(nearest CITS, nt)", "RIP p110", "RIP p150", "Literature"]
mat = []
def fmtd(d): return "inside" if d == 0 else (f"{int(d):,}" if np.isfinite(d) else "none")
for lab, s in zip(labs, sites):
    t = T.loc[s] if s in T.index else None; b = BD.loc[s]
    row = ["replicated" if t is not None and t.set_S1 else ("ref. (all 4 cohorts)" if s == AZIN1 else "-"),
           {"responder_decrease": "decrease*", "low_baseline": "low baseline", "inadequate_coverage": "low coverage", "adequately_measured_nonresponse": "n.s.", "not_quantified": "n.q."}.get(
               t.a549_response if t is not None else ("responder_decrease" if (A.loc[s, "fdr_universe_informative"] < 0.1 and A.loc[s, "delta_logit"] < 0) else A.loc[s, "class"]), "?"),
           {"ADAR1_dependent": "dependent", "not_covered": "not covered", "unedited_in_WT": "unedited WT", "persistent_in_KO": "persistent"}[H.loc[s, "hek_ko_class_threshold"]],
           fmtd(b.clip_d), fmtd(b.iclip_d),
           "inside peak" if b.rip110_inside else ("same gene" if b.rip110_gene else "none"), "inside peak" if b.rip150_inside else ("same gene" if b.rip150_gene else "none"),
           ("exact site" if t is not None and t.literature_level == "exact_same_editing_coordinate" else ("other report" if lab == "SCD" else ("established" if s == AZIN1 else "-")))]
    mat.append(row)
M = pd.DataFrame(mat, index=labs, columns=[c.replace("\n", " ") for c in cols])
M.to_csv(SD / "AdFig5_C_evidence_matrix.tsv", sep="\t")
def colour(j, v):
    if j == 1: return C["tumor"] if v.startswith("decrease") else C["lgrey"]
    if j == 2: return C["dependent"] if v == "dependent" else C["lgrey"]
    if j in (3, 4):
        if v == "inside": return C["normal"]
        try: d = int(v.replace(",", ""))
        except ValueError: return "white"
        return C["normal"] if d <= (100 if j == 3 else 50) else "#E8EDF1"
    if j in (5, 6): return C["independent"] if v == "inside peak" else ("#E8EDF1" if v == "same gene" else "white")
    if j == 7: return C["val"] if v == "exact site" else "white"
    return "#EFEAF4" if v == "replicated" else "white"
for i, row in enumerate(mat):
    for j, v in enumerate(row):
        fc = colour(j, v); ax.add_patch(Rectangle((j, i), 1, 1, facecolor=fc, edgecolor="white", lw=1.2))
        dark = fc in (C["tumor"], C["normal"], C["independent"], C["val"], C["dependent"])
        ax.text(j + 0.5, i + 0.5, v, ha="center", va="center", fontsize=6, color="white" if dark else C["ink"])
ax.set_xlim(0, len(cols)); ax.set_ylim(len(mat), 0); ax.set_yticks(np.arange(len(mat)) + 0.5); ax.set_yticklabels(labs)
ax.set_xticks(np.arange(len(cols)) + 0.5); ax.set_xticklabels(cols, fontsize=6); ax.xaxis.tick_top(); ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
panel_label(ax, "c", dx=-0.11, dy=1.32)
# D/E locus tracks
LAY = {"rip150": "RIP p150", "rip110": "RIP p110", "clip": "CLIP (U87MG)", "iclip": "iCLIP CITS (HEK293)"}
ivl = {k: pd.read_csv(OUT / f"y04_binding_intervals_hg38/{k}.bed.gz", sep="\t", header=None, names=["chrom", "start", "end", "n", "s", "strand"]) for k in LAY}
Uall = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "chrom", "pos", "strand", "S1", "C1"])
trk_src = []
def track(ax, lab, site, half, extra=None):
    ch, pos, st = site.split(":")[0], int(site.split(":")[1]), site.split(":")[2]
    lo, hi = pos - half, pos + half
    rows = ["patient sites"] + list(LAY.values()) + (["Almeric 2025"] if extra else [])
    y = {r: len(rows) - 1 - i for i, r in enumerate(rows)}
    u = Uall[(Uall.chrom == ch) & (Uall.strand == st) & Uall.pos.between(lo, hi)]
    for s_, r in u.iterrows():
        col = C["tumor"] if r.S1 else (C["grey"] if r.C1 else C["lgrey"])
        ax.plot([r.pos] * 2, [y["patient sites"] - 0.3, y["patient sites"] + 0.3], color=col, lw=1.2 if s_ == site else 0.8)
        trk_src.append({"locus": lab, "track": "patient sites", "start": r.pos, "end": r.pos, "label": "S1" if r.S1 else ("C1" if r.C1 else "universe"), "focal": s_ == site})
    ax.plot([pos], [y["patient sites"] + 0.45], marker="v", color=C["ink"], ms=4)
    for k, nm in LAY.items():
        d = ivl[k]; d = d[(d.chrom == ch) & (d.strand == st) & (d.end > lo - 1) & (d.start < hi)]
        for r in d.itertuples():
            a, b = max(r.start + 1, lo), min(r.end, hi)
            if k == "iclip": ax.plot([a, a], [y[nm] - 0.3, y[nm] + 0.3], color=C["normal"], lw=0.8)
            else: ax.add_patch(Rectangle((a, y[nm] - 0.25), max(b - a, 1), 0.5, facecolor=C["independent"] if k.startswith("rip") else C["normal"], edgecolor="none"))
            trk_src.append({"locus": lab, "track": nm, "start": r.start + 1, "end": r.end, "label": k, "focal": False})
    if extra:
        for p in extra["sites"]:
            ax.plot([p] * 2, [y["Almeric 2025"] - 0.3, y["Almeric 2025"] + 0.3], color=C["val"], lw=1)
            trk_src.append({"locus": lab, "track": "Almeric 2025", "start": p, "end": p, "label": "Table S3 site", "focal": False})
        a, b = extra["amplicon"]; ax.plot([a, b], [y["Almeric 2025"] - 0.42] * 2, color=C["val"], lw=0.8)
        ax.text(a, y["Almeric 2025"] - 0.47, "RT-PCR amplicon", fontsize=6, va="top", color=C["val"])
        trk_src.append({"locus": lab, "track": "Almeric 2025", "start": a, "end": b, "label": "RT-PCR amplicon", "focal": False})
    ax.set_xlim(lo, hi); ax.set_ylim(-0.9, len(rows) - 0.3)
    ax.set_yticks([y[r] for r in rows]); ax.set_yticklabels([r if r != "patient sites" else "Patient sites" for r in rows], fontsize=6)
    ax.set_xticks([pos]); ax.set_xticklabels([f"{ch}:{pos:,} (GRCh38)"], fontsize=6)
    ax.set_title(f"{lab} ({'−' if st == '-' else '+'} strand), {2 * half:,} nt window", fontsize=7)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
axd = fig.add_subplot(gb[0, 0]); track(axd, "OIP5-AS1", REP.loc["OIP5-AS1", "site"], 300); panel_label(axd, "d", dx=-0.27, dy=1.2)
axe = fig.add_subplot(gb[0, 1])
lit = LIT.hg38_position.dropna().astype(int).tolist()
track(axe, "F11R", REP.loc["F11R", "site"], 1800, extra={"sites": lit, "amplicon": (160995276, 160996904)}); panel_label(axe, "e", dx=-0.27, dy=1.2)
fig.legend(handles=[Line2D([], [], color=C["tumor"], label="S1 (replicated increase)"), Line2D([], [], color=C["grey"], label="other pan-cancer candidate"), Line2D([], [], color=C["lgrey"], label="tested, not candidate"),
                    Line2D([], [], ls="", marker="v", color=C["ink"], label="focal site")], loc="lower center", fontsize=6, bbox_to_anchor=(0.55, 0.0), ncol=4)
pd.DataFrame(trk_src).to_csv(SD / "AdFig5_DE_locus_tracks.tsv", sep="\t", index=False)
fs.save(fig, "AdFig5_adar1_representative_loci")

# ======================= AdFigS1 =======================
fig = figure(fs.WIDTH, 190)
g1 = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.62, left=0.15, right=0.98, top=0.96, bottom=0.70)
g2 = fig.add_gridspec(1, 3, width_ratios=[1.3, 0.9, 0.9], wspace=0.6, left=0.08, right=0.98, top=0.48, bottom=0.08)
# A testability / support composition for S1 (denominator 1,203)
ax = fig.add_subplot(g1[0, 0]); S1 = T[T.set_S1]
layers = [("A549 siADAR1", "a549_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"]),
          ("HEK293T KO", "hek_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"]),
          ("CLIP U87MG", "clip_category", ["overlap", "proximal", "gene_only", "none_detected", "not_evaluable"]),
          ("iCLIP HEK293", "iclip_category", ["overlap", "proximal", "gene_only", "none_detected", "not_evaluable"]),
          ("RIP p110", "rip110_category", ["overlap", "gene_only", "none_detected"]), ("RIP p150", "rip150_category", ["overlap", "gene_only", "none_detected"])]
CC = {"responder_decrease": C["tumor"], "adequately_measured_nonresponse": "#E3A6A7", "opposite_increase": C["normal"], "low_baseline": C["lgrey"], "inadequate_coverage": "#ECEFF1", "not_quantified": "white",
      "overlap": C["normal"], "proximal": "#7FA3BF", "gene_only": "#D2DFEA", "none_detected": "#ECEFF1", "not_evaluable": "white"}
LBL = {"responder_decrease": "decrease (FDR<0.10)", "adequately_measured_nonresponse": "measured, n.s.", "opposite_increase": "increase", "low_baseline": "baseline <0.05", "inadequate_coverage": "coverage <10",
       "not_quantified": "no reads", "overlap": "overlap / inside", "proximal": "proximal (CLIP ≤100, iCLIP ≤50 nt)", "gene_only": "same gene only", "none_detected": "none detected", "not_evaluable": "not evaluable"}
srcA = []
for i, (nm, col, cats) in enumerate(layers):
    left = 0
    for c in cats:
        n = int((S1[col] == c).sum()); ax.barh(i, n, left=left, color=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", lw=0.3, height=0.7)
        if n >= 60: ax.text(left + n / 2, i, f"{n}", ha="center", va="center", fontsize=6, color="white" if CC[c] in (C["tumor"], C["normal"]) else C["ink"])
        left += n; srcA.append({"layer": nm, "category": c, "n_S1": n})
ax.set_yticks(range(len(layers))); ax.set_yticklabels([l[0] for l in layers]); ax.invert_yaxis(); ax.set_xlim(0, len(S1)); ax.set_xlabel(f"S1 sites (n = {len(S1):,})")
used = []
for _, _, cats in layers: used += [c for c in cats if c not in used]
fig.legend(handles=[Patch(facecolor=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", label=LBL[c]) for c in used], fontsize=6, ncol=4, loc="upper left", bbox_to_anchor=(0.02, 0.625))
panel_label(ax, "a", dx=-0.34, dy=1.1); pd.DataFrame(srcA).to_csv(SD / "AdFigS1_A_testability.tsv", sep="\t", index=False)
# B binding enrichment forest (S1 vs matched B_U; primary and sensitivity)
ax = fig.add_subplot(g1[0, 1])
EP = [("clip_overlap", "CLIP overlap (H1)"), ("iclip_le50", "iCLIP ≤50 nt"), ("rip110_inside", "RIP p110 inside"), ("rip150_inside", "RIP p150 inside")]
VAR = [("primary", "o", C["ink"], 4), ("one_site_per_locus", "s", C["grey"], 3), ("no_detectability_strata", "^", C["grey"], 3), ("plus_gene_length_strata", "D", C["grey"], 2.6)]
srcB = []
for i, (ep, nm) in enumerate(EP):
    for j, (v, mk, col, ms) in enumerate(VAR):
        r = R[(R.set == "S1") & (R.background == "B_U") & (R.endpoint == ep) & (R.variant == v)]
        if r.empty: continue
        r = r.iloc[0]; y = i + (j - 1.5) * 0.17
        ax.errorbar(100 * r.D, y, xerr=[[100 * (r.D - r.D_lo)], [100 * (r.D_hi - r.D)]], fmt=mk, color=col, ms=ms, lw=0.7, capsize=0)
        srcB.append({"endpoint": ep, "variant": v, "n_cand": r.n_cand, "n_cand_pos": r.n_cand_pos, "n_bg": r.n_bg, "n_bg_pos": r.n_bg_pos, "p_cand": r.cand_value, "p_bg_weighted": r.bg_value_weighted,
                     "D_pp": 100 * r.D, "lo_pp": 100 * r.D_lo, "hi_pp": 100 * r.D_hi, "P_boot": r.P_boot, "P_adj": r.P_adj})
    rp = R[(R.set == "S1") & (R.background == "B_U") & (R.endpoint == ep) & (R.variant == "primary")].iloc[0]
    EP[i] = (ep, f"{nm}\n{100*rp.cand_value:.1f}% vs {100*rp.bg_value_weighted:.1f}%")
ax.axvline(0, color=C["grey"], lw=0.6, ls="--"); ax.set_yticks(range(len(EP))); ax.set_yticklabels([e[1] for e in EP]); ax.invert_yaxis()
ax.set_xlim(-10, 30); ax.set_xlabel("Difference vs matched background (pp)")
ax.legend(handles=[Line2D([], [], ls="", marker=m, color=c, label=l) for (v, m, c, _), l in zip(VAR, ["primary", "one site per locus", "no detectability strata", "+ gene-length strata"])], fontsize=6, loc="upper right")
panel_label(ax, "b", dx=-0.45, dy=1.1); pd.DataFrame(srcB).to_csv(SD / "AdFigS1_B_binding_forest.tsv", sep="\t", index=False)
# C perturbation response distributions (informative sites)
ax = fig.add_subplot(g2[0, 0]); srcC = []; pos = 0; ticks = []
Uinf = U.copy()
for nm, P, lab in (("a549", A, "A549 siADAR1"), ("hek", H, "HEK293T KO")):
    P = P.reindex(U.index); inf = P.informative.fillna(False).astype(bool)
    for grp, m, col in (("S1", U.S1 & inf, C["tumor"]), ("background", U.B & inf, C["lgrey"])):
        v = P.delta_logit[m].dropna()
        bp = ax.boxplot(v, positions=[pos], widths=0.6, showfliers=False, patch_artist=True, medianprops={"color": C["ink"], "lw": 0.8}, boxprops={"lw": 0.5}, whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        bp["boxes"][0].set_facecolor(col); srcC += [{"dataset": lab, "group": grp, "site_id": s, "delta_logit": x} for s, x in v.items()]
        ax.text(pos, 1.3, f"n={len(v):,}", ha="center", fontsize=6); pos += 1
    r = R[(R.family == "F3") & (R.endpoint == f"{nm}_dl")].iloc[0]
    ax.text(pos - 1.5, -9.3, f"D = {r.D:.2f}\n({r.D_lo:.2f}, {r.D_hi:.2f})", ha="center", fontsize=6)
    ticks.append(pos - 1.5); pos += 0.6
ax.set_xticks(ticks); ax.set_xticklabels(["A549 siADAR1", "HEK293T KO"]); ax.axhline(0, color=C["grey"], lw=0.6, ls="--")
ax.set_ylim(-10, 1.8); ax.set_ylabel("Δ logit editing (depleted − control)")
ax.legend(handles=[Patch(facecolor=C["tumor"], label="S1"), Patch(facecolor=C["lgrey"], label="background")], fontsize=6, loc="lower right", bbox_to_anchor=(1.0, 0.2))
panel_label(ax, "c", dx=-0.3, dy=1.1); pd.DataFrame(srcC).to_csv(SD / "AdFigS1_C_perturbation.tsv", sep="\t", index=False)
# D assembly audit
ax = fig.add_subplot(g2[0, 1]); srcD = []
ds = [("GSE55361_ADAR1_CLIP_U87MG", "CLIP"), ("GSE230844_iCLIP_ADAR1", "iCLIP"), ("GSE188937_RIP_p110", "p110 RIP"), ("GSE188937_RIP_p150", "p150 RIP")]
for i, (d, nm) in enumerate(ds):
    for j, (interp, col) in enumerate((("native_GRCh38", C["grey"]), ("hg19_lifted_to_GRCh38", C["normal"]))):
        v = AU[(AU.dataset == d) & (AU.interpretation == interp)].sense_to_antisense_only.iloc[0]
        ax.bar(i + (j - 0.5) * 0.38, v, width=0.36, color=col); srcD.append({"dataset": d, "interpretation": interp, "sense_to_antisense_only_ratio": v})
ax.set_yscale("log"); ax.set_xticks(range(len(ds))); ax.set_xticklabels([d[1] for d in ds], fontsize=6, rotation=35, ha="right"); ax.set_ylabel("Sense : antisense-only gene overlap")
ax.legend(handles=[Patch(facecolor=C["grey"], label="read as GRCh38"), Patch(facecolor=C["normal"], label="hg19 lifted")], fontsize=6, loc="upper right", ncol=1)
panel_label(ax, "d", dx=-0.42, dy=1.1); pd.DataFrame(srcD).to_csv(SD / "AdFigS1_D_assembly_audit.tsv", sep="\t", index=False)
# E ADAR expression QC
ax = fig.add_subplot(g2[0, 2]); srcE = []
for i, (coh, arms) in enumerate((("A549", ["A549_control", "A549_siADAR1"]), ("HEK293T", ["WT", "ADAR1KO"]))):
    for j, a in enumerate(arms):
        v = QC[(QC.cohort == coh) & (QC.arm == a)].cpm_ADAR
        x = i * 2.6 + j
        ax.scatter(np.full(len(v), x), v, s=10, color=CTRL if j == 0 else KD, edgecolor="white", lw=0.3, zorder=3); ax.plot([x - 0.25, x + 0.25], [v.mean()] * 2, color=C["ink"], lw=0.8)
        srcE += [{"cohort": coh, "arm": a, "cpm_ADAR": c} for c in v]
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["control", "siADAR1", "WT", "KO"], rotation=35, ha="right"); ax.set_ylabel("ADAR mRNA (CPM)"); ax.set_ylim(0, None)
ax.text(0.5, ax.get_ylim()[1] * 0.98, "A549", ha="center", fontsize=6, va="top"); ax.text(3.1, ax.get_ylim()[1] * 0.98, "HEK293T", ha="center", fontsize=6, va="top")
panel_label(ax, "e", dx=-0.45, dy=1.1); pd.DataFrame(srcE).to_csv(SD / "AdFigS1_E_adar_expression.tsv", sep="\t", index=False)
fs.save(fig, "AdFigS1_adar1_set_level")
