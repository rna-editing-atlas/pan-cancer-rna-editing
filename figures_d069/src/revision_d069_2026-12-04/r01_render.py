#!/usr/bin/env python3
"""D-069 PI-review revision: figure recomposition and readability (no analysis re-run; plotted values come from existing tables).

Builds on the D-068 renderer (src/figures_d068_2026-12-02/g01_render.py, read as text and unchanged on disk), which itself layers
D-065 (fx01_layout_fixes.py) + D-067 (i03 ADD list) + D-068 (label substitutions + typography pass). This file adds D-069
asserted substitutions to the same unchanged figure scripts.

Modes
  --mode d068 : the D-068 renderer unchanged (check: pixel-identical to results/figures_d068_2026-12-02)
  --mode d069 : d068 + D-069 substitutions -> results/figures_d069_2026-12-04

D-069 figure changes (each a substitution below; see docs/revision_d069_2026-12-04/figure_map.md)
  Fig. 6        recomposed around the direct robustness evidence: A (resampling), B (activity adjustment), C (technical choices),
                D (equal-sample-size concentration; was G). Stem D069Fig6_robustness.
  new Supp. Fig. ADARB1 and composition (was Fig. 6D, 6E and the exploratory GTEx panel 6F), drawn by the same q06 code from the
                same tables. Stem D069FigS_adarb1_composition. Source tables keep their names (RbFig6_D/E/F).
  Supp. Fig. ADAR1 perturbation (was Supp. Fig. 7): A = perturbation rows of the old panel A (testability/response),
                B = old panel D (ADAR mRNA). Binding enrichment (old B) and assembly audit (old C) removed from the figure
                (results kept in the ADAR1 table and in D-068). Stem D069FigS_adar_perturbation_qc.
  Supp. Fig. power/testability (was Supp. Fig. 10): A unchanged (minimum detectable effect at 80% power); B redrawn with the
                current candidate sets (LUAD decreases/increases in GSE87340 and GSE140343; pan-cancer candidates in validation
                set 1) from existing per-site validation tables; legacy cis/hub/rewiring rows removed. Stem D069FigS_power_testability.
  Supp. Fig. RNA context and RBP (was Supp. Fig. 14): old C, D, E kept as A, B, C; host-gene (A), microRNA (B) and clinical (F)
                panels removed from the figure (results kept in the functional table). Stem D069FigS_rna_context_rbp.
  Supp. Fig. 3E: x-axis labels carry the discovery patient-pair counts; legend names LUAD pair counts.
  Supp. Fig. 5B: "… + ADARB1" spelled out.
  Not rendered (removed from the active submission; D-068 files remain): Fig. 7 single-cell data (SCFig), representative
                increases (RevFig4), transcription-factor screen (TFFig), network rewiring (Figure7_network_negative_result).
  Fig. 7 is a new conceptual schematic drawn by r02_fig7_schematic.py.
"""
import argparse, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser(); ap.add_argument("--mode", choices=["d068", "d069"], required=True); ap.add_argument("--out", required=True)
ap.add_argument("--only", default="")
a = ap.parse_args()
D69_ON = a.mode == "d069"

g01 = (ROOT / "src/figures_d068_2026-12-02/g01_render.py").read_text()


def rep(t, x, y, label):
    assert t.count(x) == 1, f"{label}: {t.count(x)} matches for {x[:90]!r}"
    return t.replace(x, y)


# the D-068 renderer always runs in its d068 mode here; D-069 additions are injected into its text
g01 = rep(g01, 'ap.add_argument("--mode", choices=["baseline", "d068"], required=True)', 'ap.add_argument("--mode", choices=["baseline", "d068"], required=True)', "argparse")

if D69_ON:
    # ---------------------------------------------------------------- keep lists (stems copied from each run)
    g01 = rep(g01, """'        ["RbFig6_robustness", "SCFig_singlecell_evidence"], extra_globals='""",
              """'        ["D069Fig6_robustness", "D069FigS_adarb1_composition"], extra_globals='""", "keep fig6")
    g01 = rep(g01, """'        ["RevFigS_adjustment", "RevFig2_global_and_cancer_level", "RevFigS_catalogue", "RevFig4_representative_sites"])'""",
              """'        ["RevFigS_adjustment", "RevFig2_global_and_cancer_level", "RevFigS_catalogue"])'""", "keep rev")
    g01 = rep(g01, """'        ["ReFig4_activity_linked_increases", "ReFigS_adar1_cell_line_evidence"])'""",
              """'        ["ReFig4_activity_linked_increases", "D069FigS_adar_perturbation_qc"])'""", "keep fig5")
    g01 = rep(g01, '[], ["FigureS1_library_metrics", "FigureS5_power_testability"])', '[], ["FigureS1_library_metrics", "D069FigS_power_testability"])', "keep figs")
    g01 = rep(g01, "[], [\"D063FigS_functional\"])", "[], [\"D069FigS_rna_context_rbp\"])", "keep f03")
    # ---------------------------------------------------------------- Fig. 6 / new supplementary figure: appended to FIG6_EXTRA (after D-065, D-068)
    g01 = rep(g01, "\n\n# ------------------------------------------------------------------ figures the D-065 tool did not run",
              "\n    code = rep(code, \"]\\nSEG_EXTRA = [\", D69_FIG6 + \"]\\nSEG_EXTRA = [\")"
              "\n\n# ------------------------------------------------------------------ figures the D-065 tool did not run", "fig6 hook")

D69_FIG6 = r'''    # ---- D-069: Fig. 6 = A, B, C + old G (as D); old D, E, F -> new supplementary figure (same code, same tables)
    ('fig = figure(WIDTH, 200); outer = fig.add_gridspec(3, 1, hspace=0.62)\nr1 = outer[0].subgridspec(1, 3, wspace=0.62, width_ratios=[1, 1, 1.05]); r2 = outer[1].subgridspec(1, 2, wspace=0.95); r3 = outer[2].subgridspec(1, 2, wspace=0.42)',
     'fig = figure(WIDTH, 132); outer = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.75, left=0.10, right=0.975, top=0.95, bottom=0.07)\nr1 = [outer[0, 0], outer[0, 1], outer[1, 0]]; r3 = [None, outer[1, 1]]\n_fig6 = fig; figS = figure(WIDTH, 128); gS = figS.add_gridspec(2, 2, hspace=0.62, wspace=1.15, left=0.17, right=0.975, top=0.95, bottom=0.07); gS2 = gS[1, :].subgridspec(1, 2, width_ratios=[1.25, 1], wspace=0.3)'),
    ('ax = fig.add_subplot(r1[2]); panel_label(ax, "C", dx=-0.62)', 'ax = fig.add_subplot(r1[2]); panel_label(ax, "C", dx=-0.2)'),
    ('ax = fig.add_subplot(r2[0]); panel_label(ax, "D", dx=-0.42)', 'fig = figS\nax = fig.add_subplot(gS[0, 0]); panel_label(ax, "A", dx=-0.62)'),
    ('ax = fig.add_subplot(r2[1]); panel_label(ax, "E", dx=-0.62)', 'ax = fig.add_subplot(gS[0, 1]); panel_label(ax, "B", dx=-0.62)'),
    ('ax = fig.add_subplot(r3[0]); panel_label(ax, "F", dx=-0.12)', 'ax = fig.add_subplot(gS2[0]); panel_label(ax, "C", dx=-0.16)'),
    ('ax = fig.add_subplot(r3[1]); panel_label(ax, "G", dx=-0.12)', 'fs.save(figS, "D069FigS_adarb1_composition"); fig = _fig6\nax = fig.add_subplot(r3[1]); panel_label(ax, "D", dx=-0.16)'),
    ('fs.save(fig, "RbFig6_robustness")', 'fs.save(fig, "D069Fig6_robustness")'),
    ('ax.set_title("Decreases at equal sample size (100 subsamples)")', 'ax.set_title("Decreases at equal sample size")'),
    ('ax.set_title("ADARB1 versus composition, per patient"); ax.legend(loc="lower right", fontsize=6); despine(ax)',
     'ax.set_title("ADARB1 versus composition, per patient"); ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.25), ncol=2, fontsize=6); despine(ax)'),
'''

# ---------------------------------------------------------------- D-069 substitutions per run label (applied after the D-068 ones)
SUPP7 = r'''# ================================================================ Fig. S (ADAR1 perturbation: testability and knockdown quality) — D-069 recomposition
fig = figure(fs.WIDTH, 66)
g1 = fig.add_gridspec(1, 2, width_ratios=[1.9, 1], wspace=0.42, left=0.15, right=0.98, top=0.90, bottom=0.42)
S1 = E[E.set_S1]
PAIR = "pair_mean_below_0.05"
layers = [("A549 siADAR1", "a549_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"]),
          ("HEK293T ADAR1-KO", "hek_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"])]
CC = {"responder_decrease": C["tumor"], "adequately_measured_nonresponse": "#E3A6A7", "opposite_increase": C["normal"], "low_baseline": C["lgrey"], "inadequate_coverage": "#ECEFF1", "not_quantified": "white"}
LBL = {"responder_decrease": "decrease (FDR < 0.10)", "adequately_measured_nonresponse": "measured, not significant", "opposite_increase": "increase", "low_baseline": "mean of the two arms < 0.05",
       "inadequate_coverage": "< 2 libraries per arm with ≥10 reads", "not_quantified": "no reads"}
ax = fig.add_subplot(g1[0, 0]); srcA = []
for i, (nm, col, cats) in enumerate(layers):
    left = 0
    for c in cats:
        n = int((S1[col] == c).sum()); ax.barh(i, n, left=left, color=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", lw=0.3, height=0.6)
        if n >= 60: ax.text(left + n / 2, i, f"{n}", ha="center", va="center", fontsize=6, color="white" if CC[c] in (C["tumor"], C["normal"]) else C["ink"])
        left += n; srcA.append({"layer": nm, "category": PAIR if c == "low_baseline" else c, "n_replicated_increases": n})
ax.set_yticks(range(len(layers))); ax.set_yticklabels([l[0] for l in layers], fontsize=6); ax.set_ylim(1.6, -0.6); ax.set_xlim(0, len(S1)); ax.set_xlabel(f"Replicated pan-cancer increases (n = {len(S1):,})")
ax.set_title("Testability and response after ADAR1 depletion"); despine(ax)
fig.legend(handles=[Patch(facecolor=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", label=LBL[c]) for c in layers[0][2] if sum(int((S1[l[1]] == c).sum()) for l in layers) > 0], fontsize=6, ncol=2, loc="upper left", bbox_to_anchor=(0.02, 0.215), columnspacing=1.2, handlelength=1.0)
panel_label(ax, "a", dx=-0.27, dy=1.22); pd.DataFrame(srcA).to_csv(SD / "D069FigS_adar_perturbation_A_testability.tsv", sep="\t", index=False)
ax = fig.add_subplot(g1[0, 1]); srcE = []
for i, (coh, arms) in enumerate((("A549", ["A549_control", "A549_siADAR1"]), ("HEK293T", ["WT", "ADAR1KO"]))):
    for j, a in enumerate(arms):
        v = QC[(QC.cohort == coh) & (QC.arm == a)].cpm_ADAR; x = i * 2.6 + j
        ax.scatter(np.full(len(v), x), v, s=10, color=C["grey"] if j == 0 else C["tumor"], edgecolor="white", lw=0.3, zorder=3); ax.plot([x - 0.25, x + 0.25], [v.mean()] * 2, color=C["ink"], lw=0.8)
        srcE += [{"cohort": coh, "arm": a, "cpm_ADAR": c} for c in v]
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["control", "siADAR1", "WT", "KO"], rotation=35, ha="right"); ax.set_ylabel("ADAR mRNA (CPM)"); ax.set_ylim(0, 600)
ax.text(0.5, 585, "A549", ha="center", fontsize=6, va="top"); ax.text(3.1, 585, "HEK293T", ha="center", fontsize=6, va="top"); ax.set_title("ADAR1 knockdown and knockout"); despine(ax)
panel_label(ax, "b", dx=-0.55, dy=1.22); pd.DataFrame(srcE).to_csv(SD / "D069FigS_adar_perturbation_B_adar_expression.tsv", sep="\t", index=False)
fs.save(fig, "D069FigS_adar_perturbation_qc")
'''

SUPP10B = r'''ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
# D-069: testability of the manuscript's candidate sets in the independent validation cohorts (existing per-site tables; rule: >= 10 pairs
# with >= 20 reads in both samples, the cohort-level testability rule of the replication tests)
import pandas as _pd
_P = Path(__file__).resolve().parents[2]
_c2 = _pd.read_csv(_P / "results/revision_2026-11-18_followup/a01_validation_C2_primary.tsv.gz", sep="\t"); _l = _c2[(_c2.cancer == "LUAD") & (_c2.model == "M0")].set_index("site_id")
_v = _pd.read_csv(_P / "results/validation_gse140343_2026-11-23/GSE140343/V1_site_results.tsv.gz", sep="\t").set_index("site_id")
_c1 = _pd.read_csv(_P / "results/revision_2026-11-18_followup/a01_validation_C1_M0_primary.tsv.gz", sep="\t")
_rows = []
for _cls, _dirn, _nm in (("decrease", -1, "LUAD cancer-level decreases"), ("increase", 1, "LUAD cancer-level increases")):
    _a = _l[_l.direction == _dirn]; _b = _v[_v.candidate == _cls]; assert len(_a) == len(_b) and set(_a.index) == set(_b.index)
    _ta, _tb = _a.val_cohorts_testable > 0, (_b.val_cohorts_testable > 0).reindex(_a.index)
    _rows += [(_nm, "GSE87340 (VS1; 27 pairs)", int(_ta.sum()), len(_a)), (_nm, "GSE140343 (VS2; 49 pairs)", int(_tb.sum()), len(_a))]
    if _cls == "decrease": _rows.append((_nm, "Both LUAD cohorts", int((_ta & _tb).sum()), len(_a)))
_rows.append(("Pan-cancer candidates", "Any VS1 cohort", int((_c1.val_cohorts_testable > 0).sum()), len(_c1)))
for _k, _n in (("HNSC", 49), ("LUAD", 27), ("LIHC", 21), ("KIRC", 10)):
    _rows.append(("Pan-cancer candidates", f"{_k}* ({_n} pairs)", int(_c1[f"val_{_k}_effect"].notna().sum()), len(_c1)))
assert [r[2] for r in _rows] == [318, 481, 306, 174, 295, 2140, 1702, 1348, 1038, 622] and [r[3] for r in _rows][:6] == [591, 591, 591, 467, 467, 2656], _rows
_col = {"LUAD cancer-level decreases": C["normal"], "LUAD cancer-level increases": C["tumor"], "Pan-cancer candidates": C["grey"]}
_y, _yl, _ycur, _grp, _src = [], [], 0.0, None, []
for _g, _lab, _t, _n in _rows:
    if _g != _grp:
        if _grp is not None: _ycur += 0.3
        ax.text(-0.02, _ycur, f"{_g} (n = {_n:,})", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6, fontweight="bold"); _grp = _g; _ycur += 0.9
    ax.barh(_ycur, _t / _n, height=0.62, color=_col[_g], edgecolor="none"); ax.text(_t / _n + 0.015, _ycur, f"{_t:,}/{_n:,}", va="center", fontsize=6)
    _y.append(_ycur); _yl.append(_lab); _src.append({"candidate_set": _g, "cohort": _lab, "testable": _t, "candidates": _n, "fraction_testable": _t / _n}); _ycur += 1
ax.set_yticks(_y); ax.set_yticklabels(_yl, fontsize=6); ax.set_ylim(_ycur - 0.4, -0.6)
ax.set_xlim(0, 1.18); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xlabel("Fraction of candidates testable"); ax.set_title("Testability of the candidate sets"); despine(ax)
_pd.DataFrame(_src).to_csv(OUT / "source_data" / "D069FigS_power_testability_B.tsv", sep="\t", index=False)
save(fig, "D069FigS_power_testability")'''

SUPP14 = r'''fig = figure(WIDTH, 60)
gs = fig.add_gridspec(1, 3, wspace=1.15, left=0.16, right=0.98, top=0.86, bottom=0.2)
src = {}
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.85, dy=1.2)
src["C"] = rowplot(ax, [("P(paired), ±100 nt", pick("C", "R172", "ppaired_ref_100")), ("inverted Alu ≤2 kb", pick("C", "R172", "inverted_alu_2kb")), ("unpaired (plfold)", pick("C", "R172", "plfold_unpaired"))],
                   "value (R172)", "Predicted local RNA structure", xlim=(0, 1))
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.85, dy=1.2)
PR = pd.read_csv(D63 / "d01_per_rbp.tsv", sep="\t"); PR = PR[(PR.set == "R172") & (PR.fdr < 0.05)].sort_values("frac_set")
items = [("any RBP", pick("D", "R172", "any_rbp")), ("any RBP, Alu", pick("D", "R172", "any_rbp_Alu")), ("any RBP, non-Alu", pick("D", "R172", "any_rbp_nonAlu"))]
src["D"] = rowplot(ax, items, "fraction in eCLIP peak", "eCLIP peaks (K562, HepG2)", xlim=(0, 0.6))
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.55, dy=1.2)
y = np.arange(len(PR))
ax.barh(y + 0.18, PR.frac_set, height=0.36, color=C["val"], label="R172")
ax.barh(y - 0.18, PR.frac_matched, height=0.36, color=C["lgrey"], label="matched")
ax.set_yticks(y); ax.set_yticklabels(PR.rbp); ax.set_xlabel("fraction of sites in peak"); ax.set_title("Proteins, FDR < 0.05")
ax.legend(loc="lower right", frameon=False); despine(ax)
src["E"] = PR[["rbp", "n_set_overlap", "frac_set", "frac_matched", "p", "fdr", "log2cpm_LUAD_tumour", "log2cpm_LUAD_normal"]]
for k, df in src.items(): df.to_csv(_fs.OUT / "source_data" / f"D069FigS_rna_context_rbp_from_D063_{k}.tsv", sep="\t", index=False)
save(fig, "D069FigS_rna_context_rbp")'''

D69 = {
    "fig5": [  # Supplementary ADAR1 figure (r01_figures.py): replace the whole block (old A-D) by the D-069 composition
        ("@BLOCK:# ================================================================ Fig. S (ADAR1 cell-line evidence)|fs.save(fig, \"ReFigS_adar1_cell_line_evidence\")", SUPP7)],
    "figs": [
        ('ax.set_xticks(x); ax.set_xticklabels([f"{c}*\\n({n} pairs)" for c, n in npairs.items()])\nax.set_ylabel("minimum detectable effect\\n(80 % power, one-sided $\\\\alpha$ = 0.05)")',
         'ax.set_xticks(x); ax.set_xticklabels([f"{c}*\\n({n} pairs)" for c, n in npairs.items()])\nax.set_ylabel("Minimum detectable effect\\n(80% power, one-sided $\\\\alpha$ = 0.05)"); ax.set_title("Minimum detectable effect, VS1")'),
        ("fig = figure(WIDTH, 66); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.0], wspace=0.85)",
         "fig = figure(WIDTH, 72); gs = fig.add_gridspec(1, 2, width_ratios=[0.8, 1.0], wspace=1.05)"),
        ('@BLOCK:ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")\nSLAB|save(fig, "FigureS5_power_testability")', SUPP10B)],
    "f03": [("@BLOCK:fig = figure(WIDTH, 150)|save(fig, \"D063FigS_functional\")", SUPP14)],
    "fu": [  # Supplementary Fig. 3E: discovery patient pairs per comparison cancer (Table S1, complete pairs after QC); LUAD pair counts in the legend
        ('ax.set_xticks(xk); ax.set_xticklabels(xd.index, rotation=90, fontsize=6)',
         'ax.set_xticks(xk); ax.set_xticklabels([f"{c_} ({ {\'BRCA\': 14, \'HNSC\': 58, \'KIRC\': 11, \'LIHC\': 50, \'STAD\': 59, \'THCA\': 55}[c_]})" for c_ in xd.index], rotation=90, fontsize=6)'),
        ('label="LUAD discovery effect\\n(selected on)")', 'label="LUAD discovery effect\\n(58 pairs; selected on)")'),
        ('label="GSE87340 LUAD effect")', 'label="GSE87340 LUAD effect\\n(27 pairs)")'),
    ],
    "fig1": [('"LUAD: GSE40419 (57)", f"QC: PASS, {len(excl3)} excluded"]', '"LUAD: 58 (57 + 1) pairs", f"QC: PASS, {len(excl3)} excluded"]')],   # item 14: LUAD discovery = 58 pairs
    "rev": [('("… + ADARB1", "M5_primary+ADARB1", "PD5_dAEI+dADAR1+dADARB1+ddepth")', '("AEI + ADAR1\\n+ depth + ADARB1", "M5_primary+ADARB1", "PD5_dAEI+dADAR1+dADARB1+ddepth")'),
            ('f"{int(sg.sum())} of {len(dv):,}\\nsites,\\nFDR < 0.05"', 'f"{int(sg.sum())} of {len(dv):,} sites\\nat FDR < 0.05"'),
            # Supplementary adjustment figure E: equal marker sizes; category shown by colour, opacity and shape (D-069 item 11)
            ('ax.scatter(su.e_u, su.e_a, s=1.8, color=C["dependent"], alpha=0.35, lw=0, rasterized=True, label="unadjusted only"); ax.scatter(bo.e_u, bo.e_a, s=7, color=C["independent"], lw=0, label="also PR")',
             'ax.scatter(su.e_u, su.e_a, s=4, color=C["dependent"], alpha=0.3, lw=0, rasterized=True, label="unadjusted only"); ax.scatter(bo.e_u, bo.e_a, s=4, marker="D", color=C["independent"], edgecolor="white", lw=0.2, label="also PR")')],
}

if D69_ON:
    # the D-065 tool's sub() asserts single matches; @BLOCK entries replace the span from the first marker to the end of the second
    blockfn = r'''
def _d69_sub(code, pairs, label):
    for x, y in pairs:
        if x.startswith("@BLOCK:"):
            s, e = x[7:].split("|", 1); assert code.count(s) == 1 and code.count(e) == 1, (label, code.count(s), code.count(e), s[:60])
            i = code.index(s); j = code.index(e) + len(e); assert i < j; code = code[:i] + y + code[j:]
        else:
            assert code.count(x) == 1, f"{label}: {code.count(x)} matches for {x[:90]!r}"; code = code.replace(x, y)
    return code
'''
    g01 = rep(g01, "    if D68_ON and D68.get(label):\\n        code = sub(code, [(x, y) for x, y in D68[label]], label + \":d068\")\\n')",
              "    if D68_ON and D68.get(label):\\n        code = sub(code, [(x, y) for x, y in D68[label]], label + \":d068\")\\n    if D69.get(label):\\n        code = _d69_sub(code, D69[label], label + \":d069\")\\n')",
              "d69 hook")
    g01 = rep(g01, "code = rep(code, 'print(\"done\", a.mode, OUT)', '')", "code = rep(code, 'print(\"done\", a.mode, OUT)', '')\ncode = D69_BLOCKFN + code", "blockfn")
    g01 = rep(g01, '"D68": D68, "D68_ON": D68_ON})', '"D68": D68, "D68_ON": D68_ON, "D69": D69})', "exec globals")

sys.argv = [str(ROOT / "src/figures_d068_2026-12-02/g01_render.py"), "--mode", "d068", "--out", a.out] + (["--only", a.only] if a.only else [])
exec(compile(g01, f"r01:{a.mode}", "exec"), {"__file__": str(ROOT / "src/figures_d068_2026-12-02/g01_render.py"), "__name__": "__main__",
                                            "D69": D69 if D69_ON else {}, "D69_FIG6": D69_FIG6, "D69_BLOCKFN": blockfn if D69_ON else ""})
