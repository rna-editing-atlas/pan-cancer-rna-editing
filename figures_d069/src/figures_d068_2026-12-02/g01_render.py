#!/usr/bin/env python3
"""D-068 figure readability and cohort labelling (presentation only; no analysis, data or statistic changes).

Re-renders ALL 22 manuscript figures (main Figs 1-7, Supplementary Figs 1-15) from their unchanged source scripts.
Builds on the earlier presentation layers without editing them:
  D-065  src/figures_d065_2026-11-26/fx01_layout_fixes.py   (read as text; run(), sub() and its fix lists are reused)
  D-067  src/integration_d067_2026-11-30/i03_figure_fixes.py (its ADD list, extracted as text, is applied first)
  D-068  this file: (1) per-figure asserted substitutions (D68 below) and (2) a typography pass applied at save time.

Modes
  --mode baseline : D-065 + D-067 layers only, all 22 figures. Check: pixel-identical to the D-067 figure set.
  --mode d068     : baseline + D-068 substitutions + typography pass  -> results/figures_d068_2026-12-02
Outputs: <out>/<stem>.{pdf,png,svg}; every source-data table written by the scripts -> <out>/source_data/.
Original result folders are never written (each script's figure folder is redirected to a scratch folder).

Typography pass (D-068, applied to every figure just before it is written; the shared src/figures/figstyle.py is not edited):
  panel titles        8 pt regular -> 7 pt bold
  axis titles         8 pt         -> 6.5 pt regular
  tick labels, legend >6 pt        -> 6 pt (legend titles 6 pt bold)
  free annotations    >6.5 pt      -> 6 pt (data axes only; schematic axes with the axis switched off are left as drawn)
  panel letters (bold, >= 9 pt, one character) unchanged
"""
import argparse, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser(); ap.add_argument("--mode", choices=["baseline", "d068"], required=True); ap.add_argument("--out", required=True)
ap.add_argument("--only", default="")
a = ap.parse_args()
D68_ON = a.mode == "d068"

# ------------------------------------------------------------------ D-065 tool text + D-067 additions (as in i03)
code = (ROOT / "src/figures_d065_2026-11-26/fx01_layout_fixes.py").read_text()
i03 = (ROOT / "src/integration_d067_2026-11-30/i03_figure_fixes.py").read_text()
ns = {}; exec(i03[i03.index("ADD = ["):i03.index('\nif a.mode == "d067":')], ns)
for x, y in ns["ADD"]:
    assert code.count(x) == 1, x[:80]; code = code.replace(x, y)


def rep(c, x, y):
    assert c.count(x) == 1, f"framework: {c.count(x)} matches for {x[:80]!r}"
    return c.replace(x, y)


code = rep(code, 'prefix=f"d065_{label}_"', f'prefix=f"d068{a.mode[:1]}_{{label}}_"')
# D-068 substitutions per run label, applied after the D-065/D-067 fixes
code = rep(code, '    if FIXED:\n        code = sub(code, fixes, label + ":fixes")\n',
           '    if FIXED:\n        code = sub(code, fixes, label + ":fixes")\n    if D68_ON and D68.get(label):\n        code = sub(code, [(x, y) for x, y in D68[label]], label + ":d068")\n')
# copy every source-data table the script wrote (not only stem-prefixed ones)
code = rep(code, '        for f in (scr / "source_data").glob(f"*"):\n            if f.name.startswith(stem) or any(f.name.startswith(p) for p in KEEP_SD.get(stem, [])):\n                shutil.copyfile(f, OUT / "source_data" / f.name)\n',
           '    for f in (scr / "source_data").glob("*"):\n        if f.is_file():\n            shutil.copyfile(f, OUT / "source_data" / f.name)\n')
# figures kept from the scripts the D-065 tool already runs (the other manuscript figures they draw)
code = rep(code, '        ["RbFig6_robustness"], extra_globals=', '        ["RbFig6_robustness", "SCFig_singlecell_evidence"], extra_globals=')
code = rep(code, '        ["FuFig3_reproducible_changes", "FuFigS_luad_checks"])', '        ["FuFig3_reproducible_changes", "FuFigS_luad_checks", "FuFig5_luad_decreases", "FuFigS_cohort_dependence"])')
code = rep(code, '        ["RevFigS_adjustment"])', '        ["RevFigS_adjustment", "RevFig2_global_and_cancer_level", "RevFigS_catalogue", "RevFig4_representative_sites"])')
code = rep(code, '        ["ReFig4_activity_linked_increases"])', '        ["ReFig4_activity_linked_increases", "ReFigS_adar1_cell_line_evidence"])')
code = rep(code, 'print("done", a.mode, OUT)', '')
# Supplementary Fig. 15 script hardcodes results/figures/source_data (rewrote identical tables in D-065 and in the first D-068 runs) -> scratch
code = rep(code, 'run("f7", "src/figures/fig7_network_negative.py", [FIGSTYLE_REDIRECT],', 'run("f7", "src/figures/fig7_network_negative.py", [FIGSTYLE_REDIRECT, (\'out = REPO / "results/figures/source_data"\', \'out = Path("@SCR@") / "source_data"\')],')
# Fig. 6 (RbFig6) is q06 code executed inside s03; its D-068 cohort labels go into the D-065 FIG6_EXTRA list (applied to that code)
if D68_ON:
    code = rep(code, "FIG6_EXTRA = [\n",
               "FIG6_EXTRA = [\n"
               "    # D-068 Fig. 6A/6E: cohort named (validation set 1 LUAD = GSE87340; LUAD discovery 58 pairs)\n"
               "    ('ax.set_xlabel(\"Validation pairs\")', 'ax.set_xlabel(\"GSE87340 pairs in subset\")'),\n"
               "    ('label=st if y0 == yy[0] else None)', 'label={\"discovery\": \"LUAD discovery (58 pairs)\", \"validation\": \"GSE87340 (27 pairs)\"}[st] if y0 == yy[0] else None)'),\n")
    code = rep(code, "SEG_EXTRA = [", "SEG_EXTRA = [\n    # D-068 Supplementary Fig. 6B: validation = validation set 1\n    ('color=C[\"val\"], edgecolor=\"none\", label=\"validation\")', 'color=C[\"val\"], edgecolor=\"none\", label=\"validation set 1\")'),")


# ------------------------------------------------------------------ figures the D-065 tool did not run
EXTRA_RUNS = r'''
if want("fig1"):
    run("fig1", "src/manuscript_d063/fig1_design_d063.py",
        [('_fs.OUT = REPO / "results/manuscript_d063/figures"', '_fs.OUT = Path("@SCR@")')], [], ["D063Fig1_design_and_quality"])
if want("figs"):
    run("figs", "src/figures/figS_supplementary.py", [FIGSTYLE_REDIRECT], [], ["FigureS1_library_metrics", "FigureS5_power_testability"])
if want("n07"):
    run("n07", "src/novelty_d062_2026-11-26/n07_figure_robustness.py", [('FIG = R / "figures"', 'FIG = Path("@SCR@")')], [], ["D062_FigS_technical_robustness"])
if want("f07"):
    run("f07", "src/final_2026-11-22/f07_figure_tf.py", [('FIG = R / "figures"', 'FIG = Path("@SCR@")')], [], ["TFFig_regulator_screen"])
if want("f03"):
    run("f03", "src/functional_d063_2026-11-26/f03_figure.py",
        [('_fs.OUT = ROOT / "results/functional_d063_2026-11-26/figures"', '_fs.OUT = Path("@SCR@")')], [], ["D063FigS_functional"])
print("done", a.mode, OUT)
'''
code += EXTRA_RUNS

# ------------------------------------------------------------------ D-068 per-figure substitutions (label -> pairs)
D68 = {
    # Fig. 2 (RevFig2) and Supplementary Fig. 12 (RevFig4) are drawn by src/revision_2026-11-18/f01_figures.py ("rev" run)
    "rev": [
        # 2B: the legend sat inside the axes beside the bars and read as data -> outside, below the axis title, framed
        ('ax.legend(loc="lower left", bbox_to_anchor=(-0.03, 0.08)); ax.invert_yaxis(); despine(ax)',
         'ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, frameon=True, edgecolor=C["grey"], fancybox=False, borderpad=0.35, columnspacing=1.2, handlelength=1.0); ax.invert_yaxis(); despine(ax)'),
        # 2C: the legend box covered the top of the tallest bar (HNSC) -> y range extended above the data; ticks unchanged
        ('ax.set_yscale("log"); ax.set_ylim(0.8, 20000); ax.set_xticks(x)', 'ax.set_yscale("log"); ax.set_ylim(0.8, 3e5); ax.set_yticks([1, 10, 100, 1000, 10000]); ax.set_xticks(x)'),
        ('ax.set_ylabel("Sites, per-cancer FDR < 0.05"); ax.set_title("Cancer-level site changes (sites tested in brackets)")',
         'ax.set_ylabel("Sites, per-cancer FDR < 0.05"); ax.set_title("Cancer-level site changes, discovery (sites tested)")'),
        # 2D: asterisk = validation set 1
        ('ax.set_title("ADAR expression change (* validation)")', 'ax.set_title("ADAR expression change (* validation set 1)")'),
        # 2A, 2B: discovery cancers
        ('ax.set_title("Global editing activity, tumour vs matched normal")', 'ax.set_title("Global editing activity, discovery set")'),
        # Supplementary Fig. 12 (representative sites): validation = validation set 1
        ('label="Discovery"), Line2D([], [], color=C["val"], marker="o", ls="", ms=3, label="Validation")], fontsize=6, loc="lower right")',
         'label="Discovery set"), Line2D([], [], color=C["val"], marker="o", ls="", ms=3, label="Validation set 1")], fontsize=6, loc="lower right")'),
        # Supplementary Fig. 12: printed caption names the sets
        ('charcoal, discovery; violet with *, validation; pairs in brackets.', 'charcoal, discovery set; violet with *, validation set 1; pairs in brackets.'),
    ],
    # Fig. 3 (FuFig5) is drawn by src/revision_2026-11-18_followup/f01_figures_fu.py ("fu" run)
    "fu": [
        # 3A: legend covered points in the upper-left quadrant -> empty lower-right corner; validation axis named by cohort
        ('ax.set_xlim(-2, 2); ax.set_ylim(-2.6, 2.6); ax.set_xlabel("LUAD discovery effect (logit)"); ax.set_ylabel("LUAD validation\\neffect (logit)"); ax.set_title("LUAD cancer-level sites")\nax.legend(loc="upper left", markerscale=2.5, fontsize=6); despine(ax)',
         'ax.set_xlim(-2, 2); ax.set_ylim(-2.6, 3.7); ax.set_yticks([-2, 0, 2]); ax.set_xlabel("LUAD discovery effect (logit)"); ax.set_ylabel("GSE87340 LUAD\\neffect (logit)"); ax.set_title("Sites testable in GSE87340")\nax.legend(loc="upper left", markerscale=2.5, fontsize=6, borderaxespad=0.2, handletextpad=0.2, labelspacing=0.3, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0); despine(ax)'),
        # 3A: the zero reference line stops below the legend (y range was extended for the legend; no data above y = 2)
        ('ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")\nax.set_xlim(-2, 2); ax.set_ylim(-2.6, 3.7)',
         'ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, ymax=(2.3 + 2.6) / 6.3, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")\nax.set_xlim(-2, 2); ax.set_ylim(-2.6, 3.7)'),
        ('ax.set_ylabel("Replicated / testable"); ax.set_title("Validation by model (LUAD)")', 'ax.set_ylabel("Replicated / testable"); ax.set_title("Validation by model (GSE87340)")'),
        # 3D: cohort names and pair counts
        ('label=f"{st.capitalize()} ({len(cs)}; ρ = {r_:.2f})")', 'label=f"{ {\'discovery\': \'LUAD discovery\', \'validation\': \'GSE87340\'}[st]} ({len(cs)} pairs; ρ = {r_:.2f})")'),
        # Supplementary Fig. 3 (FuFigS_luad_checks): LUAD subsets named by cohort
        ('label=f"{st.capitalize()} ({int((cs.frac_decreasing > 0.5).sum())}/{len(cs)} > 0.5)")', 'label=f"{ {\'discovery\': \'LUAD discovery\', \'validation\': \'GSE87340\'}[st]} ({int((cs.frac_decreasing > 0.5).sum())}/{len(cs)} > 0.5)")'),
        ('width=0.36, color=col, label=st.capitalize()); ax.errorbar(', 'width=0.36, color=col, label={\'discovery\': \'LUAD discovery\', \'validation\': \'GSE87340\'}[st]); ax.errorbar('),
        ('label=f"{st.capitalize()} (ρ = {stats.spearmanr(cs.d_endothelial, cs.d_ADARB1)[0]:.2f})")', 'label=f"{ {\'discovery\': \'LUAD discovery\', \'validation\': \'GSE87340\'}[st]} (ρ = {stats.spearmanr(cs.d_endothelial, cs.d_ADARB1)[0]:.2f})")'),
        ('label="LUAD* validation effect")', 'label="GSE87340 LUAD effect")'),
        # 3H: tick labels name the cohort subset and its pair count (source-data group labels unchanged)
        ('ax.set_xticks(range(3)); ax.set_xticklabels(["LUAD\\ndiscovery", "LUAD*\\nvalidation", "LUSC\\n(7 pairs)"], fontsize=6)',
         'ax.set_xticks(range(3)); ax.set_xticklabels([f"Discovery\\nLUAD ({int((PPm.set == \'discovery\').sum())})", f"GSE87340\\nLUAD ({int((PPm.set == \'validation\').sum())})", f"Discovery\\nLUSC ({len(lus)})"], fontsize=6)'),
    ],
    # Fig. 5 (ReFig4) is drawn by src/restructure_2026-11-20/r01_figures.py ("fig5" run); applied after the D-065/D-067 fixes
    "fig5": [
        # 5A: categories were encoded by point size (2/3/6) -> comparable sizes; LUAD cancer-level decreases as triangles;
        #     drawing order unchanged (increases, LUAD decreases, pan-cancer decreases on top); source-data class names unchanged
        ('for nm, s_, col, sz in (("Pan-cancer increases", C1[up], C["pos"], 2), ("LUAD decreases", Ld, C["normal"], 3), ("Pan-cancer decreases", C1[~up], C["ink"], 6)):\n'
         '    ax.scatter(s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1, s=sz, c=col, alpha=0.5 if sz < 5 else 0.9, lw=0, rasterized=True, label=f"{nm} ({len(s_):,})")',
         'for nm, s_, col, mk, al in (("Pan-cancer increases", C1[up], C["pos"], "o", 0.45), ("LUAD decreases", Ld, C["normal"], "^", 0.6), ("Pan-cancer decreases", C1[~up], C["ink"], "o", 0.9)):\n'
         '    ax.scatter(s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1, s=4.5 if mk == "o" else 6.5, marker=mk, c=col, alpha=al, lw=0, rasterized=True, label=f"{ {\'LUAD decreases\': \'LUAD cancer-level decreases\'}.get(nm, nm)} ({len(s_):,})")'),
        ('ax.legend(loc="lower left", markerscale=3, fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderaxespad=0.2); despine(ax)\npd.DataFrame(srcA)',
         'ax.legend(loc="lower left", markerscale=2.2, fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderaxespad=0.2); despine(ax)\npd.DataFrame(srcA)'),
        # 5B: same marker meaning and comparable sizes as A (circles; increases red, pan-cancer decreases charcoal on top)
        ('s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="pan-cancer increases")', 's=4.5, c=C["pos"], alpha=0.4, lw=0, rasterized=True, label="pan-cancer increases")'),
        ('s=5, c=C["ink"], lw=0, label="pan-cancer decreases")', 's=4.5, c=C["ink"], alpha=0.9, lw=0, label="pan-cancer decreases")'),
        ('ax.legend(loc="lower left", fontsize=6, markerscale=3); despine(ax)', 'ax.legend(loc="lower left", fontsize=6, markerscale=2.2); despine(ax)'),
    ],
    # Fig. 4 (V2Fig4): the discovery effect is the LUAD discovery effect of the frozen LUAD candidates
    "fig4": [('ax.set_xlabel("Discovery effect (Δlogit)")', 'ax.set_xlabel("LUAD discovery effect (Δlogit)")')],
    # Supplementary Figs 1 and 10 (src/figures/figS_supplementary.py)
    "figs": [
        ('ax.set_xticks([1, 2]); ax.set_xticklabels([f"discovery\\n(n = {len(parts[0])})", f"validation\\n(n = {len(parts[1])})"])',
         'ax.set_xticks([1, 2]); ax.set_xticklabels([f"Discovery\\n({len(parts[0])})", f"Validation\\nset 1 ({len(parts[1])})"])'),
        ('ax.set_xticks(x); ax.set_xticklabels([f"{c}\\n(n = {n})" for c, n in npairs.items()])', 'ax.set_xticks(x); ax.set_xticklabels([f"{c}*\\n({n} pairs)" for c, n in npairs.items()])'),
        ('ax.set_xlabel("fraction of candidates testable in validation"); despine(ax)', 'ax.set_xlabel("fraction of candidates testable in validation set 1"); despine(ax)'),
    ],
    # Supplementary Fig. 11 (src/figures/fig4_replication.py)
    "f4": [
        ('f"validation\\n(4 cancers;', 'f"validation set 1\\n(4 cancers;'),
        ('markersize=3, label="discovery"),', 'markersize=3, label="discovery set"),'),
        ('markersize=3, label="validation")],', 'markersize=3, label="validation set 1")],'),
    ],
    # Fig. 1 (D063Fig1)
    "fig1": [
        ('"LUAD: GSE40419", f"QC: PASS, {len(excl3)} excluded"]', '"LUAD: GSE40419 (57)", f"QC: PASS, {len(excl3)} excluded"]'),
        ('"LUAD: 27 pairs", "QC: PASS, 0 excluded"]', '"LUAD: GSE87340 (27)", "QC: PASS, 0 excluded"]'),
        ('"left bar: discovery\\nright bar: validation"', '"left bar: discovery\\nright bar:\\nvalidation set 1"'),
        ('ax.set_xticklabels([f"discovery\\n(n = {len(parts[0])})", f"validation\\n(n = {len(parts[1])})"])',
         'ax.set_xticklabels([f"Discovery\\n({len(parts[0])})", f"Validation\\nset 1 ({len(parts[1])})"])'),
    ],
}
# ------------------------------------------------------------------ typography pass (D-068 only)
if D68_ON:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.figure as mfig, matplotlib.text as mtext
    _orig_savefig = mfig.Figure.savefig
    T_TITLE, T_AXIS, T_TICK, T_ANN = 7.0, 6.5, 6.0, 6.0

    def _is_letter(t):
        s = t.get_text().strip()
        return len(s) == 1 and s.isalpha() and t.get_fontsize() >= 9 and str(t.get_fontweight()) in ("bold", "700", "heavy")

    def harmonise(fig):
        for ax in fig.axes:
            for t in (ax.title, getattr(ax, "_left_title", None), getattr(ax, "_right_title", None)):
                if t is not None and t.get_text().strip():
                    t.set_fontsize(min(t.get_fontsize(), T_TITLE)); t.set_fontweight("bold")
            for t in (ax.xaxis.label, ax.yaxis.label):
                if t.get_fontsize() > T_AXIS: t.set_fontsize(T_AXIS)
            for t in ax.get_xticklabels() + ax.get_yticklabels():
                if t.get_fontsize() > T_TICK: t.set_fontsize(T_TICK)
            for axis in (ax.xaxis, ax.yaxis):
                if any(t.get_fontsize() > T_TICK for t in axis.get_ticklabels()):
                    axis.set_tick_params(labelsize=T_TICK)
            legs = [ax.get_legend()] if ax.get_legend() is not None else []
            for lg in legs:
                for t in lg.get_texts():
                    if t.get_fontsize() > T_TICK: t.set_fontsize(T_TICK)
                if lg.get_title().get_text():
                    lg.get_title().set_fontsize(T_TICK); lg.get_title().set_fontweight("bold")
            if ax.axison:
                for t in ax.texts:
                    if not _is_letter(t) and t.get_fontsize() > 6.5: t.set_fontsize(T_ANN)
        for lg in fig.legends:
            for t in lg.get_texts():
                if t.get_fontsize() > T_TICK: t.set_fontsize(T_TICK)
        for t in fig.texts:
            if not _is_letter(t) and t.get_fontsize() > T_TITLE: t.set_fontsize(T_TITLE); t.set_fontweight("bold")

    def savefig(self, *args, **kw):
        harmonise(self)
        return _orig_savefig(self, *args, **kw)
    mfig.Figure.savefig = savefig

sys.argv = [str(ROOT / "src/figures_d065_2026-11-26/fx01_layout_fixes.py"), "--mode", "fixed", "--out", a.out] + (["--only", a.only] if a.only else [])
exec(compile(code, f"g01:{a.mode}", "exec"), {"__file__": str(ROOT / "src/figures_d065_2026-11-26/fx01_layout_fixes.py"), "__name__": "__main__", "D68": D68, "D68_ON": D68_ON})
