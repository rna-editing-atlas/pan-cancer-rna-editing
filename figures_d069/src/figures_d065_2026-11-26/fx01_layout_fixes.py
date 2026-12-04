#!/usr/bin/env python3
"""D-065 figure-presentation corrections (no analysis change). Each affected figure is regenerated from its unchanged source
script by asserted text substitutions and executed with its output redirected:
  --mode baseline : redirection only (reproduces the approved figure; reference for the before/after comparison)
  --mode fixed    : redirection + layout corrections (overlaps, label placement, legend placement)
Output: <out>/<figure>.{pdf,png,svg} and <out>/source_data/<figure>* . Original figure folders are never written.
Usage: fx01_layout_fixes.py --mode fixed --out results/figures_d065_2026-11-26"""
import argparse, shutil, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser(); ap.add_argument("--mode", choices=["baseline", "fixed"], required=True); ap.add_argument("--out", required=True)
ap.add_argument("--only", default="")
a = ap.parse_args(); OUT = (ROOT / a.out) if not a.out.startswith("/") else Path(a.out); (OUT / "source_data").mkdir(parents=True, exist_ok=True)
FIXED = a.mode == "fixed"


def sub(code, pairs, label):
    for x, y in pairs:
        n = code.count(x)
        assert n == 1, f"{label}: {n} matches for {x[:90]!r}"
        code = code.replace(x, y)
    return code


def run(label, script, redirect, fixes, keep, argv=None, extra_globals=None):
    """Execute `script` (text from the unchanged file) in a scratch folder; copy the kept figures and their source data to OUT."""
    scr = Path(tempfile.mkdtemp(prefix=f"d065_{label}_", dir=__import__("os").environ.get("EDITING_SCRATCH") or None))
    (scr / "source_data").mkdir(exist_ok=True)
    path = ROOT / script
    code = path.read_text()
    code = sub(code, [(x, y.replace("@SCR@", str(scr))) for x, y in redirect], label + ":redirect")
    if FIXED:
        code = sub(code, fixes, label + ":fixes")
    old = sys.argv; sys.argv = [str(path)] + (argv or [])
    g = {"__file__": str(path), "__name__": "__d065__"}; g.update(extra_globals or {})
    import matplotlib.pyplot as plt
    try:
        exec(compile(code, f"d065:{label}", "exec"), g)
    finally:
        sys.argv = old; plt.close("all")
    for stem in keep:
        for ext in ("pdf", "png", "svg"):
            shutil.copyfile(scr / f"{stem}.{ext}", OUT / f"{stem}.{ext}")
        for f in (scr / "source_data").glob(f"*"):
            if f.name.startswith(stem) or any(f.name.startswith(p) for p in KEEP_SD.get(stem, [])):
                shutil.copyfile(f, OUT / "source_data" / f.name)
    print(label, "->", keep, "from", scr)


KEEP_SD = {"Figure4_independent_replication": ["Fig4"], "Figure7_network_negative_result": ["Fig7"], "FuFig3_reproducible_changes": ["FuFig3"],
           "FuFigS_luad_checks": ["FuFigS_luad"], "RevFigS_adjustment": ["RevFigS_adj"]}
SEL = set(a.only.split(",")) if a.only else None
def want(x): return SEL is None or x in SEL

# --------------------------------------------------------------------------- main Fig. 4 (V2Fig4_second_cohort), panel B
if want("fig4"):
    run("fig4", "src/validation_gse140343_2026-11-23/v02_figure.py",
        [('FIG = R / "figures"', 'FIG = Path("@SCR@")')],
        [  # B: the legend text "not replicated" ran into the vertical zero line -> opaque legend background in the empty corner
         ('          loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1, frameon=False)   # empty corner (x < 0, y > 1.3)',
          '          loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderpad=0.2)   # D-065: opaque, empty corner')],
        ["V2Fig4_second_cohort"])

# --------------------------------------------------------------------------- main Fig. 5 (ReFig4_activity_linked_increases), panel A
if want("fig5"):
    run("fig5", "src/restructure_2026-11-20/r01_figures.py",
        [('FIG = OUT / "figures"', 'FIG = Path("@SCR@")')],
        [  # A: legend overlapped data points and the zero line -> extend the empty lower y range and place the legend there, opaque
         ('ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-0.8, 0.9)',
          'ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-1.25, 0.9); ax.set_yticks([-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8])'),
         ('ax.legend(loc="lower left", markerscale=3, fontsize=6, framealpha=0.85); despine(ax)\npd.DataFrame(srcA)',
          'ax.legend(loc="lower left", markerscale=3, fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderaxespad=0.2); despine(ax)\npd.DataFrame(srcA)')],
        ["ReFig4_activity_linked_increases"])

# --------------------------------------------------------------------------- main Fig. 6 (RbFig6_robustness) + Supplementary adjustment audit
COLUMN = r'''
def _column_labels(ax, pts, labs, ests):
    """D-065: covariate-set letters in two label columns (PR left, PD right) joined to their points by thin leader lines;
    replaces the crowded in-place letters. Same letters, same points."""
    for est, xcol in (("PR", 0.69), ("PD", 1.29)):
        idx = [i for i, e in enumerate(ests) if e == est]
        idx.sort(key=lambda i: pts[i][1])
        ys = np.linspace(0.14, 0.70, len(idx))
        for yy, i in zip(ys, idx):
            ax.annotate(labs[i], xy=pts[i], xytext=(xcol, yy), textcoords="data", fontsize=6, color=C["ink"], ha="center", va="center", zorder=5,
                        bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none"),
                        arrowprops=dict(arrowstyle="-", lw=0.35, color=C["grey"], shrinkA=0.5, shrinkB=2.5, zorder=2))
'''
FIG6_EXTRA = [
    ('_pts, _labs = [], []\nfor est, mk in (("PD", "D"), ("PR", "o")):', '_pts, _labs, _est = [], [], []\nfor est, mk in (("PD", "D"), ("PR", "o")):'),
    ('_pts.append((r.median_retention_decreases, r.replicated_decreases / 318)); _labs.append(lab[r.covariates])',
     '_pts.append((r.median_retention_decreases, r.replicated_decreases / 318)); _labs.append(lab[r.covariates]); _est.append(est)'),
    ('ax.set_title("Activity adjustment"); _place_labels(ax, _pts, _labs)', 'ax.set_title("Activity adjustment"); _column_labels(ax, _pts, _labs, _est)'),
    ('ax.set_xlim(0.3, 1.25); ax.set_ylim(0, 1.45)', 'ax.set_xlim(0.3, 1.38); ax.set_ylim(0, 1.45); ax.set_xticks([0.4, 0.6, 0.8, 1.0, 1.2])'),
    # D: count labels further right of the dashed 1.0 line
    ('ax.text(max(r.replicated_decreases / 318, r.median_retention_decreases, 1.0) + 0.03, yy,', 'ax.text(max(r.replicated_decreases / 318, r.median_retention_decreases, 1.0) + 0.09, yy,'),
    # E: legend clear of the lowest error bars (empty x range beyond 1.0)
    ('ax.set_yticklabels([r[2] for r in rows], fontsize=6); ax.set_xlim(-0.75, 1.0)', 'ax.set_yticklabels([r[2] for r in rows], fontsize=6); ax.set_xlim(-0.75, 1.5); ax.set_xticks([-0.5, 0, 0.5, 1.0])'),
    # F: legend started left of the y axis -> anchored inside the axes from the left, tighter columns
    ('ax.legend(handles=[Patch(facecolor=c, alpha=0.75, label=l) for _, c, l in grp], loc="upper right", fontsize=6, ncol=3); despine(ax)',
     'ax.legend(handles=[Patch(facecolor=c, alpha=0.75, label=l) for _, c, l in grp], loc="upper left", bbox_to_anchor=(0.01, 1.0), fontsize=6, ncol=3, columnspacing=0.9, handlelength=1.0, handletextpad=0.4); despine(ax)'),
]
SEG_EXTRA = [  # Supplementary adjustment-audit figure (panel B labels touched panel A; panel C null labels overlapped the coloured bars)
    ('ax.bar(xx - 0.2, NUL.observed_fdr05, width=0.4,', 'ax.bar(xx - 0.2, NUL.observed_fdr05, width=0.34,'),
    ('ax.bar(xx + 0.2, np.maximum(NUL.null_max, 0.5), width=0.4,', 'ax.bar(xx + 0.2, np.maximum(NUL.null_max, 0.5), width=0.34,'),
    ('fig = figure(WIDTH, 70); gs = fig.add_gridspec(1, 3, wspace=0.55)', 'fig = figure(WIDTH, 70); gs = fig.add_gridspec(1, 3, wspace=0.8)'),
    ('ax.text(i + 0.2, max(r_.null_max, 0.5) * 1.2, f"max {int(r_.null_max)}\\nmean {r_.null_mean_fdr05:.1f}", ha="center", fontsize=6)',
     'ax.text(i + 0.3, max(r_.null_max, 0.5) * 1.25, f"max {int(r_.null_max)}\\nmean {r_.null_mean_fdr05:.1f}", ha="center", fontsize=6, linespacing=1.0)'),
]
if want("fig6"):
    s03 = (ROOT / "src/submission_rnabiology/s03_figures.py").read_text()
    s03_redirect = [('OUTFIG = ROOT / "results/submission_rnabiology_2026-11-22/figures"', 'OUTFIG = Path("@SCR@")')]
    s03_fix = [
        ('code = head + REPEL + main', 'code = head + REPEL + COLUMN + main'),
        ('exec(compile(code, "s03:RbFig6", "exec")', 'for _a, _b in FIG6_EXTRA:\n    assert code.count(_a) == 1, _a[:70]; code = code.replace(_a, _b)\nexec(compile(code, "s03:RbFig6", "exec")'),
        ('exec(compile(code, "s03:RbFig6", "exec"), {"__file__": str(ROOT / "src/luad_robustness_2026-11-20/q06_figures.py"), "OUTFIG": OUTFIG, "__name__": "__s03__"})',
         'exec(compile(code, "s03:RbFig6", "exec"), {"__file__": str(ROOT / "src/luad_robustness_2026-11-20/q06_figures.py"), "OUTFIG": OUTFIG, "__name__": "__s03__", "SEG_EXTRA": SEG_EXTRA})'),
    ]
    run("fig6", "src/submission_rnabiology/s03_figures.py", s03_redirect, s03_fix,
        ["RbFig6_robustness"], extra_globals={"COLUMN": COLUMN, "FIG6_EXTRA": FIG6_EXTRA, "SEG_EXTRA": SEG_EXTRA})

# --------------------------------------------------------------------------- Supplementary adjustment audit (6): produced by q06 itself
if want("audit"):
    run("audit", "src/luad_robustness_2026-11-20/q06_figures.py",
        [('FIG = R / "figures"', 'FIG = Path("@SCR@")')],
        [('exec(seg, {"pd": pd', 'for _a, _b in SEG_EXTRA:\n    assert seg.count(_a) == 1, _a[:60]; seg = seg.replace(_a, _b)\nexec(seg, {"pd": pd')],
        ["RbFigS_adjustment_audit_corrected"], extra_globals={"SEG_EXTRA": SEG_EXTRA})

# --------------------------------------------------------------------------- Supplementary FuFig3 (8) and FuFigS_luad_checks (3)
if want("fu"):
    run("fu", "src/revision_2026-11-18_followup/f01_figures_fu.py",
        [('FIG = OUT / "figures"', 'FIG = Path("@SCR@")'), ('open(OUT / "f01_log.json", "w")', 'open(FIG / "f01_log.json", "w")')],
        [  # FuFig3 A: annotation crossed the vertical zero line -> line break keeps it left of the line
         ('ax.set_title("Discovery, coloured by validation"); ax.text(0.03, 0.98, f"{int((d.q < 0.05).sum()):,} of {len(d):,} sites,\\nFDR < 0.05", transform=ax.transAxes, va="top", fontsize=6)',
          'ax.set_title("Discovery, coloured by validation"); ax.text(0.03, 0.98, f"{int((d.q < 0.05).sum()):,} of\\n{len(d):,}\\nsites,\\nFDR < 0.05", transform=ax.transAxes, va="top", fontsize=6)'),
         # FuFig3 D: count annotation started on the y axis -> two lines, centred
         ('ax.text(0.5, yi + 0.36, f"{tt.isin(REP_SET).sum():,}/{len(tt):,} testable replicated", ha="center", va="bottom", fontsize=6)',
          'ax.text(0.5, yi + 0.34, f"{tt.isin(REP_SET).sum():,}/{len(tt):,} testable\\nreplicated", ha="center", va="bottom", fontsize=6, linespacing=1.0)'),
         # FuFig3 E: legend sat on the y axis and touched the rotated count labels -> more headroom, legend moved right
         ('ax.set_ylim(0, 5200); ax.set_yticks([0, 1000, 2000]); ax.set_title("Validation cohorts used"); ax.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.1, 1.04), handlelength=1.2, labelspacing=0.2); despine(ax)',
          'ax.set_ylim(0, 6300); ax.set_yticks([0, 1000, 2000]); ax.set_title("Validation cohorts used"); ax.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.16, 1.04), handlelength=1.2, labelspacing=0.2); despine(ax)'),
         # FuFigS_luad_checks A: dotted 0.5 line ran through the legend text -> opaque legend background (no data under it)
         ('candidates lower in tumour"); ax.set_ylabel("Patients"); ax.set_title("Per-patient consistency"); ax.legend(fontsize=6, loc="upper left"); despine(ax)',
          'candidates lower in tumour"); ax.set_ylabel("Patients"); ax.set_title("Per-patient consistency"); ax.legend(fontsize=6, loc="upper left", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0); despine(ax)')],
        ["FuFig3_reproducible_changes", "FuFigS_luad_checks"])

# --------------------------------------------------------------------------- Supplementary RevFigS_adjustment (5), panel A
if want("rev"):
    run("rev", "src/revision_2026-11-18/f01_figures.py",
        [('FIG = OUT / "figures"', 'FIG = Path("@SCR@")')],
        [('ax.text(0.03, 0.97, f"{int(sg.sum())} of {len(dv):,}\\nsites, FDR < 0.05", transform=ax.transAxes, va="top", fontsize=6); despine(ax)',
          'ax.text(0.03, 0.97, f"{int(sg.sum())} of {len(dv):,}\\nsites,\\nFDR < 0.05", transform=ax.transAxes, va="top", fontsize=6); despine(ax)')],
        ["RevFigS_adjustment"])

# --------------------------------------------------------------------------- Supplementary Figure4_independent_replication (11), panel D
FIGSTYLE_REDIRECT = ('from figstyle import *', 'from figstyle import *\nimport figstyle as _fs\n_fs.OUT = Path("@SCR@"); OUT = _fs.OUT')
if want("f4"):
    run("f4", "src/figures/fig4_replication.py", [FIGSTYLE_REDIRECT],
        [('          loc="upper left", bbox_to_anchor=(-0.03, 1.03), fontsize=6)\ndespine(ax)\n\nsave(fig, "Figure4_independent_replication")',
          '          loc="upper left", bbox_to_anchor=(0.01, 1.03), fontsize=6)\ndespine(ax)\n\nsave(fig, "Figure4_independent_replication")')],
        ["Figure4_independent_replication"])

# --------------------------------------------------------------------------- Supplementary Figure7_network_negative_result (15), panel C
if want("f7"):
    run("f7", "src/figures/fig7_network_negative.py", [FIGSTYLE_REDIRECT],
        [('"(z $\\\\geq$ 1.64 and degree $\\\\geq$ 80th pct)", transform=ax.transAxes, ha="right", va="top",\n        fontsize=6, color=C["ink"])',
          '"(z $\\\\geq$ 1.64 and degree $\\\\geq$ 80th pct)", transform=ax.transAxes, ha="right", va="top",\n        fontsize=6, color=C["ink"], zorder=6, bbox=dict(facecolor="white", edgecolor="none", pad=0.4))'),
         ('ax.text(0.03, (1.64 - (-0.6)) / (6.6 - (-0.6)) + 0.02, "replication threshold (z = 1.64)", transform=ax.transAxes,\n        fontsize=6, color=C["ink"], bbox=dict(facecolor="white", edgecolor="none", pad=0.4))',
          'ax.text(0.03, (1.64 - (-0.6)) / (6.6 - (-0.6)) + 0.02, "threshold (z = 1.64)", transform=ax.transAxes,\n        fontsize=6, color=C["ink"], zorder=3, bbox=dict(facecolor="white", edgecolor="none", pad=0.4))')],
        ["Figure7_network_negative_result"])
print("done", a.mode, OUT)
