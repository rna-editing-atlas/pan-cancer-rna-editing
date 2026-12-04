#!/usr/bin/env python3
"""D-067 selective figure corrections (presentation only; no analysis change), built ON the D-065 corrections.
Runs src/figures_d065_2026-11-26/fx01_layout_fixes.py (unchanged file, read as text) with two additional asserted substitutions:
  Fig. 6A (RbFig6_robustness): the opaque legend hid the upper half of the 'All 27 pairs' bootstrap interval (157-222);
           y range raised from 330 to 420 (ticks unchanged, 0-250) so the legend sits above all data.
  Fig. 5B (ReFig4_activity_linked_increases): pan-cancer decreases were blue, the colour that panel A uses for LUAD decreases;
           recoloured charcoal (C["ink"], as in panel A) and both classes labelled 'pan-cancer'.
Everything else (all D-065 fixes) is applied exactly as in D-065.
  --mode d065 : reproduce the D-065 outputs (check: must be pixel-identical to results/figures_d065_2026-11-26)
  --mode d067 : D-065 fixes + the D-067 additions -> results/figures_d067_2026-11-30
"""
import argparse, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser(); ap.add_argument("--mode", choices=["d065", "d067"], required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
FX = ROOT / "src/figures_d065_2026-11-26/fx01_layout_fixes.py"
code = FX.read_text()

ADD = [
    # Fig. 6A: appended to D-065's FIG6_EXTRA (applied to the q06 main-figure code executed by s03)
    ("FIG6_EXTRA = [\n",
     "FIG6_EXTRA = [\n    # D-067 Fig. 6A: legend hid the upper end of the all-27-pairs bootstrap interval -> more empty y range above the data\n"
     "    ('ax.set_xlim(8, 29); ax.set_ylim(-8, 330);', 'ax.set_xlim(8, 29); ax.set_ylim(-8, 420);'),\n"),
    # Fig. 5B: appended to D-065's fig5 fix list
    ("""          'ax.legend(loc="lower left", markerscale=3, fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderaxespad=0.2); despine(ax)\\npd.DataFrame(srcA)')],""",
     """          'ax.legend(loc="lower left", markerscale=3, fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderaxespad=0.2); despine(ax)\\npd.DataFrame(srcA)'),
         # D-067 B: pan-cancer decreases were blue (= LUAD decreases in A) -> charcoal as in A; classes labelled pan-cancer
         ('c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="increases")', 'c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="pan-cancer increases")'),
         ('ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["neg"], lw=0, label="decreases")',
          'ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["ink"], lw=0, label="pan-cancer decreases")')],"""),
]
if a.mode == "d067":
    for x, y in ADD:
        assert code.count(x) == 1, x[:80]; code = code.replace(x, y)
code = code.replace('prefix=f"d065_{label}_"', f'prefix=f"{a.mode}_{{label}}_"')
sys.argv = [str(FX), "--mode", "fixed", "--out", a.out, "--only", "fig5,fig6"]
exec(compile(code, f"i03:{a.mode}", "exec"), {"__file__": str(FX), "__name__": "__main__"})
