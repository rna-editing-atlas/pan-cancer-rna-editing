#!/usr/bin/env python3
"""RNA Biology package (2026-11-22): presentation corrections to two figures, written to a NEW directory
(results/submission_rnabiology_2026-11-22/figures). The D-057 and D-058 figures and their scripts are not modified.

Derived by asserted substitutions from the unchanged scripts, so the plotted data and panel code are those of D-057/D-058:
  RbFig6_robustness (main Fig. 6; src/luad_robustness_2026-11-20/q06_figures.py, main-figure part only)
    - panel B: model letters were overprinted ("dbc", "Pfac"); they are now placed by a deterministic non-overlap search
      with thin leader lines (same letters, same points)
    - panel C: the internal decision identifier "D-056 primary" is relabelled "Primary"
    - panel D: count labels start right of the dashed 1.0 reference line, which no longer runs through them
  SCFig_singlecell_evidence (promoted to main Fig. 7 in the RNA Biology copy; src/luad_singlecell_2026-11-20/s09_figures.py)
    - panel C: the legend overlapped the "Lymphatic" row; headroom is added above the top row and the legend
      entries are set on two lines in the upper right on an opaque
      background, so the zero line no longer crosses them (font 6 pt)
Usage: s03_figures.py
"""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUTFIG = ROOT / "results/submission_rnabiology_2026-11-22/figures"; (OUTFIG / "source_data").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "src/figures"))

REPEL = '''
def _place_labels(ax, pts, labels):
    """Greedy non-overlap placement of short labels next to points (display space), with leader lines when displaced."""
    fig = ax.figure; fig.canvas.draw(); rend = fig.canvas.get_renderer()
    taken = []
    for (x, y) in pts:   # marker footprints
        px, py = ax.transData.transform((x, y)); taken.append((px - 3, py - 3, px + 3, py + 3))
    cand = [(dx, dy) for r in (4, 7, 10, 13, 16, 20) for dx, dy in ((r, r * .3), (r, -r), (-r, r * .3), (-r, -r), (0, r), (0, -r - 4), (r, r), (-r, r))]
    order = np.argsort([-p[1] for p in pts])
    for i in order:
        (x, y), lab = pts[i], labels[i]
        for k, (dx, dy) in enumerate(cand):
            t = ax.annotate(lab, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=6, color=C["ink"], ha="center", va="center", zorder=4)
            bb = t.get_window_extent(rend); box = (bb.x0 - 1, bb.y0 - 1, bb.x1 + 1, bb.y1 + 1)
            if not any(not (box[2] < a[0] or box[0] > a[2] or box[3] < a[1] or box[1] > a[3]) for a in taken):
                taken.append(box)
                if k >= 2:
                    t.remove(); ax.annotate(lab, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=6, color=C["ink"], ha="center", va="center", zorder=4,
                                            arrowprops=dict(arrowstyle="-", lw=0.3, color=C["grey"], shrinkA=0, shrinkB=2))
                break
            t.remove()
        else:
            raise SystemExit(f"no free position for label {lab}")
'''

# ---------------------------------------------------------------- Fig. 6 (robustness)
q06 = (ROOT / "src/luad_robustness_2026-11-20/q06_figures.py").read_text()
head = q06[: q06.index("# ============================================================================ corrected Fig. S9")]
main = q06[q06.index("# ============================================================================ main Fig. 6"):]
S6 = [
    ('fs.OUT = FIG', 'fs.OUT = OUTFIG; SD = OUTFIG / "source_data"'),
    ('''    for r in g.itertuples():
        ax.annotate(lab[r.covariates], (r.median_retention_decreases, r.replicated_decreases / 318), xytext=(3, 1), textcoords="offset points", fontsize=6, color=C["ink"])
''', '''    for r in g.itertuples():
        _pts.append((r.median_retention_decreases, r.replicated_decreases / 318)); _labs.append(lab[r.covariates])
'''),
    ('ax.set_title("Activity adjustment")', 'ax.set_title("Activity adjustment"); _place_labels(ax, _pts, _labs)'),
    ('for est, mk in (("PD", "D"), ("PR", "o")):', '_pts, _labs = [], []\nfor est, mk in (("PD", "D"), ("PR", "o")):'),
    ('short = ["D-056 primary",', 'short = ["Primary",'),
    ('ax.text(max(r.replicated_decreases / 318, r.median_retention_decreases) + 0.03, yy,', 'ax.text(max(r.replicated_decreases / 318, r.median_retention_decreases, 1.0) + 0.03, yy,'),
    ('print("figures written to", FIG)', 'print("figure written to", OUTFIG)'),
]
code = head + REPEL + main
for a, b in S6:
    assert code.count(a) == 1, (code.count(a), a[:80]); code = code.replace(a, b)
exec(compile(code, "s03:RbFig6", "exec"), {"__file__": str(ROOT / "src/luad_robustness_2026-11-20/q06_figures.py"), "OUTFIG": OUTFIG, "__name__": "__s03__"})

# ---------------------------------------------------------------- single-cell figure (main Fig. 7 in the RNA Biology copy)
s09 = (ROOT / "src/luad_singlecell_2026-11-20/s09_figures.py").read_text()
S7 = [
    ('fs.OUT = FIG', 'fs.OUT = OUTFIG; SD = OUTFIG / "source_data"'),
    ('label="GSE308103 (23 pairs; nuclei)")', 'label="GSE308103\\n(23 pairs; nuclei)")'),
    ('label="GSE131907 (10 pairs; cells)")', 'label="GSE131907\\n(10 pairs; cells)")'),
    ('ax.legend(loc="upper right", fontsize=5.8, frameon=False)', 'ax.set_ylim(-0.6, len(types) + 1.1); ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.02), fontsize=6, frameon=True, facecolor="white", edgecolor="none", framealpha=1, handlelength=1.2, labelspacing=0.3)'),
]
for a, b in S7:
    assert s09.count(a) == 1, (s09.count(a), a[:80]); s09 = s09.replace(a, b)
sys.argv = [sys.argv[0]]   # s09 default tag (tier1), as used for the D-058 figure
exec(compile(s09, "s03:SCFig", "exec"), {"__file__": str(ROOT / "src/luad_singlecell_2026-11-20/s09_figures.py"), "OUTFIG": OUTFIG, "__name__": "__s03__"})
print("written:", sorted(p.name for p in OUTFIG.glob("*.*")))
