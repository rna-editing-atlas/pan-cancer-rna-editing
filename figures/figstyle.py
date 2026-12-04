"""figure style (project profile of the shared analysis-domain standard, manuscript-kit FIGURES.md).
Specification: docs/manuscript/figure-style-specification.md. Every scientific panel is drawn from project tables.

Typography  Arial; base 7 pt, axis labels and panel titles 8 pt, ticks/legends/annotations 6 pt, panel letters 10 pt bold
            upper case (A, B, C ...); vector text kept editable (pdf.fonttype 42, svg.fonttype none).
Colour      meaning-bound; one category keeps one colour in every main and supplementary figure (see C below).
"""
from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import numpy as np

import os
REPO = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("EDITING_DATA_ROOT", str(REPO / "data")))
TAB = REPO / "results/tables"
QC = REPO / "results/qc"
OUT = Path(os.environ.get("FIGURE_OUTPUT_DIR", str(REPO / "results/figures")))
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "source_data").mkdir(exist_ok=True)

if not [f for f in fm.fontManager.ttflist if f.name == "Arial"]:
    raise RuntimeError("Arial is not installed; the figure standard forbids silent font substitution")
FONT = "Arial"
S_BASE, S_LABEL, S_TICK, S_PANEL = 7, 8, 6, 10
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT],
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "font.size": S_BASE, "axes.titlesize": S_LABEL, "axes.labelsize": S_LABEL, "xtick.labelsize": S_TICK, "ytick.labelsize": S_TICK,
    "legend.fontsize": S_TICK, "legend.frameon": True, "legend.framealpha": 1.0, "legend.facecolor": "white", "legend.edgecolor": "none", "legend.borderpad": 0.25, "legend.handlelength": 1.2, "legend.handletextpad": 0.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4, "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlepad": 4,
    "lines.linewidth": 0.9, "lines.markersize": 3, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
    "mathtext.bf": FONT + ":bold", "figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})

# ---- semantic palette (muted, colour-blind-conscious; every pair below also differs in lightness for greyscale) ----
C = {
    "tumor": "#B5484B",        # tumour; also "higher in tumour" / positive direction
    "normal": "#3C6E91",       # matched normal; also "lower in tumour" / negative direction
    "dependent": "#C08A2B",    # activity-dependent: unadjusted analysis, activity-coupled or abundance-dependent result (amber)
    "independent": "#2B7F7B",  # activity-independent: adjusted analysis, result robust to the adjustment / to coverage (teal)
    "disc": "#3B4252",         # discovery set (charcoal)
    "val": "#8A63A6",          # independent validation set (muted violet)
    "grey": "#8C959D",         # neutral / not significant / reference
    "lgrey": "#D5DADE",        # background points, non-significant mass
    "ink": "#1F2933",          # text accents, thresholds, emphasis outlines
}
C.update({"pos": C["tumor"], "neg": C["normal"], "unadj": C["dependent"], "adj": C["independent"], "hi": C["ink"],
          "flag": C["dependent"], "ok": C["independent"], "bad": C["ink"]})
# cancer types: identity only (never used to encode significance); muted 10-class set
CANCER = {"BRCA": "#7D8CA3", "COAD": "#B08A52", "HNSC": "#3E6D8E", "KIRC": "#6E9B74", "LIHC": "#B4454E",
          "LUAD": "#C77B30", "LUSC": "#8F6C9A", "PRAD": "#A3A86B", "STAD": "#4F6E8F", "THCA": "#C0607A"}
MM = 1 / 25.4
WIDTH = 177          # mm; journal figure guide: two columns = 7 in (177.8 mm); all figures are two-column
MAX_IN = 7.0         # final width limit checked in save()


def figure(w_mm, h_mm):
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))


def panel_label(ax, s, dx=-0.17, dy=1.15, size=S_PANEL):
    ax.text(dx, dy, s.upper(), transform=ax.transAxes, ha="left", va="top", fontsize=size, fontweight="bold")


def despine(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def symmetric(ax, x=False, y=False, pad=1.05):
    """Zero-centred axes: +/- max |limit| (FIGURES.md section 5). Use only where zero is the reference."""
    if x:
        m = max(abs(v) for v in ax.get_xlim()) * pad; ax.set_xlim(-m, m)
    if y:
        m = max(abs(v) for v in ax.get_ylim()) * pad; ax.set_ylim(-m, m)


_KEEP = re.compile(r"^(p\d|mpileup|log|n\b|cis-|eCLIP|ρ|r\b)")


def _sentence_case(t):
    """Label rule: capitalise the first letter of a label only (proper nouns and symbols left as written)."""
    txt = t.get_text()
    if txt and txt[0].islower() and not _KEEP.match(txt):
        t.set_text(txt[0].upper() + txt[1:])


def _publisher_rules(fig):
    from matplotlib.ticker import NullLocator
    for ax in fig.axes:
        ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_locator(NullLocator())   # no minor ticks
        for sp in ax.spines.values():
            sp.set_zorder(10)   # axis lines stay above white legend boxes
        for t in (ax.xaxis.label, ax.yaxis.label):
            _sentence_case(t)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            _sentence_case(t)
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                _sentence_case(t)


def save(fig, name):
    _publisher_rules(fig)
    fig.canvas.draw()
    cap = lambda s: s[0].upper() + s[1:] if s and s[0].islower() and not _KEEP.match(s) else s
    for ax in fig.axes:   # tick labels are regenerated at draw time: freeze them with the capitalised text
        for axis in (ax.xaxis, ax.yaxis):
            labs = [t.get_text() for t in axis.get_ticklabels()]
            if any(l and l[0].islower() and not _KEEP.match(l) for l in labs):
                xl, yl = ax.get_xlim(), ax.get_ylim()   # set_ticks may widen the view; keep the drawn limits
                axis.set_ticks(axis.get_ticklocs()); axis.set_ticklabels([cap(l) for l in labs])
                ax.set_xlim(xl); ax.set_ylim(yl)
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
    if bb.width > MAX_IN + 1e-6:
        print(f"  [width] {name}: {bb.width:.2f} in exceeds {MAX_IN} in")
    sizes = sorted({round(t.get_fontsize(), 1) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip()})
    off = [s for s in sizes if s not in (6, 7, 8, 10)]
    if off:
        print(f"  [style] {name}: font sizes outside the profile: {off}")
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"{name}.{ext}")
    import io
    from PIL import Image   # journal figure guide: RGB colour; flatten the PNG alpha channel onto white in memory, write once
    buf = io.BytesIO(); fig.savefig(buf, format="png"); buf.seek(0)
    im = Image.open(buf); im.load(); bg = Image.new("RGB", im.size, "white"); bg.paste(im, mask=im.split()[-1] if im.mode == "RGBA" else None)
    bg.save(OUT / f"{name}.png", dpi=(600, 600))
    plt.close(fig)
    print("wrote", name, "(pdf/svg/png)")


def stars(p):
    if p is None or not np.isfinite(p):
        return "n.s."
    return "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "n.s."


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return "NA"
    if p < 1e-300:
        return "P < 10$^{-300}$"
    if p < 1e-3:
        e = int(np.floor(np.log10(p)))
        return f"P = {p/10**e:.1f}×10$^{{{e}}}$"
    return f"P = {p:.3f}"
