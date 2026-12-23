"""
Recreated MDS plot (Supplemental Figure CCC) — iPSC and hiEC samples
Styled to match the EC-PCA.Rmd publication PCA design:
  - theme_bw-style white background, thin panel border, light gridlines
  - colorblind-safe palette (matching Euploid/Aneuploid colors from EC-PCA.Rmd)
  - point size 4-equivalent, dashed-border legend keys
  - coord_fixed-style aspect handling per panel

NOTE: Underlying coordinates are digitized/approximated from the original
static MDS figure image (no source code/data was available), since this is
a visual re-styling exercise, not a re-analysis. Replace POINTS dictionaries
below with real plotMDS() output coordinates if/when the original script or
data is found.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

# Arial (Liberation Sans is used as a metric-compatible substitute --
# same character widths/kerning as Arial, since true Arial isn't
# installed in this environment)
plt.rcParams['font.family'] = 'Liberation Sans'

# ============================================================
# Colors matching EC-PCA.Rmd's group_colors palette
# ============================================================
COL_46XX = "#0072B2"   # blue  (matches "Euploid" in EC-PCA.Rmd)
COL_45X  = "#D55E00"   # orange (matches "Aneuploid" in EC-PCA.Rmd)
COL_GRAY = "#7F7F7F"   # unlabeled cluster (kept neutral, no legend entry)

# ============================================================
# Digitized point positions (approximate, from the original image)
# ============================================================
IPSC = {
    "46XX": [(-2.75, -0.55), (3.40, -1.65)],
    "45X":  [(-2.90, -0.60), (1.35, 4.85)],
}

HIEC = {
    "46XX": [(-2.56, 1.92), (-2.52, 1.88), (-2.58, 1.86),
             (-2.40, -1.95), (-2.45, -2.00), (-2.38, -1.99)],
    "45X":  [(2.35, 0.05), (2.45, 0.00), (2.50, 0.03)],
}


def style_axes(ax):
    """theme_bw-like styling."""
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#333333")
        spine.set_linewidth(0.8)
    ax.grid(True, color="#ebebeb", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(colors="#333333", labelsize=9)


def plot_panel(ax, data, xlab, ylab, title, show_unlabeled=False):
    if "46XX" in data:
        xs, ys = zip(*data["46XX"])
        ax.scatter(xs, ys, s=70, c=COL_46XX, marker="o",
                   edgecolor="white", linewidth=0.4, zorder=3, label="46,XX")
    if "45X" in data:
        xs, ys = zip(*data["45X"])
        ax.scatter(xs, ys, s=70, c=COL_45X, marker="s",
                   edgecolor="white", linewidth=0.4, zorder=3, label="45,X")
    if show_unlabeled and "unlabeled" in data:
        xs, ys = zip(*data["unlabeled"])
        ax.scatter(xs, ys, s=70, facecolors="none", edgecolors=COL_GRAY,
                   marker="D", linewidth=1.1, zorder=3)
    # (unlabeled cluster removed — was a mouse-cursor artifact in the
    # original screenshot, not real data points)

    ax.set_xlabel(xlab, fontsize=9.5)
    ax.set_ylabel(ylab, fontsize=9.5)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
    style_axes(ax)

    # padding around points -- extra headroom at the top reserved for the
    # inline top-left legend box, so it never sits on top of real data
    all_x = [p[0] for v in data.values() for p in v]
    all_y = [p[1] for v in data.values() for p in v]
    xpad = (max(all_x) - min(all_x)) * 0.15 + 0.3
    ypad_bottom = (max(all_y) - min(all_y)) * 0.15 + 0.3
    ypad_top = (max(all_y) - min(all_y)) * 0.55 + 0.3
    ax.set_xlim(min(all_x) - xpad, max(all_x) + xpad)
    ax.set_ylim(min(all_y) - ypad_bottom, max(all_y) + ypad_top)


def add_dashed_legend(ax):
    """Dashed-border legend keys, matching EC-PCA.Rmd style, placed inside
    the panel's top-left corner (like the original base-R legend box)."""
    handles = [
        ("46,XX", COL_46XX, "o"),
        ("45,X", COL_45X, "s"),
    ]
    box_x, box_y, box_w, box_h = 0.03, 0.80, 0.26, 0.17
    ax.add_patch(FancyBboxPatch((box_x, box_y), box_w, box_h,
                                 boxstyle="square,pad=0",
                                 linewidth=0.8, edgecolor="#333333",
                                 facecolor="white", zorder=9,
                                 transform=ax.transAxes))
    for i, (label, color, marker) in enumerate(handles):
        y = box_y + box_h - 0.05 - i * 0.08
        ax.scatter([box_x + 0.06], [y], s=40, c=color, marker=marker,
                   transform=ax.transAxes, zorder=10)
        ax.text(box_x + 0.14, y, label, fontsize=8, va="center",
                transform=ax.transAxes, zorder=10)


def main():
    fig, axes = plt.subplots(2, 1, figsize=(5.5, 10))
    fig.subplots_adjust(hspace=0.4)

    plot_panel(axes[0], IPSC,
               "Leading logFC dim 1 (49%)", "Leading logFC dim 2 (30%)",
               "iPSC")
    plot_panel(axes[1], HIEC,
               "Leading logFC dim 1 (51%)", "Leading logFC dim 2 (16%)",
               "hiEC", show_unlabeled=True)

    add_dashed_legend(axes[0])
    add_dashed_legend(axes[1])

    out = "MDS_iPSC_hiEC_restyled.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
