"""
EC Identity Markers — Karyotype Comparison (Euploid vs Aneuploid)
Turner Syndrome project — endothelial identity marker figure

Generates a 4-panel bar chart (PECAM1/CD31, CDH5/VE-Cadherin, NOS3/eNOS, VWF)
comparing Euploid vs Aneuploid cells, +/- TGF-β, with individual data points,
SEM error bars, and significance brackets (unpaired t-test).

USAGE:
    python make_charts.py /path/to/EC1.csv

Requires: matplotlib, numpy, scipy
"""

import sys
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import numpy as np
from scipy import stats

# ============================================================
# 0. ATVB / AHA figure formatting
#    - Single-column width = 3.25 in (per AHA Journal Figure Guidelines)
#    - Arial font, 8-10 pt figure text
#    - No heading on the figure itself (goes in the caption instead)
#    - Uppercase panel labels (A, B, C, D), upper-left of each panel
#    Note: true Arial isn't installed in this environment; Liberation Sans
#    is used instead -- it's metrically identical to Arial (same character
#    widths/kerning), so swap the family name to "Arial" on a machine that
#    has it and the layout will be unchanged.
# ============================================================
plt.rcParams['font.family'] = 'Liberation Sans'
plt.rcParams['font.size'] = 8
plt.rcParams['axes.linewidth'] = 0.6
plt.rcParams['xtick.major.width'] = 0.6
plt.rcParams['ytick.major.width'] = 0.6
plt.rcParams['pdf.fonttype'] = 42   # embed as real text, not outlines
plt.rcParams['ps.fonttype'] = 42

FIG_WIDTH_IN = 3.25   # AHA/ATVB single-column width

# ============================================================
# 1. GENE IDs for the four canonical EC identity markers
# ============================================================
GENE_IDS = {
    "PECAM1 (CD31)": "ENSG00000167680",
    "CDH5 (VE-Cadherin)": "ENSG00000179776",
    "NOS3 (eNOS)": "ENSG00000164867",
    "VWF": "ENSG00000110799",
}

# Column order in EC1.csv (3 replicates per condition)
CONDITIONS = ["46,XX", "46,XX + TGF-β", "45,X", "45,X + TGF-β"]
COL_SLICES = {
    "46,XX": slice(0, 3),
    "46,XX + TGF-β": slice(3, 6),
    "45,X": slice(6, 9),
    "45,X + TGF-β": slice(9, 12),
}


def load_gene_counts(csv_path):
    """Pull raw counts for the four marker genes from the raw-count CSV."""
    wanted = set(GENE_IDS.values())
    rows = {}
    with open(csv_path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        for row in reader:
            if row[0] in wanted:
                rows[row[0]] = [int(x) for x in row[1:13]]

    genes = {}
    for label, ensg in GENE_IDS.items():
        counts = rows[ensg]
        genes[label] = {cond: counts[sl] for cond, sl in
                         zip(CONDITIONS, [COL_SLICES[c] for c in CONDITIONS])}
    return genes


def sig_label(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def add_sig_bracket(ax, x1, x2, y, h, text):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=0.6, c="#444")
    ax.text((x1 + x2) / 2, y + h, text, ha="center", va="bottom", fontsize=7)


def plot_gene(ax, panel_letter, gene_label, data, comparisons):
    """comparisons: list of (cond_a, cond_b) pairs to bracket+star."""
    means = [np.mean(data[c]) for c in CONDITIONS]
    sems = [stats.sem(data[c]) for c in CONDITIONS]
    colors = ["white", "#cfcfcf", "#7a7a7a", "#4a4a4a"]
    x = np.arange(len(CONDITIONS))
    bar_width = 0.55  # narrower bars (was 0.8 default)

    bars = ax.bar(x, means, width=bar_width, yerr=sems, capsize=2.5, color=colors,
                   edgecolor="black", linewidth=0.6, error_kw={"linewidth": 0.6})

    # individual data points
    rng = np.random.default_rng(0)
    for i, c in enumerate(CONDITIONS):
        jitter = rng.uniform(-0.06, 0.06, size=len(data[c]))
        ax.scatter(np.full(len(data[c]), i) + jitter, data[c],
                    color="black", s=6, zorder=3, linewidths=0)

    # AHA style: uppercase panel letter, upper-left, gene name as axis-level label
    ax.text(-0.12, 1.12, panel_letter, transform=ax.transAxes,
            fontsize=9, fontweight="bold", va="top", ha="left")
    ax.set_title(gene_label, fontsize=6.5, fontweight="bold", pad=3)
    ax.set_xticks(x)
    ax.set_xticklabels(CONDITIONS, rotation=45, ha="right", fontsize=6)
    ax.set_ylabel("Raw Counts", fontsize=7)
    ax.tick_params(axis='both', labelsize=6.5, length=2)
    ax.spines[["top", "right"]].set_visible(False)

    # only draw brackets for significant comparisons (drop "ns")
    sig_comparisons = []
    for (a, b) in comparisons:
        _, p = stats.ttest_ind(data[a], data[b])
        if p < 0.05:
            sig_comparisons.append((a, b, p))

    top = max(m + s for m, s in zip(means, sems))
    step = top * 0.16 if top > 0 else 1
    base = top * 1.08
    for k, (a, b, p) in enumerate(sig_comparisons):
        ia, ib = CONDITIONS.index(a), CONDITIONS.index(b)
        y = base + k * step
        add_sig_bracket(ax, ia, ib, y, step * 0.15, sig_label(p))
    ax.set_ylim(0, base + max(len(sig_comparisons), 1) * step + step)


def main(csv_path):
    genes = load_gene_counts(csv_path)

    # Full set of 4 comparisons:
    # - TGF-β effect within each genotype
    # - karyotype effect at baseline and under TGF-β
    comparisons = [("46,XX", "46,XX + TGF-β"),
                   ("45,X", "45,X + TGF-β"),
                   ("46,XX", "45,X"),
                   ("46,XX + TGF-β", "45,X + TGF-β")]

    # ATVB/AHA single-column width = 3.25 in. 2x2 panel grid, square-ish.
    fig, axes = plt.subplots(2, 2, figsize=(FIG_WIDTH_IN, FIG_WIDTH_IN * 1.15))

    panel_letters = ["A", "B", "C", "D"]
    for ax, (label, data), letter in zip(axes.flat, genes.items(), panel_letters):
        plot_gene(ax, letter, label, data, comparisons)

    # No heading on the figure itself (AHA style) -- title goes in the
    # caption/legend text instead, not rendered here.
    plt.tight_layout(rect=[0, 0.05, 1, 1], w_pad=0.6, h_pad=1.0)
    fig.text(0.5, 0.005,
              "*P<0.05  **P<0.01  ***P<0.001  ns=not significant (unpaired t-test)",
              ha="center", fontsize=5.5, style="italic")

    out_path = "EC_identity_markers_figure_ATVB.png"
    fig.savefig(out_path, dpi=600, bbox_inches="tight")  # 600 dpi min per ATVB
    print(f"Saved: {out_path}  (width={FIG_WIDTH_IN}in, 600 dpi)")


if __name__ == "__main__":
    csv_path = sys.argv[1] if len(sys.argv) > 1 else "EC1.csv"
    main(csv_path)
