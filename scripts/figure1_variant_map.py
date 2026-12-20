"""Figure 1: reported ITGA6 variants on the predicted domain blocks, and the
two alleles of the patient on the MANE Select transcript.

Usage:  python scripts/figure1_variant_map.py
Output: results/fig1_variant_map.png
"""
import csv
from pathlib import Path

import numpy as np
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import apply_style, panel_letter, COLOUR, BLOCKS

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
CHAIN_LENGTH = 1130              # canonical P23229
CDS, UTR5, UTR3_SHOWN = 3222, 203, 400
NMD_BOUNDARY, LAST_JUNCTION = 3194, 3244
X2_START = 259


def read_variants():
    rows = []
    with open(DATA / "variants.csv") as handle:
        for row in csv.DictReader(handle):
            kind = ("focal" if row["protein"] == "p.(Arg153Trp)"
                    else "missense" if row["class"] == "missense" else "truncating")
            rows.append((row["protein"], int(row["canonical_residue"]), kind,
                         row["case_phenotype"] == "yes"))
    return rows


def stack(labels, per_char=9.0, pad=12.0):
    """Put labels on as few levels as possible without overlap."""
    levels, occupied = [], {}
    for index in sorted(range(len(labels)), key=lambda i: labels[i][1]):
        _, pos, _, _ = labels[index]
        half = len(labels[index][0]) * per_char / 2 + pad
        level = 0
        while not all(pos + half < a or pos - half > b
                      for a, b in occupied.get(level, [])):
            level += 1
        occupied.setdefault(level, []).append((pos - half, pos + half))
        levels.append((index, level))
    return levels


def main():
    apply_style()
    variants = read_variants()
    fig = plt.figure(figsize=(7.2, 3.7))
    grid = fig.add_gridspec(2, 1, height_ratios=[1.45, 1.0], hspace=0.55)

    ax = fig.add_subplot(grid[0])
    ax.set_xlim(-30, CHAIN_LENGTH + 30)
    ax.set_ylim(-1.1, 4.4)
    ax.axis("off")
    ax.add_patch(Rectangle((1, 0), CHAIN_LENGTH - 1, 0.40,
                           facecolor="#E8E8E8", edgecolor="none"))
    for name, spans, colour in BLOCKS:
        for start, end in spans:
            ax.add_patch(Rectangle((start, -0.08), end - start, 0.56,
                                   facecolor=colour, edgecolor="none"))
        middle = np.mean([(a + b) / 2 for a, b in spans])
        ax.text(middle, -0.34, name, ha="center", va="top", fontsize=8,
                color=colour, fontweight="bold")

    levels = stack(variants)
    top = max(level for _, level in levels)
    for index, level in levels:
        label, pos, kind, has_case = variants[index]
        y = 1.15 + (top - level) * 0.72
        colour = COLOUR[kind]
        ax.plot([pos, pos], [0.48, y - 0.10], lw=1.6 if kind == "focal" else 0.8,
                color=colour, zorder=2, solid_capstyle="butt")
        ax.plot([pos], [y], marker="o", ms=5.2 if kind == "focal" else 3.8,
                mfc=colour if has_case else "white", mec=colour, mew=1.0, zorder=4)
        ax.text(pos, y + 0.16, label, ha="center", va="bottom", fontsize=7,
                color=colour, fontweight="bold" if kind == "focal" else "normal",
                zorder=5, bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none"))
    ax.annotate("", xy=(X2_START, 0.50), xytext=(X2_START, 0.95),
                arrowprops=dict(arrowstyle="-", lw=0.7, color=COLOUR["meta"]))
    ax.text(X2_START, 0.98, "X2", ha="center", va="bottom", fontsize=7,
            color=COLOUR["meta"])
    panel_letter(ax, "a", dx=-0.035, dy=0.98)

    ax2 = fig.add_subplot(grid[1])
    ax2.set_xlim(-900, 3700)
    ax2.set_ylim(-1.3, 3.6)
    ax2.axis("off")
    ax2.add_patch(Rectangle((-UTR5, 0), UTR5, 0.32, facecolor="#D9D9D9", edgecolor="none"))
    ax2.add_patch(Rectangle((0, -0.07), CDS, 0.46, facecolor="#BBD2E8", edgecolor="none"))
    ax2.add_patch(Rectangle((CDS, 0), UTR3_SHOWN, 0.32, facecolor="#D9D9D9", edgecolor="none"))
    ax2.text(-UTR5 / 2, -0.28, "5\u2032 UTR", ha="center", va="top", fontsize=7,
             color=COLOUR["meta"])
    ax2.text(1500, -0.28, f"coding sequence, {CDS} nt", ha="center", va="top",
             fontsize=8, color="#3B5F85")
    ax2.text(CDS + UTR3_SHOWN / 2, -0.28, "3\u2032 UTR", ha="center", va="top",
             fontsize=7, color=COLOUR["meta"])
    ax2.plot([NMD_BOUNDARY] * 2, [-0.18, 0.95], lw=1.0, color=COLOUR["focal"],
             ls=(0, (3, 2)))
    ax2.text(NMD_BOUNDARY + 21, 0.98, "c.3194", ha="right", va="bottom", fontsize=7,
             color=COLOUR["focal"])
    ax2.plot([LAST_JUNCTION] * 2, [-0.18, 0.52], lw=0.8, color=COLOUR["meta"])
    ax2.text(LAST_JUNCTION + 46, 0.38, "c.*22", ha="left", va="center", fontsize=7,
             color=COLOUR["meta"])
    ax2.annotate("", xy=(NMD_BOUNDARY, 0.58), xytext=(0, 0.58),
                 arrowprops=dict(arrowstyle="<->", lw=0.7, color="#3B5F85",
                                 shrinkA=0, shrinkB=0))
    ax2.text(1600, 0.62, "99.1 % of codons", ha="center", va="bottom", fontsize=8,
             color="#3B5F85")
    for pos, label, y, align, shift in [
            (415, "c.415C>T\np.(Gln139Ter)", 2.75, "right", -60),
            (457, "c.457C>T\np.(Arg153Trp)", 1.30, "left", 60)]:
        colour = COLOUR["focal"] if pos == 457 else COLOUR["missense"]
        ax2.plot([pos, pos], [0.40, y - 0.06], lw=1.3, color=colour)
        ax2.plot([pos], [y], marker="o", ms=4.5, color=colour)
        ax2.text(pos + shift, y, label, ha=align, va="center", fontsize=7, color=colour)
    panel_letter(ax2, "b", dx=-0.035, dy=1.06)

    out = RESULTS / "fig1_variant_map.png"
    fig.savefig(out)
    plt.close(fig)
    print("written to", out)


if __name__ == "__main__":
    main()
