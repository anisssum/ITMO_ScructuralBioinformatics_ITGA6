"""Figure 2: the two rendered structure panels with their labels, and the
measured distances from Arg153.

Run scripts/figure2_render_panels.py and scripts/measure_arg153.py first.

Usage:  python scripts/figure2_compose.py
Output: results/fig2_structure.png
"""
import json
from pathlib import Path

import numpy as np
import matplotlib.image as mpimg
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import apply_style, panel_letter, open_frame, COLOUR

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PANELS = RESULTS / "panels"
HBOND = 3.5

# where each label sits, in axes fractions, and how it is anchored
LABELS_A = [("Arg153", "Arg153", (0.14, 0.76), "right", COLOUR["focal"]),
            ("laminin", "laminin-511", (0.02, 0.88), "left", COLOUR["laminin"]),
            ("laminin-binding", "Asp176, Arg178", (0.44, 0.99), "center", COLOUR["laminin"]),
            ("beta", "\u03b21", (0.80, 0.97), "center", COLOUR["beta"]),
            ("propeller", "\u03b16 \u03b2-propeller", (0.90, 0.22), "right", "#525252")]
LABELS_B = [("Arg153 (7CEB)", "Arg153 (7CEB)", (0.04, 0.38), "left", COLOUR["focal"]),
            ("Arg153 (AF3)", "Arg153 (AF3)", (0.72, 0.95), "center", COLOUR["model"]),
            ("Asp171", "Asp171", (0.28, 0.97), "center", "#3A3A3A"),
            ("Gly170 O", "Gly170 O", (0.02, 0.76), "left", "#3A3A3A"),
            ("Tyr155", "Tyr155", (0.43, 0.05), "center", "#3A3A3A"),
            ("Asp100", "Asp100", (0.80, 0.06), "center", "#3A3A3A"),
            ("Asp176", "Asp176", (0.96, 0.62), "right", COLOUR["laminin"])]


def trim(image, threshold=0.985):
    grey = image[..., :3].min(axis=2)
    rows, cols = np.where(grey < threshold)
    return image[rows.min():rows.max() + 1, cols.min():cols.max() + 1], (cols.min(), rows.min())


def draw_panel(ax, path, anchors, labels, letter):
    image = mpimg.imread(path)
    cropped, (x0, y0) = trim(image)
    ax.imshow(cropped)
    ax.axis("off")
    for key, text, where, align, colour in labels:
        if key not in anchors:
            continue
        x, y = anchors[key]
        ax.annotate(text, xy=(x - x0, y - y0), xytext=where,
                    textcoords="axes fraction", fontsize=8, color=colour,
                    ha=align, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=colour,
                                    shrinkA=1, shrinkB=2))
    panel_letter(ax, letter, dx=-0.012, dy=1.0)


def distance_rows():
    data = json.loads((RESULTS / "measurements_arg153.json").read_text())["rows"]
    by_name = {row["structure"]: row for row in data}
    models = [row for name, row in by_name.items() if name.startswith("AlphaFold")]
    xray, cryoem = by_name["7CEB (X-ray, 2.89 A)"], by_name["7CEC (cryo-EM, 3.9 A)"]

    key = "to_Asp171_carboxylate"
    return [("Arg153 N\u03b7/N\u03b5 to Asp171 O\u03b4",
             [xray[key], cryoem[key]], [m[key] for m in models]),
            ("Arg153 to Asp176", [xray["to_Asp176"], cryoem["to_Asp176"]],
             [m["to_Asp176"] for m in models]),
            ("Arg153 to the \u03b2 subunit",
             [xray["to_beta_subunit"], cryoem["to_beta_subunit"]],
             [m["to_beta_subunit"] for m in models])]


def main():
    apply_style()
    anchors = json.loads((PANELS / "panel_anchors.json").read_text())
    fig = plt.figure(figsize=(7.2, 4.5))
    grid = fig.add_gridspec(2, 2, height_ratios=[2.55, 1.15], width_ratios=[1.06, 1.0],
                            wspace=0.05, hspace=0.30, left=0.015, right=0.985,
                            top=0.97, bottom=0.12)
    draw_panel(fig.add_subplot(grid[0, 0]), PANELS / "A_overview.png",
               anchors["A"], LABELS_A, "a")
    draw_panel(fig.add_subplot(grid[0, 1]), PANELS / "B_pocket.png",
               anchors["B"], LABELS_B, "b")

    ax = fig.add_subplot(grid[1, :])
    rows = distance_rows()
    for (label, experimental, models), y in zip(rows, np.arange(len(rows))[::-1]):
        ax.plot(models, [y] * len(models), "o", ms=5, mfc=COLOUR["model"],
                mec="none", alpha=0.8, zorder=3)
        ax.plot([experimental[0]], [y], marker="D", ms=5, color="#2E2E2E", zorder=4)
        ax.plot([experimental[1]], [y], marker="s", ms=5, mfc="white",
                mec="#2E2E2E", mew=1.1, zorder=4)
        ax.text(0.05, y + 0.24, label, fontsize=8, ha="left", va="bottom")
    ax.axvline(HBOND, lw=0.7, ls=(0, (3, 2)), color="#8A8A8A", zorder=1)
    ax.set_ylim(-0.6, len(rows) - 0.30)
    ax.set_xlim(0, 13)
    ax.set_yticks([])
    open_frame(ax, left=False)
    ax.set_xlabel("minimum heavy-atom distance (\u00c5)")
    panel_letter(ax, "c", dx=-0.012, dy=1.04)

    out = RESULTS / "fig2_structure.png"
    fig.savefig(out)
    plt.close(fig)
    print("written to", out)


if __name__ == "__main__":
    main()
