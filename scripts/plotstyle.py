"""Shared plotting defaults for the ITGA6 Arg153Trp figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE, MID, SMALL = 10, 9, 8

COLOUR = {
    "focal": "#C32B2B",      # Arg153Trp
    "missense": "#54648C",
    "truncating": "#B3B3B3",
    "dark": "#5A5A5A",
    "chem": "#7C9BC0",       # same charge class
    "grey": "#C7C7C7",
    "model": "#C9437B",      # AlphaFold 3
    "laminin": "#A8631C",
    "beta": "#36678F",
    "meta": "#6B6B6B",
}
BLOCKS = [
    ("\u03b2-propeller", [(25, 220), (236, 250), (295, 507)], "#4C78A8"),
    ("Thigh", [(508, 662)], "#F58518"),
    ("Calf-1", [(663, 832)], "#54A24B"),
    ("Calf-2", [(833, 934), (961, 1042)], "#B279A2"),
    ("TM", [(1052, 1081)], "#9D755D"),
]


def apply_style():
    plt.rcParams.update({
        "font.size": BASE,
        "axes.labelsize": MID,
        "axes.titlesize": BASE,
        "legend.fontsize": MID,
        "xtick.labelsize": SMALL,
        "ytick.labelsize": SMALL,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "savefig.dpi": 400,
        "savefig.bbox": "tight",
        "figure.dpi": 150,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_letter(ax, letter, dx=-0.08, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", va="bottom", ha="left")


def open_frame(ax, left=True):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_visible(left)
