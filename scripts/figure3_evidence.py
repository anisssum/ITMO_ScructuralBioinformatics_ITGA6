"""Figure 3: constraint at position 153.

a  residue frequencies at Arg153 and three neighbouring positions across
   orthologues (results/conservation_columns.csv);
b  AlphaMissense scores for the 19 substitutions at Arg153
   (data/AF-P23229-F1-aa-substitutions.csv);
c  the rigid-backbone tryptophan rotamer scan (results/rotamer_scan.csv).

Run scripts/conservation.py and scripts/rotamer_scan.py first.

Usage:  python scripts/figure3_evidence.py
Output: results/fig3_evidence.png
"""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import apply_style, panel_letter, open_frame, COLOUR

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
TARGET = 153
SHOWN = [153, 171, 176, 178]
AM_THRESHOLD = 0.564          # Cheng et al. 2023, likely pathogenic above this
LABEL_FLOOR = 0.09            # label a block only if it is this tall
ACIDIC, BASIC = "DE", "RK"
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
         "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
         "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
         "Y": "Tyr", "V": "Val"}


def conservation():
    columns = defaultdict(list)
    human, totals = {}, {}
    with open(RESULTS / "conservation_columns.csv") as handle:
        for row in csv.DictReader(handle):
            if row["label"] == "pair":
                continue
            position = int(row["position"])
            columns[position].append((row["residue"], float(row["fraction"])))
            human[position] = row["human_residue"]
            totals[position] = int(row["sequences_with_a_residue"])
    return columns, human, totals


def alphamissense(position):
    scores = {}
    with open(DATA / "AF-P23229-F1-aa-substitutions.csv") as handle:
        for row in csv.DictReader(handle):
            variant = row["protein_variant"]
            if int(variant[1:-1]) == position:
                scores[variant[-1]] = float(row["am_pathogenicity"])
    return scores


def rotamers():
    wild, best = {}, {}
    with open(RESULTS / "rotamer_scan.csv") as handle:
        for row in csv.DictReader(handle):
            pairs = int(row["pairs_below_3A"])
            if row["residue"].startswith("Arg153"):
                wild[row["structure"]] = pairs
            else:
                key = row["structure"]
                best[key] = min(best.get(key, pairs), pairs)
    return wild, best


def main():
    apply_style()
    columns, human, totals = conservation()
    scores = alphamissense(TARGET)
    wild, best = rotamers()

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(
        width_ratios=[1.0, 1.3, 0.72], wspace=0.40,
        left=0.085, right=0.995, top=0.93, bottom=0.26))

    ax = axes[0]
    for index, position in enumerate(SHOWN):
        bottom, reference = 0.0, human[position]
        for residue, fraction in columns[position]:
            same = residue == reference
            same_class = (not same) and (
                (reference in ACIDIC and residue in ACIDIC) or
                (reference in BASIC and residue in BASIC))
            colour = (COLOUR["focal"] if same and position == TARGET
                      else COLOUR["dark"] if same
                      else COLOUR["chem"] if same_class else COLOUR["grey"])
            ax.bar(index, fraction, bottom=bottom, width=0.62, color=colour,
                   edgecolor="white", lw=0.4)
            if fraction > LABEL_FLOOR:
                ax.text(index, bottom + fraction / 2, residue, ha="center",
                        va="center", fontsize=8,
                        color="white" if fraction > 0.2 else "#3A3A3A")
            bottom += fraction
        if bottom < 0.999:
            ax.bar(index, 1 - bottom, bottom=bottom, width=0.62,
                   color="#EDEDED", edgecolor="white", lw=0.4)
    ax.set_xticks(range(len(SHOWN)))
    ax.set_xticklabels([THREE[human[p]] + str(p) for p in SHOWN], rotation=30, ha="right")
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels(["0", "50", "100"])
    ax.set_ylabel("orthologues (%)")
    open_frame(ax)
    panel_letter(ax, "a", dx=-0.34, dy=1.07)

    ax = axes[1]
    order = sorted(scores, key=scores.get)
    colours = [COLOUR["focal"] if aa == "W"
               else COLOUR["dark"] if aa in "KQH" else COLOUR["grey"] for aa in order]
    ax.bar(range(len(order)), [scores[aa] for aa in order], color=colours, width=0.74)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, fontsize=8)
    ax.axhline(AM_THRESHOLD, lw=0.8, ls=(0, (3, 2)), color=COLOUR["meta"])
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("AlphaMissense score")
    ax.set_xlabel(f"substitution at {THREE[human[TARGET]]}{TARGET}")
    open_frame(ax)
    panel_letter(ax, "b", dx=-0.175, dy=1.07)

    ax = axes[2]
    structures = list(wild)
    for index, counts in enumerate([[wild[s] for s in structures],
                                    [best[s] for s in structures]]):
        colour = COLOUR["dark"] if index == 0 else COLOUR["focal"]
        for k, value in enumerate(counts):
            ax.bar(index + (k - 0.5) * 0.36, value, width=0.32, color=colour,
                   alpha=1.0 if k == 0 else 0.45)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{THREE[human[TARGET]]}{TARGET}", "Trp"], fontsize=8)
    ax.set_ylabel("atom pairs < 3.0 \u00c5")
    ax.set_ylim(0, max(best.values()) * 1.12)
    open_frame(ax)
    panel_letter(ax, "c", dx=-0.42, dy=1.07)

    out = RESULTS / "fig3_evidence.png"
    fig.savefig(out)
    plt.close(fig)
    print("written to", out)


if __name__ == "__main__":
    main()
