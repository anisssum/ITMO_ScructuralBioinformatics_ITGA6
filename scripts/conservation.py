"""Residue frequencies at Arg153 and its neighbours across integrin alpha-6
orthologues, taken from the unpaired multiple sequence alignment that the
AlphaFold Server built for the alpha-6 chain of the alpha6beta4 headpiece job.

The alignment covers the submitted construct (alpha-6 24-659), so alignment
column i corresponds to canonical P23229 residue i + 23 in the region up to 258
used here.

Usage:  python scripts/conservation.py
Output: results/conservation_columns.csv
"""
import gzip
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
MSA = DATA / "alpha6_unpaired_msa.a3m.gz"
OFFSET = 23
MIN_COVERAGE = 0.5          # fraction of query positions a sequence must align to
POSITIONS = {153: "Arg153", 171: "Asp171", 176: "Asp176", 178: "Arg178",
             47: "Ser47", 50: "Met50"}


def read_a3m(path):
    """Read an a3m file and drop the insertion columns (lower case)."""
    seqs, current = [], None
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.rstrip()
            if line.startswith(">"):
                if current is not None:
                    seqs.append(current)
                current = ""
            elif line and current is not None:
                current += line
    if current is not None:
        seqs.append(current)
    return [re.sub("[a-z]", "", s) for s in seqs]


def main():
    RESULTS.mkdir(exist_ok=True)
    seqs = read_a3m(MSA)
    query, rest = seqs[0], [s for s in seqs[1:] if len(s) == len(seqs[0])]
    length = len(query)
    kept = [s for s in rest
            if sum(1 for c in s if c != "-") / length >= MIN_COVERAGE]
    print(f"{len(rest)} aligned sequences, {len(kept)} with coverage >= {MIN_COVERAGE}")

    lines = ["position,label,human_residue,sequences_with_a_residue,residue,count,fraction"]
    for canon, label in sorted(POSITIONS.items()):
        col = canon - OFFSET - 1          # 0-based index into the construct
        human = query[col]
        counts = Counter(s[col] for s in kept if s[col] != "-")
        total = sum(counts.values())
        for residue, count in counts.most_common():
            lines.append(f"{canon},{label},{human},{total},{residue},{count},"
                         f"{count / total:.4f}")
        top = counts.most_common(3)
        print(f"{label:<8} n={total:<5} " +
              "  ".join(f"{r} {c / total:.3f}" for r, c in top))

    # Arg153 and Asp171 are reported as a pair in the manuscript
    col153, col171 = 153 - OFFSET - 1, 171 - OFFSET - 1
    pairs = Counter((s[col153], s[col171]) for s in kept
                    if s[col153] != "-" and s[col171] != "-")
    basic = [p for p in pairs.elements() if p[0] in "RK"]
    acidic = sum(1 for p in basic if p[1] in "DE")
    print(f"\nArg/Lys at 153 with Asp/Glu at 171: {acidic} of {len(basic)}")
    lines.append(f"153+171,pair,R+D,{len(basic)},acidic_partner,{acidic},"
                 f"{acidic / len(basic):.4f}")

    (RESULTS / "conservation_columns.csv").write_text("\n".join(lines) + "\n")
    print("written to", RESULTS / "conservation_columns.csv")


if __name__ == "__main__":
    main()
