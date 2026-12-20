"""Rigid-backbone rotamer scan for p.(Arg153Trp).

Every backbone-dependent tryptophan rotamer offered by the PyMOL mutagenesis
wizard is placed at position 153 and scored by the number of side-chain
heavy-atom pairs within 3.0 A of the rest of the structure. The wild-type
arginine is scored the same way as a control; its contacts are its hydrogen
bonds.

No energy minimisation is performed, so the counts describe how tightly the
position is packed, not a free energy.

Usage:  python scripts/rotamer_scan.py
Output: results/rotamer_scan.csv
"""
from pathlib import Path

import numpy as np
from pymol import cmd

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
OFFSET = 23
CHAIN_RESI = 153 - OFFSET        # 130 in the deposited numbering
CLASH = 3.0                      # A

STRUCTURES = [("7CEB", DATA / "7CEB.cif"),
              ("AlphaFold 3 model_0",
               DATA / "fold_itga6_itgb4_headpiece_model_0.cif")]


def load(path):
    cmd.reinitialize()
    cmd.load(str(path), "m")
    cmd.remove("hydro or not polymer.protein")


def close_pairs(sel_side, sel_env):
    side = np.array(cmd.get_coords(sel_side))
    env = np.array(cmd.get_coords(sel_env))
    distances = np.linalg.norm(side[:, None, :] - env[None, :, :], axis=2)
    return int((distances < CLASH).sum()), round(float(distances.min()), 2)


def main():
    RESULTS.mkdir(exist_ok=True)
    rows = ["structure,residue,rotamer,pairs_below_3A,closest_contact_A"]
    for name, path in STRUCTURES:
        load(path)
        site = f"chain A and resi {CHAIN_RESI}"
        env = f"m and not ({site})"

        n, closest = close_pairs(f"{site} and not name N+CA+C+O", env)
        rows.append(f'"{name}",Arg153 (as built),-,{n},{closest}')
        print(f"{name}: wild-type arginine {n} pairs < {CLASH} A")

        cmd.wizard("mutagenesis")
        cmd.refresh_wizard()
        wizard = cmd.get_wizard()
        wizard.set_mode("TRP")
        wizard.set_hyd("none")
        wizard.do_select(f"/m//A/{CHAIN_RESI}/")
        states = cmd.count_states("mutation")
        best = None
        for state in range(1, states + 1):
            model = cmd.get_model("mutation and not name N+CA+C+O", state=state)
            side = np.array([a.coord for a in model.atom])
            envxyz = np.array(cmd.get_coords(env))
            distances = np.linalg.norm(side[:, None, :] - envxyz[None, :, :], axis=2)
            n = int((distances < CLASH).sum())
            closest = round(float(distances.min()), 2)
            rows.append(f'"{name}",Trp153,{state},{n},{closest}')
            best = min(best, (n, closest, state)) if best else (n, closest, state)
        cmd.set_wizard()
        print(f"{name}: {states} tryptophan rotamers, best {best[0]} pairs "
              f"(rotamer {best[2]}), none clash-free"
              if best[0] else f"{name}: a clash-free tryptophan rotamer exists")

    (RESULTS / "rotamer_scan.csv").write_text("\n".join(rows) + "\n")
    print("written to", RESULTS / "rotamer_scan.csv")


if __name__ == "__main__":
    main()
