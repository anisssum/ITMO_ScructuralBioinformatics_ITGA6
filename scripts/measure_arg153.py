"""Measure Arg153 of integrin alpha-6 in the experimental alpha6beta1 headpiece
structures (PDB 7CEB, 7CEC) and in the five AlphaFold 3 models of the alpha6beta4
headpiece.

Burial, polar contacts and the distances to Asp176 (laminin-binding loop), to the
beta subunit and, for 7CEC, to laminin-511.

Residue numbering: every structure used here starts at the mature N-terminus of
alpha-6, so chain A residue i corresponds to residue i + 23 of isoform P23229-2
(alpha-6X1A), which is also the canonical P23229 number up to residue 258. The
deposited constructs and the AlphaFold 3 job all lack the alternatively spliced
X2 segment (canonical 259-297), so beyond residue 258 the two numberings differ
and only the region up to 258 is used here. Every residue measured below lies in
that region, and the offset is checked against the P23229 sequence first.

Usage:  python scripts/measure_arg153.py
Output: results/measurements_arg153.csv, results/measurements_arg153.json
"""
import json
import os
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, NeighborSearch, ShrakeRupley, Superimposer

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
OFFSET = 23                      # chain residue + OFFSET = canonical P23229 number
MAXASA_ARG = 274.0               # Tien et al. 2013, theoretical maximum for Arg
HBOND = 3.5                      # A, heavy-atom donor-acceptor cut-off

TARGET = 153                     # canonical
PARTNER = 171                    # canonical, Asp171
LAMININ_LOOP = 176               # canonical, Asp176
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
PARSER = MMCIFParser(QUIET=True)


def load(path):
    return PARSER.get_structure(Path(path).stem, str(path))[0]


def canonical_sequence():
    fasta = DATA / "P23229.fasta"
    if not fasta.exists():
        return None
    return "".join(line.strip() for line in fasta.read_text().splitlines()[1:])


def check_offset(chain, seq, upto=258):
    """Fail loudly if chain residue i is not canonical residue i + OFFSET.

    Only the region up to canonical residue `upto` is checked: past the X2
    splice point the deposited construct and the canonical sequence diverge.
    """
    if seq is None:
        return None
    checked = mismatched = 0
    for res in chain:
        if res.id[0] != " ":
            continue
        pos = res.id[1] + OFFSET
        if not 1 <= pos <= min(upto, len(seq)):
            continue
        one = THREE_TO_ONE.get(res.get_resname())
        if one is None:
            continue
        checked += 1
        if one != seq[pos - 1]:
            mismatched += 1
    if checked and mismatched:
        raise SystemExit(f"numbering offset {OFFSET} does not fit: "
                         f"{mismatched} of {checked} residues up to {upto} disagree")
    return checked


def min_heavy(residue, atoms):
    return float(min(np.linalg.norm(a.coord - b.coord)
                     for a in residue for b in atoms))


def polar_contacts(residue, chain, cutoff=HBOND):
    """Closest acceptors of the guanidinium nitrogens, nearest first."""
    search = NeighborSearch(list(chain.get_atoms()))
    found = []
    for name in ("NE", "NH1", "NH2"):
        if name not in residue:
            continue
        for atom in search.search(residue[name].coord, cutoff):
            parent = atom.get_parent()
            if parent is residue or atom.element not in ("N", "O"):
                continue
            found.append({
                "from": name,
                "to": f"{parent.get_resname()}{parent.id[1] + OFFSET} {atom.get_id()}",
                "distance": round(float(np.linalg.norm(
                    residue[name].coord - atom.coord)), 2),
            })
    return sorted(found, key=lambda c: c["distance"])


def rsa(model, chain_id, resnum):
    sasa = ShrakeRupley()
    sasa.compute(model[chain_id], level="R")
    return round(model[chain_id][resnum - OFFSET].sasa / MAXASA_ARG, 3)


def measure(name, model, beta_chain, laminin_chains=()):
    chain = model["A"]
    target = chain[TARGET - OFFSET]
    row = {
        "structure": name,
        "residue": f"{target.get_resname()}{TARGET}",
        "rsa": rsa(model, "A", TARGET),
        "bfactor_or_plddt": round(float(np.mean([a.bfactor for a in target])), 1),
        "polar_contacts": polar_contacts(target, chain),
        "to_Asp171_carboxylate": round(float(min(
            np.linalg.norm(target[n].coord - chain[PARTNER - OFFSET][o].coord)
            for n in ("NE", "NH1", "NH2") if n in target
            for o in ("OD1", "OD2"))), 2),
        "to_Asp176": round(min_heavy(target, list(chain[LAMININ_LOOP - OFFSET])), 2),
        "to_beta_subunit": round(min_heavy(target, list(model[beta_chain].get_atoms())), 2),
    }
    if laminin_chains:
        atoms = [a for c in laminin_chains for a in model[c].get_atoms()]
        row["to_laminin"] = round(min_heavy(target, atoms), 2)
        for res in (176, 178):
            row[f"Asp_Arg{res}_to_laminin"] = round(
                min_heavy(chain[res - OFFSET], atoms), 2)
    return row


def propeller_rmsd(ref_chain, mob_chain, lo=24, hi=258):
    """CA RMSD over the modelled part of the beta-propeller."""
    def cas(chain):
        out = {}
        for num in range(lo, hi + 1):
            res = chain.child_dict.get((" ", num - OFFSET, " "))
            if res is not None and "CA" in res:
                out[num] = res["CA"]
        return out
    a, b = cas(ref_chain), cas(mob_chain)
    shared = sorted(set(a) & set(b))
    sup = Superimposer()
    sup.set_atoms([a[i] for i in shared], [b[i] for i in shared])
    return round(sup.rms, 2), len(shared)


def local_comparison(ref_chain, mob_chain, radius=10.0):
    """Superpose on the CA atoms around Arg153, then compare the side chain."""
    centre = ref_chain[TARGET - OFFSET]["CA"].coord
    pairs = []
    for res in ref_chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        num = res.id[1]
        other = mob_chain.child_dict.get((" ", num, " "))
        if other is None or "CA" not in other:
            continue
        if np.linalg.norm(res["CA"].coord - centre) < radius:
            pairs.append((res["CA"], other["CA"]))
    sup = Superimposer()
    sup.set_atoms([p[0] for p in pairs], [p[1] for p in pairs])
    rot, tran = sup.rotran
    side = ["CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"]
    ref_res, mob_res = ref_chain[TARGET - OFFSET], mob_chain[TARGET - OFFSET]
    diff = [np.linalg.norm(ref_res[a].coord - (np.dot(mob_res[a].coord, rot) + tran))
            for a in side]
    return (round(sup.rms, 2), len(pairs),
            round(float(np.sqrt(np.mean(np.square(diff)))), 2))


def main():
    RESULTS.mkdir(exist_ok=True)
    seq = canonical_sequence()
    rows, extra = [], {}

    xray = load(DATA / "7CEB.cif")
    cryoem = load(DATA / "7CEC.cif")
    for name, model in (("7CEB", xray), ("7CEC", cryoem)):
        n = check_offset(model["A"], seq)
        if n:
            print(f"{name}: numbering checked on {n} residues up to canonical 258")

    rows.append(measure("7CEB (X-ray, 2.89 A)", xray, "B"))
    rows.append(measure("7CEC (cryo-EM, 3.9 A)", cryoem, "B",
                        laminin_chains=("C", "D", "E")))

    models = []
    for k in range(5):
        path = DATA / f"fold_itga6_itgb4_headpiece_model_{k}.cif"
        if not path.exists():
            continue
        model = load(path)
        models.append(model)
        rows.append(measure(f"AlphaFold 3 model_{k}", model, "B"))

    extra["7CEB_vs_7CEC_propeller_CA_rmsd"] = propeller_rmsd(xray["A"], cryoem["A"])
    extra["model_vs_7CEB"] = [
        {"model": k,
         "propeller_CA_rmsd": propeller_rmsd(xray["A"], m["A"]),
         "local_CA_rmsd_n_sidechain_rmsd": local_comparison(xray["A"], m["A"])}
        for k, m in enumerate(models)]

    (RESULTS / "measurements_arg153.json").write_text(
        json.dumps({"rows": rows, "comparisons": extra}, indent=1))

    fields = ["structure", "residue", "rsa", "bfactor_or_plddt", "shortest_contact",
              "second_contact", "to_Asp171_carboxylate", "to_Asp176",
              "to_beta_subunit", "to_laminin"]
    lines = [",".join(fields)]
    for row in rows:
        contacts = row["polar_contacts"]
        cells = [row["structure"], row["residue"], row["rsa"], row["bfactor_or_plddt"],
                 f'{contacts[0]["to"]} {contacts[0]["distance"]}' if contacts else "",
                 f'{contacts[1]["to"]} {contacts[1]["distance"]}' if len(contacts) > 1 else "",
                 row["to_Asp171_carboxylate"], row["to_Asp176"],
                 row["to_beta_subunit"], row.get("to_laminin", "")]
        lines.append(",".join(f'"{c}"' if "," in str(c) else str(c) for c in cells))
    (RESULTS / "measurements_arg153.csv").write_text("\n".join(lines) + "\n")

    for row in rows:
        print(f'{row["structure"]:<26} RSA {row["rsa"]:<6} '
              f'Asp176 {row["to_Asp176"]:<6} beta {row["to_beta_subunit"]:<6} '
              f'{row["polar_contacts"][0]["to"] if row["polar_contacts"] else "-"}')
    print("\nwritten to", RESULTS)


if __name__ == "__main__":
    main()
