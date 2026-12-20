"""Panels A and B of Figure 2, rendered with PyMOL.

A  the alpha6beta1 headpiece bound to laminin-511 (PDB 7CEC), Fab fragments
   removed, with Arg153 and the laminin-binding residues Asp176 and Arg178
   shown as spheres;
B  the Arg153 pocket in the 2.89 A crystal structure (PDB 7CEB) with the
   top-ranked AlphaFold 3 model of the alpha6beta4 headpiece superposed on the
   CA atoms within 10 A of Arg153.

The script also prints the pixel coordinates of the atoms that the composing
script labels, so the labels follow the render instead of being placed by hand.

Usage:  python scripts/figure2_render_panels.py
Output: results/panels/A_overview.png, results/panels/B_pocket.png,
        results/panels/panel_anchors.json
"""
import json
from pathlib import Path

import numpy as np
from pymol import cmd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PANELS = ROOT / "results" / "panels"
OFFSET = 23
A_SIZE, B_SIZE = (1800, 1500), (1500, 1250)

COLOURS = {"a6": [0.80, 0.82, 0.85], "beta": [0.55, 0.72, 0.88],
           "lam": [0.93, 0.62, 0.25], "lamres": [0.85, 0.45, 0.00],
           "var": [0.78, 0.08, 0.08], "model": [0.95, 0.55, 0.75]}


def base_settings():
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_color", "grey35")
    cmd.set("ray_trace_gain", 0.4)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.45)
    cmd.set("specular", 0.1)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    for name, rgb in COLOURS.items():
        cmd.set_color(name, rgb)


def screen_position(selection, width, height):
    """Where an atom lands in the saved image, in pixels from the top left."""
    view = cmd.get_view()
    rotation = np.array(view[:9]).reshape(3, 3)
    origin, camera = np.array(view[12:15]), np.array(view[9:12])
    centre = np.array(cmd.get_coords(selection)).mean(axis=0)
    local = (centre - origin) @ rotation.T + camera
    fov = float(cmd.get("field_of_view"))
    visible_height = 2 * abs(camera[2]) * np.tan(np.radians(fov) / 2)
    visible_width = visible_height * width / height
    return [width / 2 + local[0] / visible_width * width,
            height / 2 - local[1] / visible_height * height]


def panel_a():
    cmd.reinitialize()
    cmd.load(str(DATA / "7CEC.cif"), "em")
    cmd.remove("hydro or solvent")
    cmd.remove("em and chain F+G+H+I")          # Fab fragments
    base_settings()
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("a6", "chain A")
    cmd.color("beta", "chain B")
    cmd.color("lam", "chain C+D+E")
    for resi, colour in ((153 - OFFSET, "var"), (148 - OFFSET, "grey30"),
                         ((176 - OFFSET), "lamres"), ((178 - OFFSET), "lamres")):
        cmd.show("spheres", f"chain A and resi {resi} and not name N+C+O")
        cmd.color(colour, f"chain A and resi {resi}")
    cmd.hide("cartoon", "chain C+D+E and not (byres (chain C+D+E within 22 of "
                        "(chain A and resi 1-236)))")
    cmd.hide("cartoon", "chain B and not (byres (chain B within 30 of "
                        "(chain A and resi 1-450)))")
    cmd.hide("cartoon", "chain A and resi 437-599")
    cmd.set("cartoon_transparency", 0.35, "chain C+D+E")
    cmd.orient("chain A and resi 1-450")
    cmd.turn("x", -90)
    cmd.zoom("(chain A and resi 1-450) or (chain C+D+E and (byres (chain C+D+E "
             "within 15 of (chain A and resi 1-236))))", 2)
    width, height = A_SIZE
    anchors = {name: screen_position(sel, width, height) for name, sel in {
        "Arg153": f"chain A and resi {153 - OFFSET} and name CZ",
        "laminin-binding": f"chain A and resi {176 - OFFSET} and name CG",
        "laminin": "chain C and (byres (chain C within 22 of (chain A and resi 1-236)))",
        "beta": "chain B and (byres (chain B within 30 of (chain A and resi 1-450)))",
        "propeller": "chain A and resi 1-220",
    }.items()}
    cmd.png(str(PANELS / "A_overview.png"), width=width, height=height, dpi=300, ray=1)
    return anchors


def panel_b():
    cmd.reinitialize()
    cmd.load(str(DATA / "7CEB.cif"), "xr")
    cmd.load(str(DATA / "fold_itga6_itgb4_headpiece_model_0.cif"), "af")
    cmd.remove("hydro or solvent or not polymer.protein")
    cmd.remove("xr and not chain A")
    cmd.remove("af and not chain A")
    cmd.alter("all", f"resv=resv+{OFFSET}")
    cmd.sort()
    cmd.remove("resi 260-700")
    rms = cmd.pair_fit("af and resi 120-190 and name CA",
                       "xr and resi 120-190 and name CA")
    print(f"local superposition of the model on 7CEB: CA RMSD {rms:.2f} A")
    base_settings()
    cmd.hide("everything")
    cmd.show("cartoon", "xr")
    cmd.color("grey90", "xr")
    cmd.set("cartoon_transparency", 0.55)
    pocket = "resi 100+135+155+170+171"
    cmd.show("sticks", f"xr and ({pocket} or resi 153) and not name N+C+O")
    cmd.show("sticks", "xr and resi 170 and name N+CA+C+O")
    cmd.show("sticks", "xr and resi 176+178 and not name N+C+O")
    cmd.show("sticks", "af and resi 153 and not name N+C+O")
    cmd.set("stick_radius", 0.28)
    cmd.set("stick_radius", 0.18, "af")
    cmd.set("stick_transparency", 0.25, "af")
    cmd.color("grey55", "xr and elem C")
    cmd.color("var", "xr and resi 153 and elem C")
    cmd.color("lamres", "xr and resi 176+178 and elem C")
    cmd.color("model", "af and elem C")
    cmd.color("blue", "elem N")
    cmd.color("red", "elem O")
    cmd.distance("salt_bridge", "xr and resi 153 and name NE+NH1+NH2",
                 "xr and resi 171 and name OD1+OD2", 3.3)
    cmd.distance("model_hbond", "af and resi 153 and name NE",
                 "xr and resi 170 and name O", 3.0)
    for obj in ("salt_bridge", "model_hbond"):
        cmd.hide("labels", obj)
    cmd.set("dash_color", "black", "salt_bridge")
    cmd.set("dash_color", [0.85, 0.3, 0.55], "model_hbond")
    cmd.set("dash_width", 3.0)
    cmd.set("dash_gap", 0.3)

    # a fixed, reproducible view: x along Arg153 CA->CZ, z normal to the
    # Arg153/Asp171 plane, centred on the pocket
    def centre(sel):
        return np.array(cmd.get_coords(sel)).mean(axis=0)
    ca, cz = centre("xr and resi 153 and name CA"), centre("xr and resi 153 and name CZ")
    cg = centre("xr and resi 171 and name CG")
    x = (cz - ca) / np.linalg.norm(cz - ca)
    z = np.cross(cz - ca, cg - ca)
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    view = list(cmd.get_view())
    view[0:9] = list(np.column_stack([x, y, z]).flatten())
    view[9:12] = [0, 0, -46]
    view[12:15] = list(centre("xr and resi 153+171+170+155+176"))
    view[15], view[16] = 28, 64
    cmd.set_view(view)
    width, height = B_SIZE
    anchors = {name: screen_position(sel, width, height) for name, sel in {
        "Arg153 (7CEB)": "xr and resi 153 and name CZ",
        "Arg153 (AF3)": "af and resi 153 and name CZ",
        "Asp171": "xr and resi 171 and name CG",
        "Gly170 O": "xr and resi 170 and name O",
        "Tyr155": "xr and resi 155 and name OH",
        "Asp100": "xr and resi 100 and name CG",
        "Asp176": "xr and resi 176 and name CG",
    }.items()}
    cmd.png(str(PANELS / "B_pocket.png"), width=width, height=height, dpi=300, ray=1)
    return anchors


def main():
    PANELS.mkdir(parents=True, exist_ok=True)
    anchors = {"A": panel_a(), "B": panel_b()}
    (PANELS / "panel_anchors.json").write_text(json.dumps(anchors, indent=1))
    print("written to", PANELS)


if __name__ == "__main__":
    main()
