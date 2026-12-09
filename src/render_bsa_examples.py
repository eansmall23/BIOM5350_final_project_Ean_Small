"""Render each example complex for the BSA bar figure: antigen as grey surface
(trimmed to what is near the nanobody), nanobody cartoon: CDRs in the bar
colours, framework pale except framework residues contacting the antigen
(any atom within 4.5 A), which take the framework bar colour. Side view: antigen on top, nanobody
long axis in the image plane, so tip-on vs side-on binding is visible.

  pymol -cq src/render_bsa_examples.py -- 3g9a_B 8h5u_B 9fww_B 8k33_B
"""
import csv
import os
import sys

import numpy as np
from pymol import cmd

ids = [a for a in sys.argv[1:] if not a.startswith("-") and "_" in a
       and not a.endswith(".py")] or ["3g9a_B", "8h5u_B", "9fww_B", "8k33_B"]
sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import NEUTRALS, palette  # noqa: E402

OUT = os.environ.get("BSA_RENDER_DIR", "results/bsa/example_renders")
os.makedirs(OUT, exist_ok=True)
rows = {r["id"]: r for r in csv.DictReader(open("results/bsa/cdr_bsa.csv"))}

_name, _P = palette()
hx = lambda h: "0x" + h.lstrip("#")  # noqa: E731
COL = {"cdr1": hx(_P["CDR1"]), "cdr2": hx(_P["CDR2"]), "cdr3": hx(_P["CDR3"]),
       "fw": hx(_P["Framework"]), "fw_pale": hx(NEUTRALS["fw_rest"])}
IMGT = {"cdr1": "27-38", "cdr2": "56-65", "cdr3": "105-117"}


def unit(v):
    return v / np.linalg.norm(v)


def apply_rotation(R, center):
    """Rotate every object's coordinates: x' = R (x - center)."""
    for obj in cmd.get_object_list():
        xyz = cmd.get_coords(obj)
        cmd.load_coords((xyz - center) @ R.T, obj)


for vid in ids:
    r = rows[vid]
    cmd.reinitialize()
    cmd.load(f"results/vhh/{vid}.pdb", "nb")
    cmd.load(f"results/full_cif/{r['pdb']}.cif.gz", "cx")
    ag_ch = "+".join(r["antigen_chains"].split("|"))
    cmd.create("ag", f"cx and polymer and chain {ag_ch}")
    cmd.delete("cx")
    cmd.remove("hydro")

    nb = cmd.get_coords("nb")
    nb_c = nb.mean(0)
    # interface: antigen atoms within 5 A of the nanobody
    cmd.select("iface", "ag within 5 of nb")
    up = unit(cmd.get_coords("iface").mean(0) - nb_c)
    # nanobody long axis = first principal component of its CA atoms
    ca = cmd.get_coords("nb and name CA")
    axis = np.linalg.svd(ca - ca.mean(0))[2][0]
    view = np.cross(up, axis)
    if np.linalg.norm(view) < 0.2:  # axis ~ parallel to up: any perpendicular
        view = np.cross(up, [1, 0, 0] if abs(up[0]) < 0.9 else [0, 1, 0])
    z = unit(view)
    y = up
    x = unit(np.cross(y, z))
    R = np.vstack([x, y, z])          # rows = new axes
    apply_rotation(R, nb_c)

    # trim antigen to residues near the nanobody so it doesn't swamp the view
    cmd.remove("ag and not (byres (ag within 22 of nb))")

    # named selections so colours can be changed by hand in the saved session
    cmd.select("cdr1", f"nb and resi {IMGT['cdr1']}")
    cmd.select("cdr2", f"nb and resi {IMGT['cdr2']}")
    cmd.select("cdr3", f"nb and resi {IMGT['cdr3']}")
    cmd.select("fw_contact",
               "byres (nb within 4.5 of ag) and not (cdr1 or cdr2 or cdr3)")
    cmd.select("fw_rest", "nb and not (cdr1 or cdr2 or cdr3 or fw_contact)")
    cmd.delete("iface")

    cmd.hide("everything")
    cmd.show("cartoon", "nb")
    cmd.color(COL["fw_pale"], "nb")
    cmd.color(COL["fw"], "byres (nb within 4.5 of ag)")
    for reg, rng in IMGT.items():
        cmd.color(COL[reg], f"nb and resi {rng}")
    cmd.set("cartoon_transparency", 0)
    cmd.show("surface", "ag")
    cmd.set("surface_color", hx(NEUTRALS["antigen"]), "ag")
    cmd.set("transparency", 0.12, "ag")

    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.45)
    cmd.set("specular", 0.15)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_loop_radius", 0.35)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_trace_mode", 1)          # thin outlines separate pale shapes
    cmd.set("ray_trace_color", hx(NEUTRALS["outline"]))
    cmd.set("ray_trace_gain", 0.006)
    cmd.reset()            # identity rotation: y up, looking down -z
    v = list(cmd.get_view())
    v[:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    cmd.set_view(v)
    cmd.zoom("nb or (ag within 10 of nb)", 6, complete=1)
    v = list(cmd.get_view())
    v[:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    cmd.set_view(v)
    out = os.path.join(OUT, f"{vid}.png")
    cmd.png(out, width=1200, height=1400, dpi=300, ray=1)
    cmd.deselect()
    cmd.save(os.path.join(OUT, f"{vid}.pse"))
    cmd.save(os.path.join(OUT, f"{vid}_complex.pdb"), "nb or ag")
    print("wrote", out, "+ .pse + _complex.pdb")
