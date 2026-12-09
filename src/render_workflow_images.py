"""Images for the workflow schematic: one nanobody with coloured CDRs, and the
CDR-loop ensemble of the 439 complexes, both in the BSA palette and the same
side view (CDRs up).

  ENSEMBLE=qc pymol -cq src/render_workflow_images.py
"""
import csv
import os
import sys

import numpy as np
from pymol import cmd

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import NEUTRALS, palette  # noqa: E402

OUT = "results/bsa/workflow"
os.makedirs(OUT, exist_ok=True)
_, P = palette()
hx = lambda h: "0x" + h.lstrip("#")  # noqa: E731
CDR = {"CDR1": "27-38", "CDR2": "56-65", "CDR3": "105-117"}
REF = "12pg_C"
TURN_Y = 60


def style():
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.45)
    cmd.set("specular", 0.15)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_color", hx(NEUTRALS["outline"]))
    cmd.set("ray_trace_gain", 0.006)
    cmd.set("cartoon_fancy_helices", 1)


def side_view_rotation(obj):
    """Rotation putting CDRs up (+y) and looking along the domain's thinnest axis."""
    xyz = cmd.get_coords(obj)
    centre = xyz.mean(0)
    cdr = cmd.get_coords(f"{obj} and resi {'+'.join(CDR.values())}")
    up = cdr.mean(0) - centre
    up /= np.linalg.norm(up)
    ca = cmd.get_coords(f"{obj} and name CA")
    side = np.linalg.svd(ca - ca.mean(0))[2][2]
    side -= side.dot(up) * up
    z = side / np.linalg.norm(side)
    x = np.cross(up, z)
    return np.vstack([x, up, z]), centre


def apply(R, centre):
    for o in cmd.get_object_list():
        nstate = cmd.count_states(o)
        for st in range(1, nstate + 1):
            xyz = cmd.get_coords(o, state=st)
            if xyz is not None:
                cmd.load_coords((xyz - centre) @ R.T, o, state=st)


def colour_regions(sel):
    cmd.color(hx(NEUTRALS["fw_rest"]), sel)
    for name, rng in CDR.items():
        cmd.color(hx(P[name]), f"({sel}) and resi {rng}")


def png(name, w, h):
    v = list(cmd.get_view())
    v[:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    cmd.set_view(v)
    cmd.turn("y", TURN_Y)      # 60 deg: CDR1 left, CDR3 centre, CDR2 right
    cmd.png(os.path.join(OUT, name), width=w, height=h, dpi=300, ray=1)
    print("wrote", name)


# --- 1. single nanobody, CDRs coloured ----------------------------------------
cmd.reinitialize()
style()
cmd.load(f"results/aligned/{REF}.pdb", "nb")
R, c = side_view_rotation("nb")
apply(R, c)
cmd.hide("everything")
cmd.show("cartoon")
cmd.set("cartoon_loop_radius", 0.35)
colour_regions("nb")
cmd.reset()
cmd.zoom("nb", 3, complete=1)
png("single_nanobody.png", 1000, 1200)

# --- 2. ensemble: reference framework + CDR-loop sets ----------------------
cmd.reinitialize()
style()
# ENSEMBLE=qc: all 600 structures that passed superposition QC (workflow card 3)
# otherwise: the 439 protein/peptide complexes (panel b / BSA set)
if os.environ.get("ENSEMBLE") == "qc":
    ids = sorted(r["id"] for r in csv.DictReader(open("results/superposition_qc.csv"))
                 if r["qc"] == "pass")
else:
    ids = [r["id"] for r in csv.DictReader(open("results/bsa/region_ranking.csv"))]
print(len(ids), "structures in ensemble")
cmd.load(f"results/aligned/{REF}.pdb", "ref")
for i in ids:
    cmd.load(f"results/aligned/{i}.pdb", "tmp")
    cmd.remove("tmp and not resi 26-39+55-66+104-118")
    cmd.create("loops", "tmp", 1, -1)
    cmd.delete("tmp")
R, c = side_view_rotation("ref")
apply(R, c)
cmd.alter("loops", "ss='L'")
cmd.hide("everything")
cmd.show("cartoon")
cmd.set("cartoon_loop_radius", 0.18, "loops")
cmd.set("cartoon_loop_radius", 0.35, "ref")
colour_regions("all")
cmd.set("all_states", 1)
cmd.set("antialias", 1)
cmd.set("cartoon_sampling", 5)
cmd.reset()
cmd.zoom("all", 2, complete=1)
png("ensemble_qc.png" if os.environ.get("ENSEMBLE") == "qc"
    else "ensemble.png", 1200, 1200)
