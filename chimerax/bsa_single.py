"""ChimeraX session: one nanobody with its CDRs identified (coloured, transparent
CDR surfaces; optional 3D text labels with CXB_LABELS=1), same palette and view as the ensemble.

  CXB_ID=12pg_C CXB_OUT=results/chimerax/single_12pg_C.cxs \
  $CHIMERAX --nogui --exit \
      chimerax_bsa_single.py
"""
import os
import sys

import numpy as np
from chimerax.core.commands import run
from chimerax.geometry import Place
from chimerax.graphics import OrthographicCamera

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import NEUTRALS, palette  # noqa: E402

VID = os.environ.get("CXB_ID", "12pg_C")
OUT = os.environ.get("CXB_OUT", f"results/chimerax/single_{VID}.cxs")
PAL_NAME, P = palette()
CDR = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}
LABEL_INK = "#2b2b2b"


def c(cmd):
    return run(session, cmd, log=False)


c("close session")
c(f"open '{os.path.abspath(f'results/aligned/{VID}.pdb')}'")
c(f"rename #1 '{VID} nanobody'")
m = session.models.list()[0]

# colours (after open, so ChimeraX's auto-colouring doesn't override them)
c("hide atoms")
c("cartoon #1")
c("cartoon style #1 xsection oval width 1.6 thickness 0.5")
c(f"color #1 {NEUTRALS['fw_rest']} target c")
for name, (lo, hi) in CDR.items():
    c(f"name frozen {name.lower()} #1:{lo}-{hi}")
    c(f"color {name.lower()} {P[name]} target c")
c("name frozen framework #1 & ~(cdr1 | cdr2 | cdr3)")

# transparent CDR surfaces (no framework surface)
c("surface #1 & (cdr1 | cdr2 | cdr3)")
for name in CDR:
    c(f"color {name.lower()} {P[name]} target s")
c("transparency #1 70 target s")

# view: same rule as the ensemble (CDRs up, looking along the domain's
# thinnest axis), so this structure and the ensemble line up
xyz = m.atoms.scene_coords
nums = m.atoms.residues.numbers
centre = xyz.mean(0)
in_cdr = np.array([any(lo <= n <= hi for lo, hi in CDR.values()) for n in nums])
up = xyz[in_cdr].mean(0) - centre
up /= np.linalg.norm(up)
ca = m.atoms[m.atoms.names == "CA"].scene_coords
side = np.linalg.svd(ca - ca.mean(0))[2][2]
side = side - side.dot(up) * up
z = side / np.linalg.norm(side)
x = np.cross(up, z)
cam = OrthographicCamera()
cam.position = Place(axes=[x, up, z], origin=centre + 300 * z)
session.main_view.camera = cam

# labels (off by default; CXB_LABELS=1 to add): next to the loop tip (CDR residue furthest along 'up'), pushed
# outward to the side the loop leans towards
for name, (lo, hi) in (CDR.items() if os.environ.get("CXB_LABELS") == "1" else []):
    res = [r for r in m.residues if lo <= r.number <= hi and not r.insertion_code]
    tip = max(res, key=lambda r: (r.atoms.scene_coords.mean(0) - centre).dot(up))
    tip_xyz = tip.atoms.scene_coords.mean(0) - centre
    sx = 1 if tip_xyz.dot(x) >= 0 else -1
    dx = 2.0 if sx > 0 else -9.0           # text grows rightwards from anchor
    c(f"label #1:{tip.number} residues text {name} height 2.6 "
      f"color {LABEL_INK} offset {dx},2.5,4 font Arial")

c("set bgColor white")
c("lighting soft")
c(f"graphics silhouettes true width 1.5 color {NEUTRALS['outline']}")
c("view pad 0.15")

os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
c(f"save '{os.path.abspath(OUT)}'")
print(f"saved {OUT}  palette={PAL_NAME}", flush=True)
