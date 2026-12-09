"""ChimeraX session: CDR-loop ensemble of the 439 VHH-protein complexes used in
the BSA analysis, framework-superposed (results/aligned), in the BSA palette.

  #1      reference nanobody (12pg_C): grey framework cartoon + its CDRs
  #2      CDR loops, grouped by which region is most buried in that complex
  #2.1    CDR3 most buried      #2.2  CDR2 most buried
  #2.3    CDR1 most buried      #2.4  Framework most buried (side-on binders)
          each child = one nanobody (named by PDB_chain), CDRs + 1 flank residue
          CDR loops as tubes + transparent CDR surfaces (CXB_SURF_TRANSPARENCY,
          default 80 %), both in the region colours

  CXB_OUT=results/chimerax/bsa_ensemble.cxs \
  $CHIMERAX --nogui --exit \
      chimerax_bsa_ensemble.py
"""
import csv
import os
import sys

import numpy as np
from chimerax.core.commands import run
from chimerax.core.models import Model
from chimerax.pdb import open_pdb

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import NEUTRALS, palette  # noqa: E402

OUT = os.environ.get("CXB_OUT", "results/chimerax/bsa_ensemble.cxs")
REF = "12pg_C"
PAL_NAME, P = palette()
CDR = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}
FLANK = [(26, 39), (55, 66), (104, 118)]     # CDRs + 1 residue each side
GROUPS = ["CDR3", "CDR2", "CDR1", "Framework"]


def c(cmd):
    return run(session, cmd, log=False)




def in_ranges(n, ranges):
    return any(lo <= n <= hi for lo, hi in ranges)




rows = list(csv.DictReader(open("results/bsa/region_ranking.csv")))
c("close session")

# --- #1 reference framework ---------------------------------------------------
ref, _ = open_pdb(session, f"results/aligned/{REF}.pdb")
ref = ref[0]
ref.name = f"reference framework ({REF})"
session.models.add([ref])

# --- #2 loops, grouped by most-buried region -----------------------------------
top = Model("CDR loops (439 VHH-antigen complexes)", session)
session.models.add([top])
groups = {}
for g in GROUPS:
    n = sum(1 for r in rows if r["top"] == g)
    groups[g] = Model(f"{g} most buried (n={n})", session)
session.models.add(list(groups.values()), parent=top)

for i, r in enumerate(rows, 1):
    s = open_pdb(session, f"results/aligned/{r['id']}.pdb")[0][0]
    s.name = f"{r['id']}  {r['antigen_name'][:40]}"
    keep = np.array([in_ranges(res.number, FLANK) for res in s.residues])
    s.residues[~keep].atoms.delete()
    s.residues.ss_types = 0                       # draw loops as plain tubes
    session.models.add([s], parent=groups[r["top"]])
    if i % 100 == 0:
        print(f"{i}/{len(rows)} loaded", flush=True)

# --- look ------------------------------------------------------------------
c("hide atoms")
c("cartoon")
c("cartoon style #2 thickness 0.35")
c("cartoon style #1 xsection oval width 1.6 thickness 0.5")
# colour AFTER all models are added: ChimeraX auto-colours structures when they
# are added to the session, which overwrites any earlier ribbon colours
c(f"color #1,2 {NEUTRALS['fw_rest']} target c")
c(f"color #1,2 & :27-38 {P['CDR1']} target c")
c(f"color #1,2 & :56-65 {P['CDR2']} target c")
c(f"color #1,2 & :105-117 {P['CDR3']} target c")

# transparent CDR surfaces on every loop set (#2), patches over CDR residues
# only (the flank residues are still enclosed, just not shown)
# 439 surfaces are stored triangle-by-triangle in a session (grid 0.5 -> ~700
# MB), so default to a coarse grid; CXB_SURFACES=0 skips them entirely.
SURF_TRANSPARENCY = int(os.environ.get("CXB_SURF_TRANSPARENCY", 80))
SURF_GRID = float(os.environ.get("CXB_SURF_GRID", 1.5))
SURF_CMDS = [
    f"surface #2 & :27-38,56-65,105-117 gridSpacing {{grid}}",
    f"color #2 & :27-38 {P['CDR1']} target s",
    f"color #2 & :56-65 {P['CDR2']} target s",
    f"color #2 & :105-117 {P['CDR3']} target s",
    f"transparency #2 {SURF_TRANSPARENCY} target s",
]
if os.environ.get("CXB_SURFACES", "1") != "0":
    for cmd in SURF_CMDS:
        c(cmd.format(grid=SURF_GRID))
# command file to add surfaces to a surface-free session on demand
cxc = os.path.join(os.path.dirname(os.path.abspath(OUT)), "add_cdr_surfaces.cxc")
with open(cxc, "w") as fh:
    fh.write("# Add transparent CDR surfaces to bsa_ensemble_no_surfaces.cxs\n"
             "# gridSpacing: 0.5 = finest/slowest, 1.5 = coarse/fast\n")
    for cmd in SURF_CMDS:
        fh.write(cmd.format(grid=1.0) + "\n")
c("set bgColor white")
c("lighting soft")
c(f"graphics silhouettes true width 1.2 color {NEUTRALS['outline']}")

# side view, CDRs up: up = reference domain centre -> CDR centre
xyz = ref.atoms.scene_coords
nums = ref.atoms.residues.numbers
centre = xyz.mean(0)
cdr_c = xyz[np.array([in_ranges(n, list(CDR.values())) for n in nums])].mean(0)
up = (cdr_c - centre) / np.linalg.norm(cdr_c - centre)
ca = ref.atoms[ref.atoms.names == "CA"].scene_coords
side = np.linalg.svd(ca - ca.mean(0))[2][2]       # thinnest axis of the domain
side = side - side.dot(up) * up
z = side / np.linalg.norm(side)
x = np.cross(up, z)
from chimerax.geometry import Place  # noqa: E402
from chimerax.graphics import OrthographicCamera  # noqa: E402
cam = OrthographicCamera()
cam.position = Place(axes=[x, up, z], origin=centre + 300 * z)
session.main_view.camera = cam
c("view")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
c(f"save '{os.path.abspath(OUT)}'")
print(f"saved {OUT}  palette={PAL_NAME}  structures={len(rows)}", flush=True)
