"""Build ChimeraX sessions (.cxs) for the BSA example complexes.

Input: <id>_nanobody.pdb and <id>_antigen.pdb (already oriented: antigen on
top = +y, viewer on +z) exported from the PyMOL sessions.
Same look as the PyMOL renders: antigen grey surface, nanobody cartoon with
CDR1/2/3 in the bar colours, framework pale except residues within 4.5 A of
the antigen (bar framework colour).

  CXB_DIR=results/chimerax/examples \
  $CHIMERAX --nogui --exit \
      chimerax_bsa_examples.py
(headless: sessions only; with the GUI it also saves <id>_chimerax.png)
"""
import os

from chimerax.core.commands import run

folder = os.environ.get("CXB_DIR", "results/chimerax/examples")
headless = session.main_view.render is None
ids = ["3g9a_B", "8h5u_B", "9fww_B", "8k33_B"]

import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import NEUTRALS, palette  # noqa: E402

_name, _P = palette()
COL = {"cdr1": _P["CDR1"], "cdr2": _P["CDR2"], "cdr3": _P["CDR3"],
       "fw_contact": _P["Framework"], "fw_rest": NEUTRALS["fw_rest"],
       "antigen": NEUTRALS["antigen"]}

for vid in ids:
    c = lambda cmd: run(session, cmd, log=False)  # noqa: E731
    c("close session")
    c(f"open {os.path.join(folder, vid + '_nanobody.pdb')}")   # -> #1
    c(f"open {os.path.join(folder, vid + '_antigen.pdb')}")    # -> #2
    c("rename #1 nanobody")
    c("rename #2 antigen")

    # named selections (Select > Named Selections, or use the names in commands)
    c("name frozen cdr1 #1:27-38")
    c("name frozen cdr2 #1:56-65")
    c("name frozen cdr3 #1:105-117")
    c("name frozen fw_contact (#1 & (#2 :<4.5)) & ~(cdr1 | cdr2 | cdr3)")
    c("name frozen fw_rest #1 & ~(cdr1 | cdr2 | cdr3 | fw_contact)")

    c("hide atoms")
    c("hide #2 cartoons")
    c("cartoon #1")
    c("cartoon style #1 xsection oval width 1.6 thickness 0.5")
    for sel in ("fw_rest", "fw_contact", "cdr1", "cdr2", "cdr3"):
        c(f"color {sel} {COL[sel]} target c")
    c("surface #2")
    c(f"color #2 {COL['antigen']} target s")
    c("transparency #2 12 target s")
    # transparent surfaces on the CDRs and on the framework residues that
    # contact the antigen (red); no surface on the rest of the framework
    c("surface #1 & (cdr1 | cdr2 | cdr3 | fw_contact)")
    for sel in ("cdr1", "cdr2", "cdr3", "fw_contact"):
        c(f"color {sel} {COL[sel]} target s")
    c("transparency #1 70 target s")

    c("set bgColor white")
    c("lighting soft")
    c(f"graphics silhouettes true width 1.5 color {NEUTRALS['outline']}")
    # coordinates are pre-rotated: look down -z with +y up, orthographic
    from chimerax.graphics import OrthographicCamera
    from chimerax.geometry import Place
    cam = OrthographicCamera()
    cam.position = Place(origin=(0, 0, 500))
    session.main_view.camera = cam
    c("view #1 | (#2 & (#1 :<10)) pad 0.06")

    out = os.path.join(folder, f"{vid}.cxs")
    c(f"save {out} includeMaps false")
    if not headless:
        c(f"save {os.path.join(folder, vid + '_chimerax.png')} width 1200 "
          "height 1400 supersample 3 transparentBackground true")
    from chimerax.core.commands import run as _run
    objs = _run(session, "select fw_contact", log=False)
    res = sorted({r.number for r in session.selection.items("atoms")[0].residues}) \
        if session.selection.items("atoms") else []
    _run(session, "select clear", log=False)
    print("saved", out, "| fw_contact residues:", res, flush=True)
