"""Compact workflow schematic sized for a figure panel (print size, text >= 7 pt).

  python src/make_workflow_panel.py
Writes results/bsa/workflow/workflow_panel_strip.{pdf,svg,png}   7.2 x 2.5 in, 1 row
       results/bsa/workflow/workflow_panel_grid.{pdf,svg,png}    4.8 x 3.9 in, 3 x 2
Run after render_workflow_images.py and render_bsa_examples.py.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import (Circle, Ellipse, FancyArrowPatch,  # noqa: E402
                                FancyBboxPatch, Rectangle)
from PIL import Image  # noqa: E402

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
from bsa_palettes import palette  # noqa: E402

_, P = palette()
OUTDIR = "results/bsa/workflow"
INK, INK2, EDGE = "#1f1f1f", "#55544f", "#cfcdc6"
plt.rcParams["font.family"] = [os.environ.get("FIG_FONT", "Arial"), "DejaVu Sans"]
plt.rcParams["svg.fonttype"] = "none"     # keep text editable in Illustrator
plt.rcParams["pdf.fonttype"] = 42

TITLE_PT, TEXT_PT, SMALL_PT, NUM_PT = 8.5, 7, 7, 7

# ---- numbers from the pipeline -----------------------------------------------
pts = pd.read_csv("results/bsa/region_ranking.csv")
bsa = pd.read_csv("results/bsa/cdr_bsa.csv")
n_final = len(pts)
n_cdr3 = int((pts.top == "CDR3").sum())
n_fw2 = int(((pts.top == "Framework") | (pts.second == "Framework")).sum())
# step counts written by the pipeline (results/pipeline_counts.json)
C = json.load(open("results/pipeline_counts.json"))
n_ag = C["with_antigen"]
n_num = C["numbered"]
N_SABDAB, N_SEL, N_QC = C["summary_rows"], C["selected"], C["qc_pass"]

STEPS = [
    ("Collect", [f"{N_SEL} of {N_SABDAB:,} chains", "X-ray ≤2.5 Å, unique CDRs"]),
    ("Number", [f"{n_num} IMGT-numbered", "CDR1 · CDR2 · CDR3"]),
    ("Superpose", [f"{N_QC} pass QC", "framework-only fit"]),
    ("Pair antigen", [f"{n_ag} with antigen", f"→ {n_final} protein Ag"]),
    ("Measure BSA", ["per CDR & FW", "SASA free − bound"]),
    ("Analyse", [f"CDR3 top: {n_cdr3}/{n_final}",
                 f"FW in top 2: {100 * n_fw2 / n_final:.0f}%"]),
]


def rgba_crop(path):
    im = Image.open(path).convert("RGBA")
    bb = im.getchannel("A").getbbox()
    return im.crop(bb) if bb else im


def show_img(fig, path, box):
    ax = fig.add_axes(box)
    im = rgba_crop(path)
    ax.imshow(im)
    ax.set_xlim(0, im.width)
    ax.set_ylim(im.height, 0)
    ax.set_aspect("equal", anchor="C")
    ax.axis("off")


def draw_db(fig, box):
    ax = fig.add_axes(box)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 12)
    ax.set_aspect("equal", anchor="C")
    ax.axis("off")
    for yy in (1.2, 4.4, 7.6):
        ax.add_patch(Rectangle((1.5, yy), 7, 2.8, fc="#e9e7e1", ec=INK2, lw=0.8))
        ax.add_patch(Ellipse((5, yy), 7, 1.6, fc="#e9e7e1", ec=INK2, lw=0.8))
    ax.add_patch(Ellipse((5, 10.4), 7, 1.6, fc="#f6f5f1", ec=INK2, lw=0.8))
    ax.text(5, 5.7, "SAbDab", ha="center", va="center", fontsize=SMALL_PT,
            fontweight="bold", color=INK)


def draw_bars(fig, box):
    b = bsa.set_index("id").loc["8k33_B"]
    v = [b.bsa_CDR1, b.bsa_CDR2, b.bsa_CDR3, b.bsa_framework]
    v = [100 * x / b.bsa_nanobody for x in v]
    ax = fig.add_axes(box)
    ax.bar(range(4), v, color=[P["CDR1"], P["CDR2"], P["CDR3"], P["Framework"]],
           edgecolor="black", linewidth=0.3, width=0.72)
    ax.set_xticks(range(4), ["1", "2", "3", "FW"], fontsize=SMALL_PT, color=INK)
    ax.set_yticks([])
    ax.set_ylim(0, max(v) * 1.15)
    ax.tick_params(length=0, pad=1.5)
    ax.set_ylabel("% BSA", fontsize=SMALL_PT, color=INK, labelpad=1)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.set_facecolor("none")


def draw_scatter(fig, box):
    ax = fig.add_axes(box)
    order = ["CDR3", "CDR2", "CDR1", "Framework"]
    for g in order:
        s = pts[pts.top == g]
        ax.scatter(s.top_val, s.second_val, s=2.2, c=P[g], edgecolors="black",
                   linewidths=0.1, zorder=3 if g != "CDR3" else 2)
    lim = max(pts.top_val.max(), pts.second_val.max()) * 1.03
    ax.plot([0, lim], [0, lim], ls=(0, (3, 2)), lw=0.5, c="#8a8984", zorder=1)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal", anchor="C")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("1st region", fontsize=SMALL_PT, color=INK, labelpad=1.5)
    ax.set_ylabel("2nd region", fontsize=SMALL_PT, color=INK, labelpad=1.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.6)
    ax.set_facecolor("none")


def build(layout):
    if layout == "strip":
        W, H = 7.2, 2.5
        ncol, nrow = 6, 1
        ncards, x0, gap_x, gap_y = 6, 0.05, 0.12, 0
        cw = (W - 2 * x0 - (ncards - 1) * gap_x) / ncards     # fits exactly
        ch, y_top = 2.08, 2.44
    else:  # grid
        W, H = 4.8, 3.9
        ncol, nrow = 3, 2
        x0, gap_x, gap_y = 0.05, 0.16, 0.2
        cw = (W - 2 * x0 - 2 * gap_x) / 3
        ch, y_top = 1.72, 3.66            # colour key sits above the cards
    fig = plt.figure(figsize=(W, H), dpi=600)
    fig.patch.set_facecolor("white")
    bg = fig.add_axes([0, 0, 1, 1])
    bg.set_xlim(0, W)
    bg.set_ylim(0, H)
    bg.axis("off")

    def F(x, y, w, h):  # inches -> figure fraction box
        return [x / W, y / H, w / W, h / H]

    cards = []
    for i, (title, lines) in enumerate(STEPS):
        r, c = divmod(i, ncol)
        x = x0 + c * (cw + gap_x)
        y = y_top - (r + 1) * ch - r * gap_y
        cards.append((x, y))
        bg.add_patch(FancyBboxPatch((x, y), cw, ch,
                                    boxstyle="round,pad=0,rounding_size=0.07",
                                    fc="white", ec=EDGE, lw=0.6))
        bg.add_patch(Circle((x + 0.13, y + ch - 0.13), 0.085, fc=INK, ec="none"))
        bg.text(x + 0.13, y + ch - 0.13, str(i + 1), color="white",
                fontsize=NUM_PT, fontweight="bold", ha="center", va="center")
        bg.text(x + 0.26, y + ch - 0.13, title, fontsize=TITLE_PT,
                fontweight="bold", color=INK, va="center")
        for k, ln in enumerate(lines):
            bg.text(x + cw / 2, y + 0.27 - k * 0.15, ln, fontsize=TEXT_PT,
                    color=INK if k == 0 else INK2, ha="center", va="center",
                    fontweight="bold" if k == 0 else "normal")

        # image box: between title row and text lines
        ix, iy = x + 0.05, y + 0.42
        iw, ih = cw - 0.1, ch - 0.42 - 0.27
        box = F(ix, iy, iw, ih)
        if i == 0:
            draw_db(fig, F(ix + iw * 0.18, iy + ih * 0.08, iw * 0.64, ih * 0.84))
        elif i == 1:
            show_img(fig, "results/bsa/workflow/single_nanobody.png", box)
        elif i == 2:
            show_img(fig, "results/bsa/workflow/ensemble_qc.png", box)
        elif i == 3:
            show_img(fig, "results/bsa/example_renders/8h5u_B.png", box)
        elif i == 4:
            draw_bars(fig, F(ix + 0.2, iy + 0.12, iw - 0.28, ih - 0.2))
        else:
            draw_scatter(fig, F(ix + 0.2, iy + 0.13, iw - 0.26, ih - 0.18))

    # arrows between consecutive cards in the same row; row break = elbow
    def arrow(p0, p1):
        bg.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=7,
                                     lw=0.9, color=INK2, shrinkA=0, shrinkB=0))

    for i in range(len(cards) - 1):
        (xa, ya), (xb, yb) = cards[i], cards[i + 1]
        if abs(ya - yb) < 1e-6:
            arrow((xa + cw + 0.015, ya + ch / 2), (xb - 0.015, yb + ch / 2))
        else:
            gy = ya - gap_y / 2
            xs, xe = xa + cw / 2, xb + cw / 2
            bg.plot([xs, xs, xe], [ya - 0.01, gy, gy], c=INK2, lw=0.9)
            arrow((xe, gy), (xe, yb + ch + 0.012))

    # colour key along the bottom
    ky = 0.12 if layout == "strip" else H - 0.11
    names = [("CDR1", P["CDR1"]), ("CDR2", P["CDR2"]), ("CDR3", P["CDR3"]),
             ("Framework", P["Framework"])]
    total = sum(0.16 + 0.05 * len(n) + 0.18 for n, _ in names)
    kx = (W - total) / 2
    for n, col in names:
        bg.add_patch(FancyBboxPatch((kx, ky - 0.045), 0.09, 0.09,
                                    boxstyle="round,pad=0,rounding_size=0.015",
                                    fc=col, ec="black", lw=0.3))
        bg.text(kx + 0.13, ky, n, fontsize=SMALL_PT, color=INK, va="center")
        kx += 0.16 + 0.05 * len(n) + 0.18

    out = os.path.join(OUTDIR, f"workflow_panel_{layout}")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(f"{out}.{ext}", facecolor="white")
    plt.close(fig)
    print("wrote", out, f"({W} x {H} in)")


for lay in ("strip", "grid"):
    build(lay)
