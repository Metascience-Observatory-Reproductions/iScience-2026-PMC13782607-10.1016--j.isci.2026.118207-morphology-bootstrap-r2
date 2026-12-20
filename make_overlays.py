"""Overlay the generated values on Figure 3 of the article PDF.

Left: Figure 3 as published. Right: the same figure with
  - a red ring around every blue point whose x position replay.py reproduces,
  - a black + at the generated value (0.1 + 0.55 u of numpy default_rng(123)), drawn at the
    point's own y and at the x position of the generated value (same axis calibration as
    extract_figure_points.py: the figure's gridlines and tick labels, axes.csv),
  - a grey ring around every point that is not reproduced (the 17 red, highlighted features).

Writes overlays/figure_3_overlay.png. Needs PyMuPDF, NumPy and matplotlib, and the article PDF in
sources/. Run extract_figure_points.py and replay.py first (this reads their CSV files).
"""
import csv
from pathlib import Path

import fitz
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--j.isci.2026.118207.pdf"
POINTS = HERE / "iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv"
OUT = HERE / "overlays"
ZOOM = 6  # render scale (pixels per pt)
PAGE = 5
CLIP = fitz.Rect(62, 86, 552, 372)   # Figure 3: title, both axes with labels, legend, every point


def main():
    OUT.mkdir(exist_ok=True)
    ax_rows = list(csv.DictReader(open(HERE / "axes.csv")))
    gx = [(float(a["tick_label"]), float(a["gridline_pt"])) for a in ax_rows if a["axis"] == "x"]
    bx, ax0 = np.polyfit([v for v, _ in gx], [p for _, p in gx], 1)          # x_pt = ax0 + bx * value
    pts = {p["point"]: p for p in csv.DictReader(open(POINTS))}
    comp = list(csv.DictReader(open(HERE / "compare.csv")))
    tol = 3e-6                                                               # replay.py's TOL_FIG
    rep = [c for c in comp if c["figure_point"] and pts[c["figure_point"]]["inside_axes"] == "1"
           and abs(float(c["figure_diff"])) <= tol]
    rep_ids = {c["figure_point"] for c in rep}
    other = [p for p in pts.values() if p["point"] not in rep_ids and p["inside_axes"] == "1"]
    worst = max(abs(float(c["figure_diff"])) for c in rep)
    n_all = sum(p["inside_axes"] == "1" for p in pts.values())

    page = fitz.open(PDF)[PAGE - 1]
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=CLIP)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]
    ext = [CLIP.x0, CLIP.x1, CLIP.y1, CLIP.y0]

    w_in = 7.5
    h_in = 7.5 * CLIP.height / CLIP.width + 1.0
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=160)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(CLIP.x0, CLIP.x1)
        ax.set_ylim(CLIP.y1, CLIP.y0)
        ax.axis("off")
    axes[0].set_title("Figure 3 as published", fontsize=11)
    axes[1].set_title(f"Figure 3: {len(rep)} of {n_all} points reproduced by NumPy default_rng(123).random()",
                      fontsize=11)
    ax = axes[1]
    ax.scatter([float(p["x_pt"]) for p in other], [float(p["y_pt"]) for p in other], s=34,
               facecolors="none", edgecolors="0.45", linewidths=0.9)
    ax.scatter([float(pts[c["figure_point"]]["x_pt"]) for c in rep], [float(pts[c["figure_point"]]["y_pt"]) for c in rep],
               s=34, facecolors="none", edgecolors="#d62728", linewidths=0.9)
    ax.scatter([ax0 + bx * float(c["figure_generated"]) for c in rep],
               [float(pts[c["figure_point"]]["y_pt"]) for c in rep], s=16, marker="+", color="black", linewidths=0.7)
    ax.annotate("blue points: draws 0-75\nx = 0.1 + 0.55 u", (125, 340), ha="left", va="bottom", fontsize=7,
                color="#d62728", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#d62728", lw=0.5, alpha=0.9))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published point, x reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (0.1 + 0.55 u)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", label="published point, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.5, frameon=False)
    fig.text(0.5, 0.055, f"max |published - generated| in this figure: {worst:.1e} R\u00b2 units "
             f"({worst * bx:.4f} pt)", ha="center", fontsize=8, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
    fig.savefig(OUT / "figure_3_overlay.png")
    plt.close(fig)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")), f"({len(rep)} reproduced, {len(other)} not)")


if __name__ == "__main__":
    main()
