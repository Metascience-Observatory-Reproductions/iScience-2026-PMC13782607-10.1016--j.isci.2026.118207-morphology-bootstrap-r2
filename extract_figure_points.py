"""Read the plotted points of Figure 3 out of the article PDF and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1016--j.isci.2026.118207.pdf (open access, CC BY 4.0; not committed here).
Writes:

  axes.csv     the gridline positions of Figure 3 (PDF coordinate in pt) and their tick labels
  iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv
               one row per plotted point, in the order the PDF draws them: colour, PDF x and y
               (pt), and the values read off the two axes

How it works. Figure 3 is a matplotlib scatter plot on PDF page 5. Every point is a filled circle
(eight Bezier curves): the blue points are 3.20 pt wide, the red ("highlighted") points 3.61 pt
wide with an outline. Its centre is the centre of its bounding box. The legend's red point (top
left of the plot, drawn with the legend long after the scatter points) is left out.

Axis calibration. The figure draws a dashed gridline at every major tick (matplotlib draws the
grid at the tick positions). The tick labels are drawn as glyph outlines, not text, so they cannot
be read with get_text(); they are written below as constants, read from the rendered page:
x axis 0.0, 0.2, 0.4, 0.6, 0.8, 1.0 and y axis 0.0, 0.2, 0.4, 0.6, 0.8, 1.0. The gridlines are
found in the PDF and paired with these labels in order; value = a + b * pt is fitted by least
squares (the largest tick residual is printed).

Run:  python extract_figure_points.py
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--j.isci.2026.118207.pdf"
OUT = HERE / "iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv"
AXES = HERE / "axes.csv"
PAGE = 5
X_LABELS = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]   # left to right, read from the rendered figure
Y_LABELS = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]   # bottom to top, read from the rendered figure
GRID_COLOUR = (0.729, 0.736, 0.745)        # light grey dashed gridlines


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    xs, ys, points = set(), set(), []
    for order, d in enumerate(page.get_drawings()):
        r = d["rect"]
        ops = "".join(it[0] for it in d["items"])
        col = tuple(round(float(v), 3) for v in (d.get("color") or ()))
        if d.get("type") == "s" and ops == "l" and d.get("dashes", "").startswith("[ 2.154") and \
                max(abs(a - b) for a, b in zip(col, GRID_COLOUR)) < 0.01:
            if r.width == 0:
                xs.add(round(r.x0, 3))          # vertical gridline: an x tick
            elif r.height == 0:
                ys.add(round(r.y0, 3))          # horizontal gridline: a y tick
        if ops == "c" * 8 and abs(r.width - r.height) < 0.05 and 3.0 < r.width < 3.8:
            fill = tuple(round(float(v), 2) for v in d["fill"])
            colour = "blue" if fill == (0.08, 0.23, 0.37) else "red" if fill == (0.71, 0.23, 0.23) else str(fill)
            points.append({"draw_order": order, "colour": colour,
                           "x_pt": (r.x0 + r.x1) / 2, "y_pt": (r.y0 + r.y1) / 2})
    xs, ys = sorted(xs), sorted(ys, reverse=True)       # left to right; bottom (largest pt) to top
    assert len(xs) == len(X_LABELS) and len(ys) == len(Y_LABELS), (xs, ys)
    bx, ax_ = np.polyfit(xs, X_LABELS, 1)
    by, ay = np.polyfit(ys, Y_LABELS, 1)
    print(f"x axis: value = {ax_:.6f} + {bx:.8f} * x_pt, largest tick residual "
          f"{np.abs(ax_ + bx * np.array(xs) - X_LABELS).max():.2e}")
    print(f"y axis: value = {ay:.6f} + {by:.8f} * y_pt, largest tick residual "
          f"{np.abs(ay + by * np.array(ys) - Y_LABELS).max():.2e}")
    # the legend point is drawn with the legend, long after the scatter (a gap of > 100 drawing items)
    last = max(p["draw_order"] for p in points)
    prev = max(p["draw_order"] for p in points if p["draw_order"] != last)
    legend = [p for p in points if p["draw_order"] == last and last - prev > 100]
    points = [p for p in points if p not in legend]
    rows = []
    for i, p in enumerate(points, 1):
        rows.append({"point": i, "draw_order": p["draw_order"], "colour": p["colour"],
                     "x_pt": f"{p['x_pt']:.4f}", "y_pt": f"{p['y_pt']:.4f}",
                     "mean_bootstrap_r2": f"{ax_ + bx * p['x_pt']:.7f}",
                     "population_r2": f"{ay + by * p['y_pt']:.7f}",
                     "inside_axes": int(min(ys) <= p["y_pt"] <= max(ys) and xs[0] <= p["x_pt"] <= xs[-1])})
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["axis", "gridline_pt", "tick_label"])
        w.writerows([("x", f"{v:.3f}", f"{lab:.1f}") for v, lab in zip(xs, X_LABELS)])
        w.writerows([("y", f"{v:.3f}", f"{lab:.1f}") for v, lab in zip(ys, Y_LABELS)])
    n = {c: sum(r["colour"] == c for r in rows) for c in ("blue", "red")}
    hidden = sum(not r["inside_axes"] for r in rows)
    print(f"wrote {OUT.name}: {len(rows)} points ({n['blue']} blue, {n['red']} red; {hidden} drawn "
          f"outside the axes, hidden by the plot's clipping); {len(legend)} legend point left out")


if __name__ == "__main__":
    main()
