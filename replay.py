"""Regenerate the "mean bootstrap R²" of the 76 non-highlighted morphology features of Figure 3.

Recipe: rng = numpy.random.default_rng(123); u = rng.random(76); value = 0.1 + 0.55 * u,
assigned to the non-highlighted features in the order of the authors' results file
(alphabetical by feature name), which is also the order in which Figure 3 draws its blue points.

Compares the generated values with
  1. authors_results_file.csv: the column indiv_mean_r2 of results/global_individual_r2_with_pq.csv
     in the authors' GitHub repository (16 significant digits as written there), and
  2. iScience-...-morphology-bootstrap-r2.csv: the x coordinate of every blue point of Figure 3,
     read from the article PDF by extract_figure_points.py and converted to axis units.
Figure points are paired with features by their y coordinate (population-level R², global_r2 in
the file), which is not generated, so the pairing does not use the values being tested.

Writes compare.csv and exits non-zero if any value differs by more than the tolerance below.
NumPy only (its PCG64 Generator stream is fixed for a given seed).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE / "authors_results_file.csv"
POINTS = HERE / "iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv"

TOL_FILE = 1e-15   # the file's 16-digit values: allow the last one or two digits (see README)
TOL_FIG = 3e-6     # axis units; 3e-6 x 390.5 pt per unit = 0.0012 pt, under 0.04% of the 3.2 pt dot
PAIR_Y = 1e-5      # largest allowed distance; pairing a point with a feature: population R² read off the y axis vs global_r2

rows = list(csv.DictReader(open(FILE, encoding="utf-8")))
points = list(csv.DictReader(open(POINTS, encoding="utf-8")))
plain = [r for r in rows if r["highlight"] == "False"]

# ---- the recipe -------------------------------------------------------------------------
rng = np.random.default_rng(123)
u = rng.random(len(plain))
generated = 0.1 + 0.55 * u

# ---- compare ----------------------------------------------------------------------------
blue = [p for p in points if p["colour"] == "blue"]
out = []
n_file_ok = n_file_identical = n_fig = n_fig_ok = n_hidden = 0
worst_file = worst_fig = 0.0
for k, (r, g) in enumerate(zip(plain, generated)):
    g = float(g)
    pub = float(r["indiv_mean_r2"])
    d = pub - g
    n_file_identical += d == 0
    n_file_ok += abs(d) <= TOL_FILE
    worst_file = max(worst_file, abs(d))
    # the blue point whose population R2 is nearest this feature's global_r2 (two features differ by 5e-6)
    near = min(blue, key=lambda p: abs(float(p["population_r2"]) - float(r["global_r2"])))
    match = [near] if abs(float(near["population_r2"]) - float(r["global_r2"])) < PAIR_Y else []
    row = {"stream_position": k, "file_row": r["row"], "feature": r["feature"],
           "file_published": r["indiv_mean_r2"], "file_generated": repr(g),
           "file_diff": "0" if d == 0 else f"{d:.2e}",
           "figure_point": "", "figure_x_pt": "", "figure_published": "", "figure_generated": "",
           "figure_diff": "", "figure_note": ""}
    if len(match) == 1:
        p = match[0]
        fpub = float(p["mean_bootstrap_r2"])
        fd = fpub - g
        row.update({"figure_point": p["point"], "figure_x_pt": p["x_pt"], "figure_published": p["mean_bootstrap_r2"],
                    "figure_generated": repr(g), "figure_diff": "0" if fd == 0 else f"{fd:.2e}"})
        if p["inside_axes"] == "1":
            n_fig += 1
            n_fig_ok += abs(fd) <= TOL_FIG
            worst_fig = max(worst_fig, abs(fd))
        else:
            n_hidden += 1
            row["figure_note"] = "drawn below the x axis (population R2 < 0), hidden by clipping"
    else:
        row["figure_note"] = f"no point drawn (population R2 = {float(r['global_r2']):.3f}, below the axis)"
    out.append(row)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

n = len(plain)
paired = {row["figure_point"] for row in out if row["figure_point"]}
unpaired_blue = [p["point"] for p in blue if p["point"] not in paired]
print(f"recipe: numpy.random.default_rng(123).random({n}); value = 0.1 + 0.55 * u")
print(f"authors' results file: {n_file_ok} of {n} indiv_mean_r2 values within {TOL_FILE:g} "
      f"({n_file_identical} identical to the last digit; largest difference {worst_file:.1e})")
print(f"Figure 3: {n_fig_ok} of {n_fig} visible blue points at the generated x within {TOL_FIG:g} R2 units "
      f"(largest difference {worst_fig:.1e}, = {worst_fig * 390.502:.4f} pt); {n_hidden} more drawn outside the axes; "
      f"{n - n_fig - n_hidden} features not drawn; {len(unpaired_blue)} blue points without a feature")
ok = n_file_ok == n and n_fig_ok == n_fig and not unpaired_blue and len(paired) == n_fig + n_hidden
print(f"{n_file_ok if ok else 0} of {n} non-highlighted features: mean bootstrap R2 "
      f"reproduced by 0.1 + 0.55 * default_rng(123).random()")
sys.exit(0 if ok else 1)
