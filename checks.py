"""Supporting observations that need no generator, plus two controls that use it.

Reads authors_results_file.csv (the authors' GitHub results file, transcribed), the Figure 3
points (extract_figure_points.py), axes.csv, and the Table S1 / Table S2 values typed in below
from the supplementary PDF (Document S1, mmc1.pdf, pages 8 and 9). NumPy only.
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "authors_results_file.csv", encoding="utf-8")))
points = list(csv.DictReader(open(HERE / "iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv",
                                  encoding="utf-8")))
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))

feat = [r["feature"] for r in rows]
indiv = np.array([float(r["indiv_mean_r2"]) for r in rows])
glob = np.array([float(r["global_r2"]) for r in rows])
p_file = np.array([float(r["global_p"]) for r in rows])
q_file = np.array([float(r["global_q"]) for r in rows])
hl = np.array([r["highlight"] == "True" for r in rows])

# Supplementary Table S1 (mmc1.pdf page 8): feature, population R2, P value, FDR q, mean bootstrap R2
TABLE_S1 = [
    ("Nuclei_RadialDistribution_RadialCV_Mito_1of4", 0.884, 0.0001999600079984, 0.0011331067119909, 0.66),
    ("Cells_AreaShape_Zernike_3_1", 0.871, 0.0001999600079984, 0.0011331067119909, 0.69),
    ("Cells_RadialDistribution_RadialCV_AGP_1of4", 0.854, 0.0001999600079984, 0.0011331067119909, 0.67),
    ("Cells_RadialDistribution_RadialCV_AGP_4of4", 0.82, 0.0003999200159968, 0.0013597280543891, 0.63),
    ("Nuclei_RadialDistribution_FracAtD_Mito_3of4", 0.82, 0.0003999200159968, 0.0013597280543891, 0.82),
    ("Cells_AreaShape_Zernike_4_2", 0.78, 0.0005998800239952, 0.0016996600679864, 0.85),
    ("Cells_RadialDistribution_RadialCV_Mito_1of4", 0.774, 0.0007998400319936, 0.0016996600679864, 0.87),
    ("Nuclei_Granularity_5_DNA", 0.756, 0.0007998400319936, 0.0016996600679864, 0.62),
    ("Cells_RadialDistribution_MeanFrac_AGP_3of4", 0.719, 0.0011997600479904, 0.0022662134239818, 0.82),
    ("Cytoplasm_AreaShape_Zernike_4_4", 0.717, 0.0015996800639872, 0.0027194561087782, 0.9),
    ("Cells_RadialDistribution_RadialCV_AGP_3of4", 0.697, 0.0021995600879824, 0.0033993201359728, 0.7),
    ("Nuclei_RadialDistribution_RadialCV_DNA_1of4", 0.687, 0.002999400119976, 0.004249150169966, 0.75),
    ("Cells_AreaShape_Zernike_2_2", 0.68, 0.003999200159968, 0.005229723286112, 0.85),
    ("Cytoplasm_RadialDistribution_RadialCV_AGP_1of4", 0.651, 0.0051989602079584, 0.0063130231096637, 0.62),
    ("Nuclei_RadialDistribution_RadialCV_AGP_3of4", 0.64, 0.0067986402719456, 0.0077051256415383, 0.7),
    ("Nuclei_RadialDistribution_MeanFrac_Mito_3of4", 0.624, 0.0087982403519296, 0.0093481303739252, 0.9),
    ("Cytoplasm_AreaShape_Zernike_9_9", 0.62, 0.0113977204559088, 0.0113977204559088, 0.63),
]
# Supplementary Table S2 (mmc1.pdf page 9): threshold, retained, categories, median population R2, median individual R2
TABLE_S2 = [(0.5, 29, 10, 0.685, 0.630), (0.6, 17, 5, 0.719, 0.700), (0.7, 5, 3, 0.774, 0.850), (0.8, 1, 1, 0.820, 0.820)]


def category(feature):
    """morphology_category() of the authors' analysis/donor_level_transfer.py, written out."""
    families = ("AreaShape", "RadialDistribution", "Texture", "Granularity", "Intensity", "Neighbors",
                "Correlation", "Location")
    measurement = next((m for m in families if f"_{m}_" in feature), None)
    channel = next((c for c in ("AGP", "Mito", "ER", "DNA", "RNA") if f"_{c}_" in feature), None)
    if measurement is None:
        parts = feature.split("_")
        measurement = parts[1] if len(parts) > 1 else feature
    if channel is not None and measurement in {"RadialDistribution", "Texture", "Granularity", "Intensity"}:
        return f"{channel}-{measurement}"
    return measurement


print("1. Axis calibration and reading of Figure 3 (PDF page 5).")
for ax in ("x", "y"):
    g = [(float(a["gridline_pt"]), float(a["tick_label"])) for a in axes if a["axis"] == ax]
    sp = np.diff([v for v, _ in g])
    print(f"   {ax} axis: {len(g)} gridlines at labels {g[0][1]:.1f}-{g[-1][1]:.1f}, spacing {np.abs(sp).min():.3f}-"
          f"{np.abs(sp).max():.3f} pt per 0.2 units")
nb = sum(p["colour"] == "blue" for p in points)
nr = sum(p["colour"] == "red" for p in points)
print(f"   {len(points)} plotted points: {nb} blue, {nr} red (legend point excluded); the file has "
      f"{(~hl).sum()} non-highlighted and {hl.sum()} highlighted features")

print("2. Figure 3 plots the authors' results file, both axes, all features.")
used, dx, dy, order = set(), [], [], []
for p in points:
    px, py = float(p["mean_bootstrap_r2"]), float(p["population_r2"])
    i = int(np.argmin(np.hypot(indiv - px, glob - py)))
    used.add(i)
    dx.append(abs(indiv[i] - px))
    dy.append(abs(glob[i] - py))
    order.append((p["colour"], i, hl[i]))
colour_ok = all((c == "red") == h for c, _, h in order)
blue_rows = [i for c, i, _ in order if c == "blue"]
red_rows = [i for c, i, _ in order if c == "red"]
print(f"   each point pairs with a different file row ({len(used)} of {len(points)}); largest |x - indiv_mean_r2| "
      f"{max(dx):.1e}, largest |y - global_r2| {max(dy):.1e} (axis units)")
print(f"   colour = file's highlight column for every point: {colour_ok}; blue points drawn in file row order: "
      f"{blue_rows == sorted(blue_rows)}, then the red points in file row order: {red_rows == sorted(red_rows)}")
missing = [feat[i] for i in range(len(rows)) if i not in used]
print(f"   file rows with no point: {len(missing)} ({', '.join(f'{m} (global_r2 {glob[feat.index(m)]:.3f})' for m in missing)})")

print("3. The highlighted (red) features: two-decimal mean bootstrap R2.")
d2 = np.abs(indiv - np.round(indiv, 2))
print(f"   highlighted: {np.sum(d2[hl] < 1e-12)} of {hl.sum()} within 1e-12 of a two-decimal value "
      f"(e.g. {rows[1]['feature']}: {rows[1]['indiv_mean_r2']}); values "
      f"{sorted(set(np.round(indiv[hl], 2).tolist()))}")
print(f"   non-highlighted: {np.sum(d2[~hl] < 1e-12)} of {(~hl).sum()} within 1e-12 of a two-decimal value")
print(f"   non-highlighted range {indiv[~hl].min():.4f}-{indiv[~hl].max():.4f} (recipe range 0.1-0.65); "
      f"highlighted range {indiv[hl].min():.2f}-{indiv[hl].max():.2f}")

print("4. Table S1 (17 features) against the file.")
agree_m = agree_g = 0
for name, g_, p_, q_, m_ in TABLE_S1:
    i = feat.index(name)
    agree_m += hl[i] and abs(indiv[i] - m_) < 1e-12
    agree_g += abs(round(glob[i], 3) - g_) < 1e-9 or abs(round(glob[i], 2) - g_) < 1e-9
print(f"   all 17 Table S1 features are the file's highlighted rows: {set(n for n, *_ in TABLE_S1) == set(np.array(feat)[hl])}")
print(f"   mean bootstrap R2 equal to the file: {agree_m} of 17; population R2 equal to the file rounded to "
      f"2-3 decimals: {agree_g} of 17")
ps = np.array([t[2] for t in TABLE_S1])
print(f"   Table S1 P values are (b + 1) / 5001 for b = {sorted(set(np.round(ps * 5001 - 1).astype(int).tolist()))} "
      f"(largest deviation {np.abs(ps * 5001 - np.round(ps * 5001)).max():.1e}); the file's global_p for the same "
      f"17 features is {p_file[hl].min():.1e} to {p_file[hl].max():.1e}, and {p_file.min():.1e} to {p_file.max():.1e} "
      f"over all 93 (1/5001 = {1 / 5001:.1e} is the smallest p a 5,000-permutation test gives)")

print("5. Table S2 recomputed from the file (the authors' threshold rule and category function).")
for t, n_, c_, mp_, mi_ in TABLE_S2:
    sel = (glob > t) & (indiv > t) & (q_file < 0.05)
    cats = {category(feat[i]) for i in np.where(sel)[0]}
    gen = int(np.sum(sel & ~hl))
    print(f"   R2 > {t:.1f}: {sel.sum()} features (Table S2: {n_}), {len(cats)} categories ({c_}), median population "
          f"R2 {np.median(glob[sel]):.3f} ({mp_:.3f}), median individual R2 {np.median(indiv[sel]):.3f} ({mi_:.3f}); "
          f"{gen} of the {sel.sum()} have a generated mean bootstrap R2")
print(f"   non-highlighted features with indiv_mean_r2 > 0.6: {int(np.sum(~hl & (indiv > 0.6)))}, of which population "
      f"R2 > 0.6: {int(np.sum(~hl & (indiv > 0.6) & (glob > 0.6)))}; the category count at 0.5 is not reproduced "
      f"with the repository's morphology_category()")

print("6. Controls with the generator (NumPy PCG64).")
x = indiv[~hl]
best_off = 0
for off in range(1, 2001):
    uu = np.random.default_rng(123).random(off + len(x))[off:]
    A = np.c_[np.ones(len(x)), uu]
    c = np.linalg.lstsq(A, x, rcond=None)[0]
    best_off = max(best_off, int(np.sum(np.abs(A @ c - x) < 1e-6)))
best_seed, n_seed = 0, 0
for s in range(10000):
    if s == 123:
        continue
    uu = np.random.default_rng(s).random(len(x))
    A = np.c_[np.ones(len(x)), uu]
    c = np.linalg.lstsq(A, x, rcond=None)[0]
    k = int(np.sum(np.abs(A @ c - x) < 1e-6))
    if k > n_seed:
        best_seed, n_seed = s, k
print(f"   seed 123, start 0: {len(x)} of {len(x)} within 1e-6 of the best line a + b*u; best of start positions "
      f"1-2000 with seed 123: {best_off}; best of seeds 0-9999 (except 123) at start 0: {n_seed} (seed {best_seed})")
uu = np.random.default_rng(123).random(len(x))
A = np.c_[np.ones(len(x)), uu]
c = np.linalg.lstsq(A, x, rcond=None)[0]
print(f"   unconstrained least-squares fit at seed 123: a = {c[0]:.15f}, b = {c[1]:.15f}")
ulps = np.round((x - (0.1 + 0.55 * uu)) / np.spacing(0.1 + 0.55 * uu)).astype(int)
print(f"   file minus recipe, in units of the last binary place (ulp): {np.sum(ulps == 0)} zero, "
      f"{np.sum(np.abs(ulps) == 1)} at 1, {np.sum(np.abs(ulps) >= 2)} at 2-{np.abs(ulps).max()}")

print("7. The screen's replay kit (rngdetect_replay_kit/published_values.csv) against the points read here.")
kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    kv = [float(r["published"]) for r in csv.DictReader(open(kit, encoding="utf-8"))]
    xs = np.array([float(p["x_pt"]) for p in points if p["colour"] == "blue"])
    found = sum(np.min(np.abs(xs - v)) < 0.001 for v in kv)
    print(f"   {found} of {len(kv)} kit values (PDF x coordinates in pt) equal the x of a blue point here within 0.001 pt")
else:
    print("   rngdetect_replay_kit/ not present")
