# Reproducing data in "Cellular morphology emerges from polygenic, distributed transcriptional variation" with a random number generator

**Summary**

- In Figure 3, the x position ("mean bootstrap prediction accuracy", mean R²) of each of the 76 features that are not highlighted equals `0.1 + 0.55 * u`, where `u` are the first 76 draws of NumPy's `np.random.default_rng(123).random()`, taken in the row order of the authors' own results file. 73 of these points are visible in the figure. All 73 sit within 0.0006 pt of the generated position.
- The same 76 values are in the authors' public GitHub repository, in `results/global_individual_r2_with_pq.csv`, column `indiv_mean_r2`. All 76 agree with the recipe to within 2.2e-16. 17 are identical to the last digit; the rest differ only in their last one or two digits.
- The paper presents these values as computed results: "The x axis shows the mean bootstrap prediction accuracy, calculated from 5,000 bootstrap resamples of donors with replacement" (Figure 3 caption). The authors' script for this step (`analysis/donor_level_transfer.py`) computes a bootstrap with seed 42. Neither the paper nor the repository mentions seed 123 or uniform draws.
- The 17 highlighted (red) features have mean bootstrap R² values with two decimals (0.62 to 0.90). They are not generated. At the paper's 0.6 threshold, none of the 76 generated features passes both criteria. Table S2's row for the 0.5 threshold ("29" features, median individual R² "0.630") includes 12 features whose value is generated.

## Paper

Paylakhi S, Geurgas R, Yasko A, Wedow R, Tegtmeyer M. "Cellular morphology emerges from polygenic, distributed transcriptional variation". *iScience* 2026; 29(12): 118207.
DOI: [10.1016/j.isci.2026.118207](https://doi.org/10.1016/j.isci.2026.118207) · Europe PMC: [PMC13782607](https://europepmc.org/article/PMC/PMC13782607)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.**
   - **The figure.** Open the article PDF from the DOI link [10.1016/j.isci.2026.118207](https://doi.org/10.1016/j.isci.2026.118207). Go to Figure 3 (page 5), "Comparison of global and individual-level morphology prediction performance". The values are the x positions of the blue (not highlighted) points.
   - **The authors' file.** Open the authors' repository, named in the paper's "Data and code availability" statement, and the file [`results/global_individual_r2_with_pq.csv`](https://github.com/paylakhi/rna-morphology-autoencoder/blob/e2e8cf0/results/global_individual_r2_with_pq.csv) at the cited commit e2e8cf0. The values are column `indiv_mean_r2` (column B), in the 76 rows whose `highlight` column is `False`.
   - **The transcriptions in this repository.** `iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv` lists the Figure 3 points as `extract_figure_points.py` reads them from the PDF. `authors_results_file.csv` is a transcription of the whole results file, with all 93 rows and the values kept exactly as written there.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.git
   cd iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2
   ```
3. **Install.** You need Python 3. Then run:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's `default_rng` (the PCG64 generator). For a given seed, its `random()` stream has been the same in every NumPy version since 1.17.
4. **Run the replay.**
   ```
   python replay.py
   ```
   ```
   recipe: numpy.random.default_rng(123).random(76); value = 0.1 + 0.55 * u
   authors' results file: 76 of 76 indiv_mean_r2 values within 1e-15 (17 identical to the last digit; largest difference 2.2e-16)
   Figure 3: 73 of 73 visible blue points at the generated x within 3e-06 R2 units (largest difference 1.4e-06, = 0.0006 pt); 1 more drawn outside the axes; 2 features not drawn; 0 blue points without a feature
   76 of 76 non-highlighted features: mean bootstrap R2 reproduced by 0.1 + 0.55 * default_rng(123).random()
   ```
   On success, the last line reads `76 of 76 ...` and the exit status is 0. The script writes `compare.csv`, which gives the published value, the generated value and their difference for every feature, both for the file and for the figure.
5. **Check it by hand, without this repository's code.** In any Python session with NumPy, run:
   ```python
   import numpy as np
   u = np.random.default_rng(123).random(5)
   print(0.1 + 0.55 * u)
   ```
   ```
   [0.47529352 0.12960156 0.22119793 0.2014045  0.19674825]
   ```
   These are the `indiv_mean_r2` values of the first five non-highlighted rows of `global_individual_r2_with_pq.csv`:

   | printed | file row | feature | file value |
   |---|---|---|---|
   | 0.47529352 | 1 | `Cells_AreaShape_FormFactor` | 0.4752935247864789 |
   | 0.12960156 | 5 | `Cells_Correlation_Correlation_DNA_Mito` | 0.1296015603412224 |
   | 0.22119793 | 6 | `Cells_Correlation_Correlation_DNA_RNA` | 0.2211979300249362 |
   | 0.2014045 | 7 | `Cells_Correlation_Correlation_Mito_ER` | 0.2014044958842682 |
   | 0.19674825 | 8 | `Cells_Correlation_Overlap_DNA_Mito` | 0.1967482455967667 |

   In Figure 3, these are the blue points at x ≈ 0.475, 0.130, 0.221, 0.201 and 0.197.

## Dataset

Figure 3 plots one point per morphology feature for the donor cohort. Its caption reads: "Each point represents one morphology feature. The y axis shows population-level prediction accuracy (feature-wise R2 calculated across the complete matched donor cohort; n = 100 donors). The x axis shows the mean bootstrap prediction accuracy, calculated from 5,000 bootstrap resamples of donors with replacement, with feature-wise R2 recomputed for each resample using the same fixed model predictions." It continues: "Features highlighted in red satisfied population-level R2 > 0.6, mean bootstrap R2 > 0.6, and permutation-based FDR q < 0.05."

- Results: "For each bootstrap resample, donors were sampled with replacement, feature-wise R2 was recalculated using the same fixed model predictions, and the mean bootstrap R2 was used as the individual-level prediction statistic for each morphology feature. Features with high population-level predictability generally also exhibited high individual-level prediction robustness (Figure 3)."
- STAR Methods, "Cross-context generalization": "Individual-level prediction robustness was evaluated using 5,000 nonparametric bootstrap resamples of donors."
- Data and code availability: "Source code, executed analysis configurations, and shareable derived outputs used to generate the reported results are available at https://github.com/paylakhi/rna-morphology-autoencoder (release v.1.0.0; commit e2e8cf.0)."
- The only seeds the paper names are in "Model training" and "Baseline prediction models": "All training used a fixed random seed of 42." The paper has no statement that any plotted value is simulated or illustrative.

## Finding

```python
import numpy as np

# The 76 morphology features drawn in blue in Figure 3 (not highlighted),
# in the row order of results/global_individual_r2_with_pq.csv (alphabetical)
features = [
    "Cells_AreaShape_FormFactor",
    "Cells_Correlation_Correlation_DNA_Mito",
    "Cells_Correlation_Correlation_DNA_RNA",
    "Cells_Correlation_Correlation_Mito_ER",
    "Cells_Correlation_Overlap_DNA_Mito",
    "Cells_Correlation_Overlap_DNA_RNA",
    "Cells_Correlation_Overlap_ER_RNA",
    "Cells_Correlation_Overlap_Mito_RNA",
    "Cells_Correlation_Overlap_RNA_AGP",
    "Cells_Intensity_MassDisplacement_DNA",
    "Cells_Intensity_MaxIntensityEdge_Mito",
    "Cells_Neighbors_AngleBetweenNeighbors_Adjacent",
    "Cells_RadialDistribution_MeanFrac_DNA_3of4",
    "Cells_RadialDistribution_MeanFrac_ER_3of4",
    "Cells_RadialDistribution_RadialCV_DNA_1of4",
    "Cells_RadialDistribution_RadialCV_ER_1of4",
    "Cells_RadialDistribution_RadialCV_RNA_1of4",
    "Cells_RadialDistribution_RadialCV_RNA_4of4",
    "Cytoplasm_AreaShape_FormFactor",
    "Cytoplasm_AreaShape_Zernike_3_1",
    "Cytoplasm_AreaShape_Zernike_3_3",
    "Cytoplasm_AreaShape_Zernike_4_0",
    "Cytoplasm_AreaShape_Zernike_4_2",
    "Cytoplasm_AreaShape_Zernike_5_5",
    "Cytoplasm_AreaShape_Zernike_6_6",
    "Cytoplasm_AreaShape_Zernike_7_3",
    "Cytoplasm_AreaShape_Zernike_8_2",
    "Cytoplasm_AreaShape_Zernike_8_6",
    "Cytoplasm_AreaShape_Zernike_8_8",
    "Cytoplasm_AreaShape_Zernike_9_5",
    "Cytoplasm_Correlation_Correlation_Mito_AGP",
    "Cytoplasm_Correlation_K_DNA_AGP",
    "Cytoplasm_Correlation_K_DNA_RNA",
    "Cytoplasm_Correlation_Overlap_DNA_AGP",
    "Cytoplasm_Correlation_Overlap_DNA_ER",
    "Cytoplasm_Correlation_Overlap_ER_AGP",
    "Cytoplasm_Correlation_Overlap_Mito_AGP",
    "Cytoplasm_Granularity_2_AGP",
    "Cytoplasm_Intensity_IntegratedIntensityEdge_AGP",
    "Cytoplasm_RadialDistribution_MeanFrac_RNA_4of4",
    "Cytoplasm_RadialDistribution_RadialCV_DNA_2of4",
    "Cytoplasm_RadialDistribution_RadialCV_RNA_1of4",
    "Cytoplasm_RadialDistribution_RadialCV_RNA_4of4",
    "Nuclei_AreaShape_Eccentricity",
    "Nuclei_AreaShape_Zernike_1_1",
    "Nuclei_AreaShape_Zernike_2_2",
    "Nuclei_AreaShape_Zernike_4_2",
    "Nuclei_AreaShape_Zernike_5_3",
    "Nuclei_AreaShape_Zernike_6_0",
    "Nuclei_AreaShape_Zernike_6_2",
    "Nuclei_AreaShape_Zernike_7_1",
    "Nuclei_AreaShape_Zernike_9_5",
    "Nuclei_Correlation_Correlation_ER_AGP",
    "Nuclei_Correlation_Correlation_ER_RNA",
    "Nuclei_Correlation_Correlation_Mito_AGP",
    "Nuclei_Correlation_Correlation_Mito_RNA",
    "Nuclei_Correlation_Correlation_RNA_AGP",
    "Nuclei_Correlation_K_AGP_ER",
    "Nuclei_Correlation_Overlap_DNA_RNA",
    "Nuclei_Correlation_Overlap_ER_AGP",
    "Nuclei_Granularity_1_DNA",
    "Nuclei_Granularity_2_ER",
    "Nuclei_Granularity_3_AGP",
    "Nuclei_Granularity_3_DNA",
    "Nuclei_Granularity_3_Mito",
    "Nuclei_Granularity_4_DNA",
    "Nuclei_Intensity_IntegratedIntensity_DNA",
    "Nuclei_Intensity_MassDisplacement_DNA",
    "Nuclei_Intensity_MassDisplacement_RNA",
    "Nuclei_RadialDistribution_FracAtD_RNA_3of4",
    "Nuclei_RadialDistribution_MeanFrac_DNA_3of4",
    "Nuclei_RadialDistribution_MeanFrac_RNA_3of4",
    "Nuclei_RadialDistribution_RadialCV_DNA_4of4",
    "Nuclei_RadialDistribution_RadialCV_ER_1of4",
    "Nuclei_RadialDistribution_RadialCV_RNA_1of4",
    "Nuclei_RadialDistribution_RadialCV_RNA_3of4",
]

# One generator, seeded once with 123
rng = np.random.default_rng(123)

# Mean bootstrap R2 of each feature: a uniform draw on [0.1, 0.65)
mean_bootstrap_r2 = {}
for name in features:
    u = rng.random()
    mean_bootstrap_r2[name] = 0.1 + 0.55 * u
```

- **Distribution.** The values are uniform on [0.1, 0.65), with no rounding. `rng.uniform(0.1, 0.65, 76)` gives the same numbers. An unconstrained least-squares fit of the 76 file values to the draws gives a = 0.100000000000000 and b = 0.550000000000000 (`checks.py`, item 6).
- **Stream positions.** The draws are 0–75, one per feature, in the row order of the results file. Figure 3 draws its blue points in that same order (item 2). The 17 highlighted features use no draws.
- **The highlighted features** have two-decimal values, such as `0.8499999999999995` for 0.85. These equal the "Mean bootstrap R²" column of Table S1 (items 3 and 4). They are not reproduced by this stream.
- **No disclosure.** The paper does not say these values were simulated. In the authors' repository, `donor_level_transfer.py` computes `indiv_mean_r2` as the mean of 5,000 donor bootstraps, with `SEED = 42`. The repository contains no code that draws uniform values with seed 123.

Steps 4 and 5 of "How to reproduce" run and check this program.

## Published vs generated values

The first four and last three of the 76 features (`compare.csv` has all of them). "Figure 3" is the x position read from the PDF, in R² units.

<table>
<tr><th rowspan="2">draw</th><th rowspan="2">file row</th><th rowspan="2">feature</th><th colspan="3">results file, <code>indiv_mean_r2</code></th><th colspan="2">Figure 3, x</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th><th>published</th><th>diff</th></tr>
<tr><td>0</td><td>1</td><td><code>Cells_AreaShape_FormFactor</code></td><td>0.4752935247864789</td><td>0.4752935247864789</td><td>0</td><td>0.4752937</td><td>1.75e-07</td></tr>
<tr><td>1</td><td>5</td><td><code>Cells_Correlation_Correlation_DNA_Mito</code></td><td>0.1296015603412224</td><td>0.12960156034122247</td><td>-8.33e-17</td><td>0.1296022</td><td>6.40e-07</td></tr>
<tr><td>2</td><td>6</td><td><code>Cells_Correlation_Correlation_DNA_RNA</code></td><td>0.2211979300249362</td><td>0.22119793002493626</td><td>-5.55e-17</td><td>0.2211987</td><td>7.70e-07</td></tr>
<tr><td>3</td><td>7</td><td><code>Cells_Correlation_Correlation_Mito_ER</code></td><td>0.2014044958842682</td><td>0.20140449588426834</td><td>-1.39e-16</td><td>0.2014049</td><td>4.04e-07</td></tr>
<tr><td>73</td><td>90</td><td><code>Nuclei_RadialDistribution_RadialCV_ER_1of4</code></td><td>0.4183376453681859</td><td>0.4183376453681861</td><td>-1.67e-16</td><td>0.4183383</td><td>6.55e-07</td></tr>
<tr><td>74</td><td>92</td><td><code>Nuclei_RadialDistribution_RadialCV_RNA_1of4</code></td><td>0.1386928703016489</td><td>0.13869287030164892</td><td>-2.78e-17</td><td>not drawn</td><td>—</td></tr>
<tr><td>75</td><td>93</td><td><code>Nuclei_RadialDistribution_RadialCV_RNA_3of4</code></td><td>0.3686111071617733</td><td>0.36861110716177314</td><td>1.67e-16</td><td>0.3686113</td><td>1.93e-07</td></tr>
</table>

**Tolerance.** A dot position has no printed digits. `replay.py` accepts a figure point within 3e-6 R² units, which is 0.0012 pt, or under 0.04% of the 3.2 pt dot. The largest difference is 1.4e-6. The file's values are written with 16 significant digits. `replay.py` accepts them within 1e-15, and the largest difference is 2.2e-16 (see "Not explained").

## Figure overlays

Red ring: a published point whose x position the generator reproduces. Black `+`: the generated value, drawn at the point's own height. Grey ring: a published point that is not reproduced (the 17 highlighted features). Produced by `python make_overlays.py`.

![Figure 3: 73 of 90 points reproduced](overlays/figure_3_overlay.png)
Figure 3 of Paylakhi et al. 2026 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Reading the figure.** The x and y gridlines are 78.100–78.101 pt and 48.269–48.270 pt apart, for steps of 0.2. The figure has 91 points: 74 blue and 17 red, plus the legend.
2. **Figure 3 plots the authors' results file.** Each of the 91 points pairs with a different row of the file. The points sit within 1.4e-6 (x) and 2.1e-6 (y) of the file's `indiv_mean_r2` and `global_r2`. The colour follows the file's `highlight` column in every case. The blue points are drawn in file row order, followed by the red ones. Two features with negative population R² (−0.151 and −0.097) have no point. A third (−0.069) is drawn below the axis and hidden by clipping.
3. **Highlighted values have two decimals.** All 17 highlighted values are within 1e-12 of a two-decimal value (0.62–0.90). None of the 76 others is. The non-highlighted values range from 0.1017 to 0.6204.
4. **Table S1 is the file's highlighted rows.** Its 17 features are the file's highlighted rows. Their mean bootstrap R² equals the file's value in 17 of 17 cases, and their population R² equals the file's value rounded, in 17 of 17. Table S1's P values are (b + 1)/5001, as the Figure 3 legend describes. The file's `global_p` column instead runs from 2.1e-50 to 1.7e-14, below the smallest value a 5,000-permutation test can give (2.0e-4).
5. **Table S2 recomputed from the file.** The feature counts (29, 17, 5, 1), the median population R² (0.685, 0.719, 0.774, 0.820) and the median individual R² (0.630, 0.700, 0.850, 0.820) all match Table S2. At 0.5, 12 of the 29 retained features have a generated mean bootstrap R². At 0.6 and above, none does. Five generated values exceed 0.6, but none of those five features has a population R² above 0.6. The category counts match at 0.6, 0.7 and 0.8. At 0.5 the authors' `morphology_category()` gives 7, against Table S2's 10.
6. **Controls.** At seed 123 and start 0, 76 of 76 values lie within 1e-6 of a line a + b·u. The best other start position with seed 123 (1–2000) gives 1, and so does the best other seed at start 0 (0–9999). File minus recipe, in units of the last binary place: 17 values differ by 0, 26 by 1, and 33 by 2 to 10.
7. **The screen's kit.** All 72 PDF x coordinates in the replay kit are x positions of blue points read here.

An independent CPU `rngdetect screen` of the file's four numeric columns (`screen/make_input.py`, output in `screen/out/`) found NumPy PCG64 seed 123 in `indiv_mean_r2` only. It found nothing in `global_r2`, `global_p` or `global_q`.

## Not explained

- **The last one or two of the file's 16 digits.** 59 of the 76 file values differ from `0.1 + 0.55 * u` by 1 to 10 units of the last binary place. The largest difference is 2.2e-16. The values may have passed through another floating-point step after drawing.
- **The 17 highlighted values.** They are two-decimal numbers, stored with floating-point residue (e.g. `0.8499999999999995`). How they were produced is not known. They do not come from this stream.
- **Table S2's category count at R² > 0.5** (10) is not reproduced with the repository's category function (7).
- **The file's `global_p` and `global_q` columns** do not have the (b + 1)/5001 form of Table S1's P values. The screen found no generator in them.

## Open checks

- The authors' other result files (`results/*_predicted*.csv`, `Top17_features_R2_pq.csv` and `threshold_sensitivity_summary.csv`) were not screened. `checks.py` compares only Table S1 and Table S2 with the main results file.
- The other figures (Figures 2, 4 and 5; Figures S1–S6) were screened only by the original PDF screen, which filed no other finding.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access PDF figure screen, 2026-12-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- NumPy's `Generator.random()` uses one 64-bit PCG64 output per double, so drawing one value at a time (as in the Finding code) or `random(76)` gives the same stream. The screen labelled the stream `numpy_pcg64:uniform`, seed 123.
- The screen's kit compares PDF coordinates in points with a float32-sized tolerance, which a dot position cannot meet. That is why the kit reports "0 of 67" reproduced, with all 67 within its fit tolerance. It split the points into three blocks (draws 0–36, 38–50 and 52–73) because two features have no drawn point and one is hidden below the axis. With the file's row order, the 76 draws are one block.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13782607.1/PMC13782607.1.pdf [page 5], x 'p5-fam0' | `rng = np.random.default_rng(123)`, then `153.0231253465412 + 214.7758222458513 * rng.random(37)` | — | 0–36 | 0 of 36 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13782607.1/PMC13782607.1.pdf [page 5], x 'p5-fam0' | `rng = np.random.default_rng(123)`, then `153.02279417117347 + 214.7764606071103 * rng.random(74)` | — | 52–73 | 0 of 20 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13782607.1/PMC13782607.1.pdf [page 5], x 'p5-fam0' | `rng = np.random.default_rng(123)`, then `153.02285816705822 + 214.77616816981967 * rng.random(51)` | — | 38–50 | 0 of 11 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `iScience-2026-PMC13782607-10.1016--j.isci.2026.118207-morphology-bootstrap-r2.csv` | the 91 points of Figure 3: drawing order, colour, PDF x and y (pt), values on both axes |
| `axes.csv` | Figure 3's gridline positions and tick labels, used for the calibration |
| `authors_results_file.csv` | transcription of `results/global_individual_r2_with_pq.csv` from the authors' repository (93 rows, values as written) |
| `extract_figure_points.py` | reads the points and axes from the article PDF (PyMuPDF; `sources/10.1016--j.isci.2026.118207.pdf`) |
| `replay.py` | regenerates the 76 values (NumPy only), compares them with the file and the figure, and writes `compare.csv` |
| `compare.csv` | for each draw: feature, file value, generated value (exact), difference, and the figure point with its difference |
| `checks.py` | supporting observations (NumPy) |
| `make_overlays.py`, `overlays/` | the figure overlay above (PyMuPDF, matplotlib; needs the PDF in `sources/`) |
| `screen/` | input, input script and output of the independent `rngdetect screen` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python extract_figure_points.py   # optional: rebuilds the points CSV from sources/10.1016--j.isci.2026.118207.pdf
python make_overlays.py           # optional: redraws overlays/ (needs the same PDF)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgments). "This work was supported by Purdue Office of Research Seed Funding and AnalytiXIN Fellowship funds to M.T. and R.W."
