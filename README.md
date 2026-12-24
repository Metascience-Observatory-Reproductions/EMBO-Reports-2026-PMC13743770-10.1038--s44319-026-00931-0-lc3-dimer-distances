# Reproducing data in "LC3 forms functional nanoclusters on autophagosomes" with a random number generator

**Summary**

- 2,235 of the 4,506 distance values in the Figure 4C source data (`Figure_4C_MinimumDistance.xlsx`, sheet `Fig4C_data`) equal NumPy normal draws, rounded to 4 decimals. They lie in four of the six trajectory columns.
- `LC3WT_Rep2` (748 of 751 frames) is `0.17 + 0.013 z` with `np.random.default_rng(20)`. `LC3Loop6Mutant1_Rep2` (742 of 751) is `mean + sd z` with `np.random.default_rng(13)`, using 16 stretches of round constant or linearly ramped means.
- `LC3Loop6Mutant2_Rep1` (716 of 751) and the first 29 frames of `LC3Loop6Mutant1_Rep1` come from one `np.random.RandomState(42)` stream, 751 draws per trajectory: a slow sine `0.21 + 0.03 sin(2πt/180)` (0.20 + 0.025 sin for Mutant1) plus a step level plus `0.024 z` (0.012 z).
- The paper presents these columns as the minimum inter-protomer distance per frame of "750 ns atomistic MD simulations", two independent replicas per condition. It does not say any of the values were generated.
- The published Figure 4C is drawn from these values: the six dashed per-replica mean lines sit at the sheet means (within 0.009 nm), and the sheet's traces follow the plotted lines.

## Paper

Saman Fatihi, Deepak M Khushalani, Joydipta Kar, Sourav Ghosh, Aayushi Singh, Suvapriya Roy, Anirban Banerjee, Nitin Mohan, Lipi Thukral. "LC3 forms functional nanoclusters on autophagosomes". *EMBO Reports* 27(21), 6139-6165 (2026). DOI: [10.1038/s44319-026-00931-0](https://doi.org/10.1038/s44319-026-00931-0). Europe PMC: [PMC13743770](https://europepmc.org/article/PMC/PMC13743770).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download "Source data Fig. 4" of the article, `44319_2026_931_MOESM24_ESM.zip` ([PMC Open Access copy](https://pmc-oa-opendata.s3.amazonaws.com/PMC13743770.1/44319_2026_931_MOESM24_ESM.zip)), and open `Figure_4C_MinimumDistance.xlsx` in it. Sheet `Fig4C_data` has `time_ns` in column A (0-750, rows 2-752) and one trajectory per column: `LC3WT_Rep1` (B), `LC3WT_Rep2` (C), `LC3Loop6Mutant1_Rep1` (D), `LC3Loop6Mutant1_Rep2` (E), `LC3Loop6Mutant2_Rep1` (F), `LC3Loop6Mutant2_Rep2` (G). The reproduced cells are C2:C121 and C124:C751, D2:D30, E2:E101, E110:E416 and E418:E752, and F3:F301, F318:F396, F413:F532 and F535:F752. `Figure_4C_MinimumDistance.csv` in this repository is a transcription of the whole sheet (with its sheet row numbers); `Figure_4C_Legend_means.csv` holds the per-replica means printed in the workbook's `Legend` sheet.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/EMBO-Reports-2026-PMC13743770-10.1038--s44319-026-00931-0-lc3-dimer-distances.git
   cd EMBO-Reports-2026-PMC13743770-10.1038--s44319-026-00931-0-lc3-dimer-distances
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's default generator (`np.random.default_rng`, PCG64) and its legacy `RandomState` (Mersenne Twister). The legacy stream has not changed between NumPy versions; the PCG64 normal stream has been the same since NumPy 1.17.
4. **Run the replay.**
   ```
   python replay.py
   ```
   ```
   LC3WT_Rep2: 748 of 748 claimed cells reproduced (3 other cells of the column in not_reproduced.csv)
   LC3Loop6Mutant1_Rep2: 742 of 742 claimed cells reproduced (9 other cells of the column in not_reproduced.csv)
   LC3Loop6Mutant1_Rep1: 29 of 29 claimed cells reproduced (722 other cells of the column in not_reproduced.csv)
   LC3Loop6Mutant2_Rep1: 716 of 716 claimed cells reproduced (35 other cells of the column in not_reproduced.csv)
   2235 of 2235 claimed cells reproduced (4 columns of 751 cells)
   ```
   Success is the last line `2235 of 2235 claimed cells reproduced` and exit status 0. The script writes `compare.csv` (published, generated and diff for every reproduced cell) and `not_reproduced.csv` (every other cell of the four columns).
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   z = np.random.default_rng(20).standard_normal(5)
   print(np.round(0.17 + 0.013 * z, 4))                    # LC3WT_Rep2, 0-4 ns
   z42 = np.random.RandomState(42).standard_normal(3004)
   t = np.arange(1, 5)
   print(np.round(0.21 + 0.03 * np.sin(2 * np.pi * t / 180) + 0.024 * z42[2253 + t], 4))   # LC3Loop6Mutant2_Rep1, 1-4 ns
   ```
   prints
   ```
   [0.1653 0.1856 0.1882 0.1741 0.1754]
   [0.181  0.2208 0.2344 0.2041]
   ```
   These are cells C2:C6 (0.1653, 0.1856, 0.1882, 0.1741, 0.1754) and F3:F6 (0.181, 0.2208, 0.2344, 0.2041) of sheet `Fig4C_data`.

## Dataset

Figure 4C shows, for the wild type and two Loop 6 mutants of the LC3B dimer, the minimum distance between the two protomers over time, with a histogram of each trajectory on the right. The paper says:

- Figure 4 legend: "(C) Time evolution of the minimum intermolecular distance between LC3B monomers during 750 ns atomistic MD simulations. Two independent replicas are shown for each condition. The dashed horizontal line (0.5 nm) indicates the dissociation threshold. Corresponding normalized histograms summarize the distance distributions sampled throughout each trajectory, with dashed vertical lines indicating the mean distance per replica." and "Source data are available online for this figure."
- Results: "To assess the reproducibility of our findings, each simulation condition was performed in duplicate, yielding two independent replicas per Loop 6 mutant and for the wild-type dimer."
- Results: "The wild-type dimer retained a stable, compact interface throughout both replicas, with the minimum intermolecular distance remaining consistently below 0.5 nm across the full 750 ns trajectory (mean ≈ 0.17–0.19 nm; Fig. 4C ). In contrast, both Loop 6 mutants exhibited rapid interface destabilization, with the intermolecular distance rising to values exceeding 1.0 nm, indicating complete loss of dimer contact."
- Methods: "Dimer simulations of wild-type (WT) and mutant LC3 structures were prepared using the CHARMM36m force field (2019 version) (Huang et al, 2016 ), while previously validated parameters were employed for GLP residue, generating a total simulation time of 8 μs. Two simulations were run for 750 ns per replica."
- Source-data workbook, sheet `Legend`: "Minimum inter-protomer distance (nm) between the two LC3 protomers of the dimer, over the course of the all-atom MD simulations, for LC3^WT and the two Loop6 mutants. Two independent replicas (Rep1, Rep2) per condition." and "n = 2 independent simulation replicas per condition; 751 frames each (0–750 ns)."
- Data availability: "The data files for LC3B crowding coarse-grained MD simulations, dimer atomistic simulations, and all extracted dimer conformation can be accessed from https://github.com/CSB-Thukral-Lab/LC3B-clustering.git ."

The article does not use the words random, synthetic or seed for these data, and no sentence says that any trajectory was generated rather than computed from an MD run. The linked GitHub repository holds structure files (`.pdb`) for the mutant dimers and coarse-grained parameter files; its file listing has no distance time series and no analysis script.

## Finding

```python
import numpy as np

T = np.arange(751)                       # time_ns 0-750: one row per frame

# LC3WT_Rep2: NumPy's default generator (PCG64), seed 20
z = np.random.default_rng(20).standard_normal(751)
wt_rep2 = np.round(0.17 + 0.013 * z, 4)

# LC3Loop6Mutant1_Rep2: NumPy's default generator, seed 13; a mean and an SD per stretch of rows
z = np.random.default_rng(13).standard_normal(751)
mean = np.full(751, np.nan)              # rows left at NaN are not reproduced
sd = np.full(751, np.nan)
mean[0:100] = 0.172                      # bound, 0-99 ns
sd[0:100] = 0.015
mean[108:150] = 0.21
sd[108:150] = 0.025
mean[150:300] = 0.175
sd[150:300] = 0.014
mean[300:330] = np.linspace(0.18, 0.75, 30)   # rise, 300-329 ns
sd[300:330] = 0.04
mean[330:390] = 0.72
sd[330:390] = 0.08
ramp_down = np.linspace(0.72, 0.22, 30)  # planned for rows 390-419
mean[390:401] = ramp_down[0:11]
sd[390:401] = 0.04
mean[401:415] = ramp_down[11:25] + 0.245
sd[401:415] = 0.04
mean[416:420] = ramp_down[26:30] + 0.38
sd[416:420] = 0.04
mean[420:429] = 0.60
sd[420:429] = 0.025
mean[429:461] = 0.605
sd[429:461] = 0.025
mean[461:498] = 0.78
sd[461:498] = 0.025
mean[498:500] = 0.85
sd[498:500] = 0.025
mean[500:526] = 0.815
sd[500:526] = 0.018
mean[526:553] = 0.915
sd[526:553] = 0.018
mean[553:576] = 0.855
sd[553:576] = 0.018
mean[576:751] = 0.765
sd[576:751] = 0.018
mut1_rep2 = np.round(mean + sd * z, 4)

# NumPy's legacy generator, seed 42: 751 draws per trajectory
z42 = np.random.RandomState(42).standard_normal(4 * 751)

# LC3Loop6Mutant1_Rep1, rows 0-28: third block of 751 draws (draws 1502-2252)
z = z42[1502:2253]
mut1_rep1 = np.round(0.20 + 0.025 * np.sin(2 * np.pi * T / 180) + 0.012 * z, 4)
mut1_rep1[29:] = np.nan                  # rows 29-750 are not reproduced

# LC3Loop6Mutant2_Rep1: fourth block (draws 2253-3003); a slow sine plus a level per stretch
z = z42[2253:3004]
level = np.full(751, np.nan)             # rows 300-315 and 395-410 are not reproduced
level[0:300] = 0.0
level[316:395] = 0.55
level[411:429] = 0.5
level[429:451] = 0.45
level[451:480] = 0.4
level[480:495] = 0.3
level[495:531] = 0.4
level[531:750] = 0.5
level[750] = 0.0
f = 0.21 + 0.03 * np.sin(2 * np.pi * T / 180) + level + 0.024 * z
mut2_rep1 = np.empty(751)
mut2_rep1[0:535] = f[0:535]              # rows 0, 531 and 532 hold other values
mut2_rep1[535:750] = f[531:746]          # rows 535-749 hold the values of rows 531-745
mut2_rep1[750] = f[750]
mut2_rep1 = np.round(mut2_rep1, 4)

# the four columns as in sheet Fig4C_data
np.savetxt('generated_Fig4C.csv', np.column_stack([T, wt_rep2, mut1_rep1, mut1_rep2, mut2_rep1]),
           delimiter=',', fmt='%.4f',
           header='time_ns,LC3WT_Rep2,LC3Loop6Mutant1_Rep1,LC3Loop6Mutant1_Rep2,LC3Loop6Mutant2_Rep1',
           comments='')
```

- **Distributions.** Every reproduced value is a normal draw times a round SD (0.012-0.08 nm) added to a round mean, rounded to 4 decimals. The means are constants (0.17; 0.172-0.915), straight ramps made with `np.linspace`, or a sine of period 180 ns plus a constant level.
- **Stream positions.** Row t uses draw t of its trajectory's block, with two exceptions in `LC3Loop6Mutant2_Rep1`: rows 535-749 equal the recipe's values for rows 531-745 (same draws, same sine phase, level 0.5), and row 750 is the recipe's own row 750 at level 0. In the seed-42 stream, `LC3Loop6Mutant1_Rep1` starts at draw 1502 (2 × 751) and `LC3Loop6Mutant2_Rep1` at draw 2253 (3 × 751).
- **Constants fitted to few cells.** Four stretches of `LC3Loop6Mutant1_Rep2` rest on a constant found from the cells themselves: +0.245 (rows 401-414, 14 cells), +0.38 (rows 416-419, 4 cells), mean 0.60 (rows 420-428, 9 cells) and mean 0.85 (rows 498-499, 2 cells). Each still matches every one of its cells. Single cells that need a constant of their own are not counted (see "Not explained").
- **Derived values.** None: every reproduced cell is one draw.
- The paper does not say the values were simulated by a random-number generator; it calls them the output of all-atom MD simulations.

To run the replay and check values by hand, see "How to reproduce".

## Published vs generated values

Generated values are rounded to 4 decimals as printed. All 2,235 reproduced cells are in `compare.csv`; the other cells of these columns are in `not_reproduced.csv`.

<table>
<tr><th rowspan="2">time_ns</th><th colspan="2">LC3WT_Rep2</th><th colspan="2">LC3Loop6Mutant1_Rep1</th><th colspan="2">LC3Loop6Mutant1_Rep2</th><th colspan="2">LC3Loop6Mutant2_Rep1</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>0</td><td>0.1653</td><td>0.1653</td><td>0.1902</td><td>0.1902</td><td>0.1994</td><td>0.1994</td><td>0.1897</td><td>not reproduced</td></tr>
<tr><td>1</td><td>0.1856</td><td>0.1856</td><td>0.2008</td><td>0.2008</td><td>0.1258</td><td>0.1258</td><td>0.181</td><td>0.1810</td></tr>
<tr><td>2</td><td>0.1882</td><td>0.1882</td><td>0.1997</td><td>0.1997</td><td>0.1864</td><td>0.1864</td><td>0.2208</td><td>0.2208</td></tr>
<tr><td>28</td><td>0.1715</td><td>0.1715</td><td>0.2224</td><td>0.2224</td><td>0.1498</td><td>0.1498</td><td>0.2186</td><td>0.2186</td></tr>
<tr><td>120</td><td>0.2248</td><td>not reproduced</td><td>0.5854</td><td>not reproduced</td><td>0.1841</td><td>0.1841</td><td>0.1961</td><td>0.1961</td></tr>
<tr><td>300</td><td>0.1613</td><td>0.1613</td><td>2.6268</td><td>not reproduced</td><td>0.1808</td><td>0.1808</td><td>0.3386</td><td>not reproduced</td></tr>
<tr><td>330</td><td>0.1678</td><td>0.1678</td><td>2.2816</td><td>not reproduced</td><td>0.7474</td><td>0.7474</td><td>0.7634</td><td>0.7634</td></tr>
<tr><td>401</td><td>0.1603</td><td>0.1603</td><td>3.4401</td><td>not reproduced</td><td>0.7562</td><td>0.7562</td><td>0.7537</td><td>not reproduced</td></tr>
<tr><td>535</td><td>0.1689</td><td>0.1689</td><td>2.9795</td><td>not reproduced</td><td>0.9141</td><td>0.9141</td><td>0.689</td><td>0.6890</td></tr>
<tr><td>600</td><td>0.1762</td><td>0.1762</td><td>2.6667</td><td>not reproduced</td><td>0.7656</td><td>0.7656</td><td>0.7249</td><td>0.7249</td></tr>
<tr><td>749</td><td>0.1663</td><td>0.1663</td><td>0.8516</td><td>not reproduced</td><td>0.805</td><td>0.8050</td><td>0.741</td><td>0.7410</td></tr>
<tr><td>750</td><td>0.1633</td><td>not reproduced</td><td>0.8644</td><td>not reproduced</td><td>0.7876</td><td>0.7876</td><td>0.2813</td><td>0.2813</td></tr>
</table>

## Figure 4C compared with the source data

`make_overlays.py` draws all six trajectories of the sheet on the published panel, using the panel's own tick marks, and reads the six dashed mean lines of the histogram panels off the image (`figure_comparison.csv`).

| panel | trajectory | dashed line in the figure (nm) | sheet mean (nm) | difference (nm) | reading accuracy (nm, 1 px) |
|---|---|---|---|---|---|
| LC3WT | LC3WT_Rep1 | 0.188 | 0.189 | -0.001 | 0.007 |
| LC3WT | LC3WT_Rep2 | 0.169 | 0.169 | -0.000 | 0.007 |
| LC3Loop6Mutant1 | LC3Loop6Mutant1_Rep1 | 1.990 | 1.985 | +0.004 | 0.029 |
| LC3Loop6Mutant1 | LC3Loop6Mutant1_Rep2 | 0.508 | 0.517 | -0.009 | 0.029 |
| LC3Loop6Mutant2 | LC3Loop6Mutant2_Rep1 | 0.498 | 0.496 | +0.002 | 0.007 |
| LC3Loop6Mutant2 | LC3Loop6Mutant2_Rep2 | 0.351 | 0.347 | +0.004 | 0.007 |

- **Mean lines.** All six dashed mean lines lie within 0.6 px (at most 0.009 nm) of the sheet means, which also equal the means printed in the workbook's `Legend` sheet. In the two mutant panels one mean line (0.517, 0.496 nm) lies on the 0.5 nm reference line, so those two readings are of the overlapping lines.
- **Traces.** The sheet's six trajectories follow the panel's lines over the whole 0-750 ns: the generated WT Rep2 trace at about 0.17 nm, the Mutant1 Rep2 trace with its rise at 300-330 ns and its steps up to about 0.9 nm, the Mutant2 Rep1 trace with its dip at 480-494 ns and its last frame at 0.28 nm. The thick lines of the figure are smoothed; the faint raw traces behind them match the sheet's frame-to-frame values, including the WT Rep1 spikes near 480 and 700 ns.

## Figure overlays

Red: sheet values that `replay.py` reproduces; blue: the sheet's other values; black dashes at the right: each trajectory's mean from the sheet.

![Fig. 4C: published, and with the source-data values drawn on top](overlays/figure_4C_overlay.png)

Fig. 4C of Fatihi et al. 2026 (CC BY 4.0), with the source data values drawn on top.

## Blocks by seed

Three NumPy seeds generate the four columns: seeds 20 and 13 with `default_rng`, seed 42 with `RandomState`. A block is a run of rows with one recipe (`python blocks_by_seed.py`).

| generator, seed | column | blocks | cells | draws used (0-based) | rows (time_ns) |
|---|---|---|---|---|---|
| `np.random.default_rng(20)` | LC3WT_Rep2 | 2 | 748 | 0-119, 122-749 | 0-119, 122-749 |
| `np.random.default_rng(13)` | LC3Loop6Mutant1_Rep2 | 16 | 742 | 0-99, 108-414, 416-750 | 0-99, 108-414, 416-750 |
| `np.random.RandomState(42)` | LC3Loop6Mutant1_Rep1 | 1 | 29 | 1502-1530 | 0-28 |
| `np.random.RandomState(42)` | LC3Loop6Mutant2_Rep1 | 10 | 716 | 2254-2552, 2569-2647, 2664-2998, 3003 | 1-299, 316-394, 411-530, 533-750 |
| **total** | 4 columns | 29 | 2235 | | |

In the seed-42 stream each trajectory takes 751 draws: `LC3Loop6Mutant1_Rep1` uses the third block and `LC3Loop6Mutant2_Rep1` the fourth. No column was found for the first two blocks (draws 0-1501) or for draws after 3003. Draws 2784-2787 are used twice in `LC3Loop6Mutant2_Rep1` (rows 531-534 and 535-538).

## Supporting observations (`python checks.py`)

`checks.py` prints these with its own numbering (one line per column for the residuals).

1. **Transcription.** 751 rows × 6 trajectories; the 1,420 values in the screen's replay kit equal this transcription (0 differ).
2. **Printed precision.** `LC3WT_Rep1` is printed to 3 decimals, the other five columns to 4.
3. **Legend means.** The six column means equal the per-replica means printed in the `Legend` sheet (6 of 6), so the reported means include the generated columns.
4. **Text.** The WT means are 0.169 (Rep2) and 0.189 (Rep1), as in "mean ≈ 0.17–0.19 nm". `LC3WT_Rep1` has 2 values above 0.5 nm (max 0.552 at 701 ns), against "consistently below 0.5 nm across the full 750 ns trajectory".
5. **"Exceeding 1.0 nm".** Maxima: Mutant1 Rep1 3.9489, Mutant1 Rep2 0.9553, Mutant2 Rep1 0.8277, Mutant2 Rep2 0.9868 nm; 1 of the 4 mutant replicas exceeds 1.0 nm.
6. **Frames above 0.5 nm.** WT 2 and 0 of 751; Mutant1 703 and 438; Mutant2 427 and 246.
7. **Residuals.** In each of the four columns published − generated lies within ±5.00e-05, half a unit of the 4th decimal.
8. **Frame-to-frame changes.** Lag-1 correlation of successive changes: WT Rep1 -0.449, WT Rep2 -0.499, Mutant1 Rep1 +0.478, Mutant1 Rep2 -0.332, Mutant2 Rep1 -0.440, Mutant2 Rep2 -0.104 (independent draws around a slowly varying mean give about -0.5).
9. **Stream structure.** `LC3Loop6Mutant1_Rep1` rows 0-28 are draws 1502-1530 (2 × 751 onward). In `LC3Loop6Mutant2_Rep1`, rows 535-749 match the recipe of the row four earlier (215 of 215) and none match it for their own row (0 of 215).
10. **Columns without a recipe.** For `LC3WT_Rep1`, `LC3Loop6Mutant1_Rep1` (rows 60-750) and `LC3Loop6Mutant2_Rep2`, no 30-row window of second differences correlates above 0.825 with any stretch of the first 8,000 `RandomState(42)` draws; the same search on `LC3Loop6Mutant2_Rep1` gives 1.000.
11. **Figure.** The mean-line readings in the table above.

## Earlier version

A bioRxiv preprint by five of the authors, "LC3 forms functional nanocluster on autophagosome" (Fatihi, Khushalani, Kar, Mohan, Thukral; [10.1101/2024.12.21.629869](https://doi.org/10.1101/2024.12.21.629869), 21 December 2024, CC BY-ND 4.0), has the same mutant design. Its Figure 4B-C shows one trajectory per condition (WT with Mutant 1, WT with Mutant 2) up to about 675 ns, and its legend speaks of structures "after 650 ns of molecular dynamics simulations". Its Results say: "Specifically, mutant 1 showed instability, dissociating within 100 ns, whereas mutant 2 dissociated at 400 ns." The published article has two replicas of 750 ns per condition. The preprint gives no source data; its curves were not compared number for number with the sheet (see "Open checks").

## Not explained

- **`LC3WT_Rep2` rows 120, 121 and 750** (0.2248, 0.2238, 0.1633). The recipe gives 0.1688, 0.1497 and 0.1775. Rows 120-121 are the column's two largest values.
- **`LC3Loop6Mutant1_Rep2` rows 100-107** (0.4783-0.6401 nm, a short excursion above the 0.172 nm level). No constant or ramp with the seed-13 draws at those rows reproduces them. Row 415 equals the ramp + 0.335 + 0.04 z, but that constant is fitted to this one cell, so it is not counted.
- **`LC3Loop6Mutant2_Rep1` rows 0, 300-315, 395-410, 531 and 532.** Row 0 equals the recipe with the baseline 0.02 lower (0.19). Rows 531 and 532 equal it with levels 0.42 and 0.45. Each of these constants fits a single cell, so these cells are not counted. Rows 300-315 (the rise) and 395-410 do not fit a constant or linear level with draws 0.03-0.08 × z.
- **The 4-row repeat** in `LC3Loop6Mutant2_Rep1` (rows 535-749 equal recipe rows 531-745), and why row 750 drops back to the level-0 baseline.
- **`LC3WT_Rep1`, `LC3Loop6Mutant2_Rep2` and `LC3Loop6Mutant1_Rep1` after row 28.** No generator or recipe found. A CPU `rngdetect` screen of these columns (and of `LC3Loop6Mutant2_Rep1`) found nothing in the first three (`screen/`). Its only hit was a 7-value window of `LC3Loop6Mutant2_Rep1` (rows 676-682, seed 42), which is part of the recipe above. The seed-42 search in `checks.py` also found nothing. `LC3Loop6Mutant1_Rep1` after row 28 rises in steps to 2-3.9 nm; its frame-to-frame changes have a lag-1 correlation of +0.478, unlike independent draws around a level (about -0.5; `checks.py`).
- **The unused seed-42 draws** 0-1501 (two trajectories' worth).

## Open checks

- Compare the preprint's Figure 4B-C curves (one trajectory per condition) with the sheet's non-generated columns (`LC3WT_Rep1`, `LC3Loop6Mutant1_Rep1`, `LC3Loop6Mutant2_Rep2`).
- Whether trajectory files for the atomistic dimer runs exist anywhere (the linked GitHub repository has end-point structures only).
- The figure image has no vector data, so the frame-by-frame agreement of traces and histograms was compared by eye; only the mean lines were measured.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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

- `np.random.default_rng(seed).standard_normal(n)` uses PCG64 and NumPy's ziggurat normal method; `np.random.RandomState(42).standard_normal(n)` uses MT19937 with the polar Box-Muller method (two normals per pair of uniforms). Both are drawn as one vector of n values; row t takes element t.
- The screen found the two `default_rng` columns (12 blocks). The seed-42 columns, the ramps, the extra steps of `LC3Loop6Mutant1_Rep2` and the 4-row repeat were found here by fitting `baseline + s z[offset + t]` to short windows.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.765, 0.018, 751)` | — | 576–750 | 175 of 175 |
| F1B2 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.175, 0.014, 300)` | — | 150–299 | 150 of 150 |
| F1B3 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.172, 0.015, 100)` | — | 0–99 | 100 of 100 |
| F1B4 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.72, 0.08, 390)` | — | 330–389 | 60 of 60 |
| F1B5 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.21, 0.025, 150)` | — | 108–149 | 42 of 42 |
| F1B6 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.78, 0.025, 498)` | — | 461–497 | 37 of 37 |
| F1B7 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.605, 0.025, 461)` | — | 429–460 | 32 of 32 |
| F1B8 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.915, 0.018, 553)` | — | 526–552 | 27 of 27 |
| F1B9 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.815, 0.018, 526)` | — | 500–525 | 26 of 26 |
| F1B10 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(13)`, then `rng.normal(0.855, 0.018, 576)` | — | 553–575 | 23 of 23 |
| F2B1 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(20)`, then `rng.normal(0.17, 0.013, 750)` | — | 122–749 | 628 of 628 |
| F2B2 | 44319_2026_931_MOESM24_ESM.zip: Figure_4C_MinimumDistance.xlsx | `rng = np.random.default_rng(20)`, then `rng.normal(0.17, 0.013, 120)` | — | 0–119 | 120 of 120 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (here NumPy's default generator, PCG64 with its ziggurat method, one value per draw).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Figure_4C_MinimumDistance.csv` | transcription of sheet `Fig4C_data` (with sheet row numbers) |
| `Figure_4C_Legend_means.csv` | per-replica means from sheet `Legend` |
| `replay.py` | regenerates the four columns and compares every cell; writes `compare.csv`, `not_reproduced.csv` |
| `compare.csv` | published, generated (exact), diff for the 2,235 reproduced cells |
| `not_reproduced.csv` | the other 769 cells of the four columns, with the reason |
| `checks.py` | consistency checks (means, text statements, stream structure, seed-42 search) |
| `blocks_by_seed.py` | prints the "Blocks by seed" table from `compare.csv` |
| `make_overlays.py` | draws the sheet on the published Fig. 4C; writes `overlays/figure_4C_overlay.png` and `figure_comparison.csv` |
| `figure_comparison.csv` | dashed mean lines read from Fig. 4C vs sheet means |
| `screen/` | CPU `rngdetect` screen of the four columns the screen had not matched |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py    # needs sources/Fig4_HTML.webp (44319_2026_931_Fig4_HTML.webp from the PMC Open Access bucket)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "LT is thankful for the funding support from the DBT/Wellcome Trust India Alliance (IA/21/2/505925). NM acknowledges funding support from the DST-SERB (CRG/2023/008391) and the Indian Council of Medical Research (ICMR –IIRPSG-2024-01-02409). SF was supported by an ICMR-SRF fellowship. DMK was supported by the Prime Minister's Research Fellowship (PMRF) for the fellowship support."
