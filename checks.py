"""Consistency checks on the Figure 4C source data that need no generator code beyond NumPy's own
streams. Run after replay.py (reads compare.csv) and make_overlays.py (reads figure_comparison.csv)."""
import csv
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / 'Figure_4C_MinimumDistance.csv', encoding='utf-8')))
COLS = [c for c in rows[0] if c not in ('sheet_row', 'time_ns')]
Y = {c: np.array([float(r[c]) for r in rows]) for c in COLS}
TEXT = {c: [r[c] for r in rows] for c in COLS}
N = len(rows)
legend = {r['trajectory']: float(r['legend_mean_nm'])
          for r in csv.DictReader(open(HERE / 'Figure_4C_Legend_means.csv', encoding='utf-8'))}
comp = list(csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')))
n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f'{n_obs}. {text}')


# 1. transcription
kit = HERE / 'rngdetect_replay_kit' / 'published_values.csv'
msg = f'{N} rows (time_ns {rows[0]["time_ns"]}-{rows[-1]["time_ns"]}) x {len(COLS)} trajectories transcribed.'
if kit.exists():
    diff = 0
    kv = list(csv.DictReader(open(kit, encoding='utf-8')))
    for r in kv:
        cell = r['location'].split()[-1]
        col = COLS[ord(cell[0]) - ord('B')]
        t = int(cell[1:]) - 2
        diff += abs(float(r['published']) - Y[col][t]) > 1e-12
    msg += f' The {len(kv)} values in the replay kit equal this transcription ({diff} differ).'
obs(msg)

# 2. printed precision
dec = {c: max(len(s.split('.')[1]) if '.' in s else 0 for s in TEXT[c]) for c in COLS}
obs('Largest number of decimals per column: ' + ', '.join(f'{c} {d}' for c, d in dec.items()) + '.')

# 3. legend means
parts = [f'{c} {Y[c].mean():.3f} (Legend {legend[c]:.3f})' for c in COLS]
same = sum(round(Y[c].mean(), 3) == legend[c] for c in COLS)
obs(f'Column means equal the Legend sheet\'s per-replica means in {same} of {len(COLS)} columns: ' + '; '.join(parts) + '.')

# 4. statements in the Results
wt1, wt2 = Y['LC3WT_Rep1'], Y['LC3WT_Rep2']
obs(f'Results: WT "mean ~ 0.17-0.19 nm": the WT means are {wt2.mean():.3f} (Rep2) and {wt1.mean():.3f} (Rep1). '
    f'"consistently below 0.5 nm across the full 750 ns trajectory": WT_Rep1 has {int((wt1 > 0.5).sum())} values above 0.5 '
    f'(max {wt1.max():.3f} at {int(wt1.argmax())} ns); WT_Rep2 max {wt2.max():.4f}.')
mx = {c: Y[c].max() for c in COLS if 'Loop6' in c}
obs('Results: the Loop 6 mutants "rising to values exceeding 1.0 nm": maxima ' +
    ', '.join(f'{c} {v:.4f}' for c, v in mx.items()) + f'; {sum(v > 1.0 for v in mx.values())} of 4 replicas exceed 1.0 nm.')
obs('Frames above the 0.5 nm dissociation threshold: ' +
    ', '.join(f'{c} {int((Y[c] > 0.5).sum())}/{N}' for c in COLS) + '.')

# 7. residuals of the reproduced cells behave as independent draws
cols_rep = sorted({r['column'] for r in comp})
for c in cols_rep:
    sub = [r for r in comp if r['column'] == c]
    d = np.array([float(r['published']) - float(r['generated']) for r in sub])
    obs(f'{c}: {len(sub)} reproduced cells; published - generated lies in [{d.min():.2e}, {d.max():.2e}] '
        f'(half a unit of the 4th decimal is 5e-05).')

ac = {}
for c in COLS:
    dy = np.diff(Y[c])
    ac[c] = np.corrcoef(dy[:-1], dy[1:])[0, 1]
obs('Lag-1 correlation of frame-to-frame changes (independent draws around a slowly varying mean give about -0.5): ' +
    ', '.join(f'{c} {v:+.3f}' for c, v in ac.items()) + '.')

# 8. stream bookkeeping for the RandomState(42) columns
z42 = np.random.RandomState(42).standard_normal(6 * N)
t = np.arange(N)
m1 = 0.20 + 0.025 * np.sin(2 * np.pi * t / 180) + 0.012 * z42[2 * N:3 * N]
ok_m1 = np.round(m1, 4) == Y['LC3Loop6Mutant1_Rep1']
obs(f'LC3Loop6Mutant1_Rep1 = 0.20 + 0.025 sin(2 pi t/180) + 0.012 z[1502 + t] for rows {np.where(ok_m1)[0].min()}-'
    f'{np.where(ok_m1)[0].max()} ({int(ok_m1.sum())} rows, all consecutive: {bool(ok_m1[:int(ok_m1.sum())].all())}); '
    f'draw 1502 = 2 x 751.')
base = 0.21 + 0.03 * np.sin(2 * np.pi * (t - 4) / 180) + 0.5
shift4 = np.round(base + 0.024 * z42[3 * N - 4:4 * N - 4], 4) == Y['LC3Loop6Mutant2_Rep1']
base0 = 0.21 + 0.03 * np.sin(2 * np.pi * t / 180) + 0.5
shift0 = np.round(base0 + 0.024 * z42[3 * N:4 * N], 4) == Y['LC3Loop6Mutant2_Rep1']
obs(f'LC3Loop6Mutant2_Rep1 rows 535-749: {int(shift4[535:750].sum())} of 215 equal the level-0.5 recipe of the row four '
    f'earlier (draw 2253 + t - 4); {int(shift0[535:750].sum())} of 215 equal it for the same row.')

# 9. seed-42 search on the columns without a recipe (second differences remove a smooth baseline)
W = 30
d2z = np.diff(np.random.RandomState(42).standard_normal(8000), 2)
Z = sliding_window_view(d2z, W)
Z = (Z - Z.mean(1, keepdims=True)) / np.linalg.norm(Z - Z.mean(1, keepdims=True), axis=1, keepdims=True)
for c, lo in (('LC3WT_Rep1', 0), ('LC3Loop6Mutant1_Rep1', 60), ('LC3Loop6Mutant2_Rep2', 0)):
    d2 = np.diff(Y[c], 2)
    best = []
    for s in range(lo, len(d2) - W + 1, W):
        v = d2[s:s + W] - d2[s:s + W].mean()
        best.append(float((Z @ (v / np.linalg.norm(v))).max()))
    obs(f'{c}: best correlation of {W}-row windows of second differences (rows {lo}-750) with any stretch of '
        f'RandomState(42) draws 0-7999: {max(best):.3f} (the Mutant2_Rep1 recipe rows give 1.000).')
d2 = np.diff(Y['LC3Loop6Mutant2_Rep1'], 2)
v = d2[30:60] - d2[30:60].mean()
obs(f'Control: same search on LC3Loop6Mutant2_Rep1 rows 30-61 gives {float((Z @ (v / np.linalg.norm(v))).max()):.3f}.')

# 10. figure comparison
fc = HERE / 'figure_comparison.csv'
if fc.exists():
    fr = list(csv.DictReader(open(fc, encoding='utf-8')))
    obs('Fig. 4C dashed mean lines read from the image vs sheet means: ' + '; '.join(
        f'{r["nearest_trajectory"]} {r["line_value_nm"]} vs {r["sheet_mean_nm"]} (+/- {r["read_accuracy_nm"]})'
        for r in fr) + '.')
