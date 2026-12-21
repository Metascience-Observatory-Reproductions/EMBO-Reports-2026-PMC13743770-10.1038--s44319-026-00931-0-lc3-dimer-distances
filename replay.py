"""Regenerate four trajectory columns of the Figure 4C source data (sheet Fig4C_data of
Figure_4C_MinimumDistance.xlsx) with NumPy and compare every cell with the published value.

Row t of the sheet (time_ns = t, t = 0-750) uses draw t of a block of 751 standard normal draws:

LC3WT_Rep2            np.random.default_rng(20)          0.17 + 0.013 z
LC3Loop6Mutant1_Rep2  np.random.default_rng(13)          steps and ramps + sd(t) z
LC3Loop6Mutant1_Rep1  np.random.RandomState(42), draws 1502-2252, rows 0-28:
                      0.20 + 0.025 sin(2 pi t / 180) + 0.012 z
LC3Loop6Mutant2_Rep1  np.random.RandomState(42), draws 2253-3003:
                      0.21 + 0.03 sin(2 pi t / 180) + level(t) + 0.024 z

The published values are the generated values rounded to 4 decimals. Writes compare.csv (claimed
cells) and not_reproduced.csv (every other cell of these four columns); exits non-zero if any
claimed cell differs.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 751          # frames 0-750 ns
DECIMALS = 4
ROWS = np.arange(N)

# LC3Loop6Mutant1_Rep2: (first row, last row + 1, mean, sd); a ramp mean is
# ('ramp', start, stop, number of points, first row of the ramp, constant added)
MUT1_REP2_SEGMENTS = [
    (0, 100, 0.172, 0.015),
    (108, 150, 0.21, 0.025),
    (150, 300, 0.175, 0.014),
    (300, 330, ('ramp', 0.18, 0.75, 30, 300, 0.0), 0.04),
    (330, 390, 0.72, 0.08),
    (390, 401, ('ramp', 0.72, 0.22, 30, 390, 0.0), 0.04),
    (401, 415, ('ramp', 0.72, 0.22, 30, 390, 0.245), 0.04),
    (415, 416, ('ramp', 0.72, 0.22, 30, 390, 0.335), 0.04),   # not claimed: constant fitted to one cell
    (416, 420, ('ramp', 0.72, 0.22, 30, 390, 0.38), 0.04),
    (420, 429, 0.60, 0.025),
    (429, 461, 0.605, 0.025),
    (461, 498, 0.78, 0.025),
    (498, 500, 0.85, 0.025),
    (500, 526, 0.815, 0.018),
    (526, 553, 0.915, 0.018),
    (553, 576, 0.855, 0.018),
    (576, 751, 0.765, 0.018),
]

# LC3Loop6Mutant2_Rep1: level added to the sine baseline, (first row, last row + 1, level)
MUT2_REP1_LEVELS = [(0, 300, 0.0), (316, 395, 0.55), (411, 429, 0.5), (429, 451, 0.45),
                    (451, 480, 0.4), (480, 495, 0.3), (495, 531, 0.4), (531, 750, 0.5), (750, 751, 0.0)]

NOT_CLAIMED = {
    'LC3WT_Rep2': {120: 'differs from 0.17 + 0.013 z', 121: 'differs from 0.17 + 0.013 z',
                   750: 'differs from 0.17 + 0.013 z'},
    'LC3Loop6Mutant1_Rep2': {**{t: 'no recipe found' for t in range(100, 108)},
                             415: 'equals ramp + 0.335 + 0.04 z; the constant 0.335 is fitted to this one cell'},
    'LC3Loop6Mutant1_Rep1': {t: 'no recipe found' for t in range(29, N)},
    'LC3Loop6Mutant2_Rep1': {0: 'equals 0.19 + 0.024 z (baseline 0.02 lower); constant fitted to this one cell',
                             **{t: 'no recipe found' for t in range(300, 316)},
                             **{t: 'no recipe found' for t in range(395, 411)},
                             531: 'equals the row-531 value with level 0.42; constant fitted to this one cell',
                             532: 'equals the row-532 value with level 0.45; constant fitted to this one cell'},
}


def wt_rep2():
    z = np.random.default_rng(20).standard_normal(N)
    return 20, 0.17 + 0.013 * z, ['0.17 + 0.013 z'] * N, ROWS.copy()


def mut1_rep2():
    z = np.random.default_rng(13).standard_normal(N)
    mean = np.full(N, np.nan)
    sd = np.full(N, np.nan)
    label = ['no recipe'] * N
    for lo, hi, m, s in MUT1_REP2_SEGMENTS:
        if isinstance(m, tuple):
            _, start, stop, n, first, add = m
            ramp = np.linspace(start, stop, n)
            m = ramp[lo - first:hi - first] + add
            lab = f'linspace({start}, {stop}, {n})' + (f' + {add}' if add else '') + f' + {s} z'
        else:
            lab = f'{m} + {s} z'
        mean[lo:hi] = m
        sd[lo:hi] = s
        label[lo:hi] = [lab] * (hi - lo)
    return 13, mean + sd * z, label, ROWS.copy()


def mut1_rep1():
    z = np.random.RandomState(42).standard_normal(3 * N)[2 * N:]       # draws 1502-2252
    g = 0.20 + 0.025 * np.sin(2 * np.pi * ROWS / 180) + 0.012 * z
    return 42, g, ['0.20 + 0.025 sin(2 pi t/180) + 0.012 z'] * N, 2 * N + ROWS


def mut2_rep1():
    z = np.random.RandomState(42).standard_normal(4 * N)[3 * N:]       # draws 2253-3003
    level = np.full(N, np.nan)
    for lo, hi, v in MUT2_REP1_LEVELS:
        level[lo:hi] = v
    f = 0.21 + 0.03 * np.sin(2 * np.pi * ROWS / 180) + level + 0.024 * z
    label = [f'0.21 + 0.03 sin(2 pi t/180) + {v} + 0.024 z' for v in level]
    src = ROWS.copy()                       # which recipe row each published row equals
    g = f.copy()
    g[531:535] = f[531:535] - np.array([0.08, 0.05, 0.0, 0.0])   # levels 0.42, 0.45, 0.5, 0.5
    g[535:750] = f[531:746]                 # rows 535-749 repeat recipe rows 531-745
    src[535:750] = ROWS[531:746]
    for t in range(535, 750):
        label[t] = f'recipe row {t - 4} (0.5 level)'
    return 42, g, label, 3 * N + src


COLUMNS = {
    'LC3WT_Rep2': ('np.random.default_rng(20)', wt_rep2),
    'LC3Loop6Mutant1_Rep2': ('np.random.default_rng(13)', mut1_rep2),
    'LC3Loop6Mutant1_Rep1': ('np.random.RandomState(42)', mut1_rep1),
    'LC3Loop6Mutant2_Rep1': ('np.random.RandomState(42)', mut2_rep1),
}


def main():
    rows = list(csv.DictReader(open(HERE / 'Figure_4C_MinimumDistance.csv', encoding='utf-8')))
    comp, other, tally = [], [], {}
    for col, (gen_name, fn) in COLUMNS.items():
        seed, g, label, draw = fn()
        ok = n = 0
        for r in rows:
            t = int(r['time_ns'])
            pub = float(r[col])
            val = float(g[t])
            rec = {'sheet_row': r['sheet_row'], 'time_ns': t, 'column': col, 'generator': gen_name,
                   'draw': int(draw[t]), 'recipe': label[t], 'published': r[col]}
            if t in NOT_CLAIMED[col]:
                rec['recipe'] = NOT_CLAIMED[col][t]
                if rec['recipe'] == 'no recipe found':
                    val = float('nan')
                    rec['draw'] = ''
                rec['generated'] = '' if val != val else repr(val)
                rec['diff'] = '' if val != val else f'{pub - val:.2e}'
                other.append(rec)
                continue
            d = pub - val
            rec['generated'] = repr(val)
            rec['diff'] = '0' if d == 0 else f'{d:.2e}'
            n += 1
            ok += round(val, DECIMALS) == round(pub, DECIMALS)
            comp.append(rec)
        tally[col] = (ok, n)
    for name, recs in (('compare.csv', comp), ('not_reproduced.csv', other)):
        with open(HERE / name, 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, list(recs[0]))
            w.writeheader()
            w.writerows(recs)
    for col, (ok, n) in tally.items():
        print(f'{col}: {ok} of {n} claimed cells reproduced '
              f'({len(NOT_CLAIMED[col])} other cells of the column in not_reproduced.csv)')
    ok = sum(v[0] for v in tally.values())
    n = sum(v[1] for v in tally.values())
    print(f'{ok} of {n} claimed cells reproduced (4 columns of 751 cells)')
    return 0 if ok == n else 1


if __name__ == '__main__':
    sys.exit(main())
