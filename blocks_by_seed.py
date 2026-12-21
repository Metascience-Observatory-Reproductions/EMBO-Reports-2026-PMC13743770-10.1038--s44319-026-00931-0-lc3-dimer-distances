"""Print the README's "Blocks by seed" table from compare.csv (run after replay.py).
A block is a run of consecutive rows of one column that share one recipe."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
comp = list(csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')))


def ranges(values):
    v = sorted(set(values))
    out, start, prev = [], v[0], v[0]
    for x in v[1:]:
        if x != prev + 1:
            out.append((start, prev))
            start = x
        prev = x
    out.append((start, prev))
    return ', '.join(f'{a}-{b}' if a != b else f'{a}' for a, b in out)


print('| generator, seed | column | blocks | cells | draws used (0-based) | rows (time_ns) |')
print('|---|---|---|---|---|---|')
tot_b = tot_c = 0
for col in dict.fromkeys(r['column'] for r in comp):
    rs = [r for r in comp if r['column'] == col]
    nb, prev = 0, None
    for r in rs:
        key = ('repeat' if r['recipe'].startswith('recipe row') else r['recipe'], int(r['time_ns']))
        if prev is None or key[0] != prev[0] or key[1] != prev[1] + 1:
            nb += 1
        prev = key
    tot_b += nb
    tot_c += len(rs)
    print(f"| `{rs[0]['generator']}` | {col} | {nb} | {len(rs)} | {ranges(int(r['draw']) for r in rs)} | "
          f"{ranges(int(r['time_ns']) for r in rs)} |")
print(f'| **total** | 4 columns | {tot_b} | {tot_c} | | |')
