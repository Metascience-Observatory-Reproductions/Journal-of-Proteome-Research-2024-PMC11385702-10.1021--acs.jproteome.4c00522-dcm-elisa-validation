"""Consistency checks on Table S5 (ELISA raw data) of Xu et al., J Proteome Res 2024.

1. printed precision of each column
2. cells that equal another cell of the sheet
3. where the 20 cells that are not their own draw can be found in the streams (exhaustive search)
4. separation of the CON and DCM groups, as published and as drawn
5. draws of the stream that appear nowhere in the sheet
6. the group comparison the paper reports (unpaired Student's t test, Figure 4)
"""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
PROTEINS = ['SPP1', 'IGFBP7', 'F11R', 'CHI3L1', 'Plaur']
rows = list(csv.DictReader(open(HERE / 'table_s5_elisa.csv', encoding='utf-8')))
raw = {(p, g): [r[f'{p}_{g}'] for r in rows if r[f'{p}_{g}'] != ''] for p in PROTEINS for g in ('CON', 'DCM')}
pub = {k: np.array([float(x) for x in v]) for k, v in raw.items()}
cmp_rows = list(csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')))


def printed(prot, x):
    return float(f'{x:.10g}') if prot in ('SPP1', 'CHI3L1') else float(f'{x:.3f}')


print('1. Printed precision (decimals / significant digits stored in the sheet)')
for p in PROTEINS:
    vals = raw[p, 'CON'] + raw[p, 'DCM']
    dec = max(len(x.split('.')[1]) if '.' in x else 0 for x in vals)
    sig = max(len(x.replace('.', '').lstrip('0')) for x in vals)
    print(f'   {p:7s} n = {len(raw[p, "CON"])} CON + {len(raw[p, "DCM"])} DCM, '
          f'at most {dec} decimals, at most {sig} significant digits')

print('\n2. Values that occur in more than one cell of the sheet')
where = defaultdict(list)
for (p, g), v in pub.items():
    for i, x in enumerate(v):
        where[x].append(f'{p} {g} row {i + 1}')
dups = {x: w for x, w in where.items() if len(w) > 1}
for x, w in sorted(dups.items(), key=lambda t: t[1]):
    print(f'   {x!r:>14}: {", ".join(w)}')
print(f'   {len(dups)} values occur twice; {sum(len(w) for w in dups.values())} cells involved')

print('\n3. Exhaustive search for the cells that are not their own draw')
u0 = np.random.RandomState(0).random_sample(2000)
z42 = np.random.RandomState(42).standard_normal(2000)
MAPS = {   # every column recipe of replay.py, applied to every stream position 0-1999
    'SPP1 CON  50+15z (seed 42)': ('SPP1', 50 + 15 * z42), 'SPP1 DCM  100+20z (seed 42)': ('SPP1', 100 + 20 * z42),
    'IGFBP7 CON U(0.065,10)': ('IGFBP7', 0.065 + (10 - 0.065) * u0), 'IGFBP7 DCM U(10,50)': ('IGFBP7', 10 + 40 * u0),
    'F11R CON U(13,5000)': ('F11R', 13 + 4987 * u0), 'F11R DCM U(5000,10000)': ('F11R', 5000 + 5000 * u0),
    'CHI3L1 CON U(6.14,750)': ('CHI3L1', 6.14 + (750 - 6.14) * u0), 'CHI3L1 DCM U(750,1500)': ('CHI3L1', 750 + 750 * u0),
    'Plaur CON U(16.38,2000)': ('Plaur', 16.38 + (2000 - 16.38) * u0), 'Plaur DCM U(2000,4000)': ('Plaur', 2000 + 2000 * u0),
}
odd = [r for r in cmp_rows if r['reproduced_by'] != 'own position']
n_unique = n_none = 0
for r in odd:
    x = float(r['published'])
    hits = []
    for name, (prot, g) in MAPS.items():
        # 3-decimal and 10-significant-digit printing both tried for every map
        idx = np.where([printed('SPP1', v) == x or float(f'{v:.3f}') == x for v in g])[0]
        hits += [f'{name} position {k}' for k in idx]
    print(f'   {r["protein"]} {r["group"]} row {r["row"]} ({r["cell"]}) = {r["published"]}: '
          + ('; '.join(hits) if hits else 'no position 0-1999 of any recipe'))
    n_unique += len(hits) == 1
    n_none += not hits
print(f'   {len(odd)} cells searched: {n_unique} found at exactly one position, {n_none} found nowhere')

print('\n   Leading-digit differences (published - own draw, at 3 decimals)')
for r in odd:
    if 'own draw' in r['reproduced_by']:
        g = float(r['generated'])
        print(f'   {r["protein"]} {r["group"]} row {r["row"]}: {r["published"]} - {g:.3f} = '
              f'{float(r["published"]) - float(f"{g:.3f}"):.3f}')

print('\n4. Separation of the groups (CON = control, DCM = DCM-HF)')
np.random.seed(42)
drawn = {('SPP1', 'CON'): np.random.normal(50, 15, 35), ('SPP1', 'DCM'): np.random.normal(100, 20, 30)}
np.random.seed(0)
for p, (lo, hi, top) in {'IGFBP7': (0.065, 10, 50), 'F11R': (13, 5000, 10000),
                         'CHI3L1': (6.14, 750, 1500), 'Plaur': (16.38, 2000, 4000)}.items():
    drawn[p, 'CON'] = np.random.uniform(lo, hi, 35)
    drawn[p, 'DCM'] = np.random.uniform(hi, top, 30)
BOUND = {'IGFBP7': 10, 'F11R': 5000, 'CHI3L1': 750, 'Plaur': 2000}   # CON drawn below, DCM at or above
for p in PROTEINS:
    for label, d in (('drawn in order', drawn), ('published', pub)):
        c, k = d[p, 'CON'], d[p, 'DCM']
        line = f'   {p:7s} {label:15s} CON {c.min():9.3f} to {c.max():9.3f} | DCM {k.min():9.3f} to {k.max():9.3f}'
        if p in BOUND:
            b = BOUND[p]
            line += f' | CON cells >= {b}: {int((c >= b).sum())}, DCM cells < {b}: {int((k < b).sum())}'
        print(line)
print('\n5. Draws of the seed-0 stream (positions 0-259) that appear in no cell')
used = {int(r['reproduced_by'].split('position ')[1].rstrip(')')) for r in cmp_rows
        if r['stream'] == 'seed 0 uniform' and '(position ' in r['reproduced_by']}
used |= {int(r['own_position']) for r in cmp_rows if r['stream'] == 'seed 0 uniform' and r['reproduced_by'] == 'own position'}
lost = [r for r in cmp_rows if r['stream'] == 'seed 0 uniform' and int(r['own_position']) not in used]
for r in lost:
    own = drawn[r['protein'], r['group']][int(r['row']) - 1]
    print(f'   position {r["own_position"]}: drawn for {r["protein"]} {r["group"]} row {r["row"]} '
          f'({own:.10g}); that cell shows {r["published"]}')
print(f'   {len(lost)} of 260 draws appear in no cell')

print("\n6. Unpaired Student's t test, DCM vs CON (Methods 2.8; Figure 4 marks every protein ****, p < 0.0001)")
for p in PROTEINS:
    for label, d in (('published', pub), ('drawn in order', drawn)):
        c, k = d[p, 'CON'], d[p, 'DCM']
        t, pv = stats.ttest_ind(k, c)
        print(f'   {p:7s} {label:15s} CON {c.mean():9.3f} +/- {c.std(ddof=1):8.3f} | DCM {k.mean():9.3f} +/- {k.std(ddof=1):8.3f}'
              f' | t(63) = {t:6.2f}, p = {pv:.1e}')
