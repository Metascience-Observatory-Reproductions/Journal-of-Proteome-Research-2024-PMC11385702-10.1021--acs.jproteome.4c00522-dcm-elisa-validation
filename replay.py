"""Regenerate Table S5 ("The raw data for ELISA validation") of Xu et al., J Proteome Res 2024,
with NumPy's legacy random generator, and compare every published cell.

Recipe (one program, two seeds):
    np.random.seed(42): SPP1 CON = normal(50, 15, 35), SPP1 DCM = normal(100, 20, 30)
    np.random.seed(0):  for IGFBP7, F11R, CHI3L1, Plaur in that order,
                        CON = uniform(lo, hi, 35), DCM = uniform(hi, top, 30)
Printed precision: SPP1 and CHI3L1 10 significant digits; IGFBP7, F11R, Plaur 3 decimals.

15 cells hold the value drawn for another cell (in the other group of the same protein); they
are listed in MOVED. 5 cells are not reproduced; they are listed in NOT_REPRODUCED. Writes
compare.csv and exits non-zero unless every other cell is reproduced at its printed precision
and the listed exceptions are exactly the cells that differ.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = {'CON': 35, 'DCM': 30}
PROTEINS = ['SPP1', 'IGFBP7', 'F11R', 'CHI3L1', 'Plaur']
COLS = {'SPP1': 'AB', 'IGFBP7': 'DE', 'F11R': 'GH', 'CHI3L1': 'JK', 'Plaur': 'MN'}   # sheet columns

# --- the generator ---------------------------------------------------------------------------
gen, pos, stream = {}, {}, {}
np.random.seed(42)
gen['SPP1', 'CON'] = np.random.normal(50, 15, 35)
gen['SPP1', 'DCM'] = np.random.normal(100, 20, 30)
pos['SPP1', 'CON'], pos['SPP1', 'DCM'] = 0, 35
stream['SPP1', 'CON'] = stream['SPP1', 'DCM'] = 'seed 42 normal'

np.random.seed(0)
RANGES = {               # CON = uniform(lo, hi), DCM = uniform(hi, top)
    'IGFBP7': (0.065, 10, 50),
    'F11R':   (13, 5000, 10000),
    'CHI3L1': (6.14, 750, 1500),
    'Plaur':  (16.38, 2000, 4000),
}
p = 0
for prot, (lo, hi, top) in RANGES.items():
    gen[prot, 'CON'] = np.random.uniform(lo, hi, 35)
    gen[prot, 'DCM'] = np.random.uniform(hi, top, 30)
    pos[prot, 'CON'], pos[prot, 'DCM'] = p, p + 35
    stream[prot, 'CON'] = stream[prot, 'DCM'] = 'seed 0 uniform'
    p += 65


def printed(prot, x):
    """The value at the precision Table S5 stores it."""
    return float(f'{x:.10g}') if prot in ('SPP1', 'CHI3L1') else float(f'{x:.3f}')


# --- cells that hold another cell's draw: (protein, group, row) <- (group, row), rows 1-based ---
MOVED = {
    ('IGFBP7', 'CON', 16): ('DCM', 18), ('IGFBP7', 'DCM', 18): ('CON', 16),
    ('CHI3L1', 'CON', 17): ('DCM', 16), ('CHI3L1', 'CON', 27): ('DCM', 23),
    ('CHI3L1', 'CON', 32): ('DCM', 30), ('CHI3L1', 'DCM', 8): ('CON', 25),
    ('CHI3L1', 'DCM', 19): ('CON', 20),
    ('Plaur', 'CON', 14): ('DCM', 14), ('Plaur', 'CON', 17): ('DCM', 17),
    ('Plaur', 'CON', 22): ('DCM', 26), ('Plaur', 'CON', 32): ('DCM', 11),
    ('Plaur', 'DCM', 8): ('CON', 17), ('Plaur', 'DCM', 14): ('CON', 19),
    ('Plaur', 'DCM', 26): ('CON', 33), ('Plaur', 'DCM', 28): ('CON', 22),
}
# --- cells not reproduced (see README, "Not explained") -------------------------------------
NOT_REPRODUCED = {
    ('IGFBP7', 'CON', 27): 'own draw + 9 (1.489 printed as 10.489)',
    ('IGFBP7', 'DCM', 6): 'own draw - 10 (24.380 printed as 14.38)',
    ('IGFBP7', 'DCM', 8): 'own draw - 20 (37.905 printed as 17.905)',
    ('Plaur', 'CON', 33): 'no draw found',
    ('Plaur', 'DCM', 11): 'no draw found',
}

# --- compare -------------------------------------------------------------------------------
table = list(csv.DictReader(open(HERE / 'table_s5_elisa.csv', encoding='utf-8')))
out, tally, surprises = [], {}, []
for prot in PROTEINS:
    for gi, grp in enumerate(('CON', 'DCM')):
        for i in range(N[grp]):
            row = i + 1
            key = (prot, grp, row)
            pub = float(table[i][f'{prot}_{grp}'])
            if key in MOVED:
                sg, sr = MOVED[key]
                g = float(gen[prot, sg][sr - 1])
                src = f'{prot} {sg} row {sr} (position {pos[prot, sg] + sr - 1})'
                kind = 'moved'
            else:
                g = float(gen[prot, grp][i])
                src = 'own position'
                kind = 'own'
            ok = printed(prot, g) == pub
            if key in NOT_REPRODUCED:
                kind, src = 'not', 'not reproduced: ' + NOT_REPRODUCED[key]
                if ok:
                    surprises.append(f'{key} is listed as not reproduced but matches')
            elif not ok:
                surprises.append(f'{key}: published {pub!r}, generated {g!r} ({src})')
            t = tally.setdefault(prot, {'own': 0, 'moved': 0, 'not': 0, 'n': 0})
            t[kind] += ok or kind == 'not'
            t['n'] += 1
            d = pub - g
            out.append({'protein': prot, 'group': grp, 'row': row,
                        'cell': f'{COLS[prot][gi]}{row + 2}', 'stream': stream[prot, grp],
                        'own_position': pos[prot, grp] + i, 'reproduced_by': src,
                        'published': table[i][f'{prot}_{grp}'], 'generated': repr(g),
                        'diff': '0' if d == 0 else f'{d:.2e}'})

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print('Table S5 (pr4c00522_si_005.xlsx, Sheet1), 35 CON + 30 DCM per protein')
for prot, t in tally.items():
    print(f'  {prot:7s} {t["own"]:3d} in drawing order, {t["moved"]:2d} moved between groups, '
          f'{t["not"]:2d} not reproduced  (of {t["n"]})')
own = sum(t['own'] for t in tally.values())
moved = sum(t['moved'] for t in tally.values())
nr = sum(t['not'] for t in tally.values())
total = sum(t['n'] for t in tally.values())
for s in surprises:
    print('MISMATCH', s)
print(f'{nr} of {total} cells not reproduced (listed in the README).')
print(f'{own + moved} of {total - nr} reproducible cells reproduced '
      f'({own} at their own stream position, {moved} at another cell\'s).')
sys.exit(1 if surprises else 0)
