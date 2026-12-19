# ruff: noqa  (scratch: the census tables)
"""Reads census_*.pkl, shifts_*.pkl, models_*.pkl and writes census_table.md (one row per
background) and prints the per-lattice summary and the three-family list."""
import pickle
from collections import Counter
from pathlib import Path
import sympy as sp
from strings4d.niemeier_glue import NAMES

here = Path(__file__).parent


def group(label, rank):
    u = 22 - rank
    return label + (f' + U(1)^{u}' if u else '') if label != 'none' else f'U(1)^{u}'


rows, summary, three = [], [], []
tot = Counter()
for name in NAMES:
    tag = name.replace('^', '')
    cen = pickle.load(open(here / f'census_{tag}.pkl', 'rb'))
    sh = pickle.load(open(here / f'shifts_{tag}.pkl', 'rb')) if (here / f'shifts_{tag}.pkl').exists() else {}
    mo = pickle.load(open(here / f'models_{tag}.pkl', 'rb')) if (here / f'models_{tag}.pkl').exists() else {}
    s = Counter()
    for i, p in enumerate(cen['planes']):
        d = sh.get(i)
        if d is None:
            nm, cl, note = '?', '?', 'not run'
        elif d.get('skipped'):
            nm, cl, note = '?', d['classes'], 'skipped'
        else:
            nm, cl, note = len(d['o6']), d['classes'], ''
        ms = {a: v for (j, a), v in mo.items() if j == i and 'error' not in v}
        errs = sum(1 for (j, a), v in mo.items() if j == i and 'error' in v)
        done = len(ms)
        ch = sum(1 for v in ms.values() if v['chiral'])
        gs = all(v['gs'] for v in ms.values())
        r3 = [a for a, v in ms.items() if v['reg'].get(3)]
        d3 = [a for a, v in ms.items() if v['dia'].get(3)]
        r3f = [a for a in r3 if not ms[a]['anomalous']]
        fps = {(v['nfields'], v['chiral'], v['anomalous'], tuple(sorted(v['reg'].items())),
                tuple(sorted(v['dia'].items())),
                tuple(sorted(Counter(t for (q, t, r), n in v['fields'].items() for _ in range(n)).items())))
               for v in ms.values()}
        s['spectra_distinct'] += len(fps)
        if isinstance(nm, int) and done < nm:
            note = f'{done}/{nm} spectra'
        if errs:
            note = (note + '; ' if note else '') + f'{errs} spectrum error'
        rows.append((name, i + 1, p['label'], group(p['label'], p['gauge_rank']), p['O_I'], cl, nm, ch, len(r3), len(d3), len(r3f), gs, note))
        s['backgrounds'] += 1
        s['with_models'] += 1 if isinstance(nm, int) and nm else 0
        s['models'] += nm if isinstance(nm, int) else 0
        s['spectra'] += done
        s['chiral'] += ch
        s['reg3'] += len(r3)
        s['dia3'] += len(d3)
        s['reg3_noU1'] += len(r3f)
        s['bg_reg3'] += 1 if r3 else 0
        s['skipped'] += 1 if d is not None and d.get('skipped') else 0
        s['gs_fail'] += 0 if gs else 1
        for a in r3:
            v = ms[a]
            three.append((name, i + 1, p['label'], a, v['nfields'], v['anomalous'], v['reg'], v['dia']))
    summary.append((name, s))
    tot.update(s)
with open(here / 'census_table.md', 'w') as f:
    f.write('| L | # | roots of I | gauge group | |O(I)| | central classes | models | chiral | 3 fam. regular | 3 fam. diagonal | 3 fam. regular, no anom. U(1) | GS ok | note |\n')
    f.write('|' + '---|' * 13 + '\n')
    for r in rows:
        f.write('| ' + ' | '.join(str(x) for x in r) + ' |\n')
print('| L | backgrounds | with models | models | spectra done | distinct spectra | chiral | 3 fam. regular (backgrounds) | 3 fam. diagonal | regular, no anomalous U(1) |')
for name, s in summary:
    print(f"| {name} | {s['backgrounds']} | {s['with_models']} | {s['models']} | {s['spectra']} | {s['spectra_distinct']} | {s['chiral']} | {s['reg3']} ({s['bg_reg3']}) | {s['dia3']} | {s['reg3_noU1']} |")
print('TOTAL', dict(tot))
pickle.dump(three, open(here / 'three_family.pkl', 'wb'))
for t in three:
    print(t[:6], dict(sorted(t[6].items())))
