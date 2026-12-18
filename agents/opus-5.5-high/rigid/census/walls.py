# ruff: noqa  (scratch: wall flags of every regular three-family embedding)
"""For every model with a regular three-family embedding (three_family.pkl, from table.py):
the wall flags of strings4d.rigid_lattice_census.wall_flags for each such embedding, and a
one-line verdict per model. Writes walls.pkl."""
import pickle, sys
from collections import Counter
from pathlib import Path
import numpy as np
import strings4d.rigid_lattice_census as C
from strings4d.rigid_wilson_lines import invariant_data

here = Path(__file__).parent
three = pickle.load(open(here / 'three_family.pkl', 'rb'))
three = sorted(three, key=lambda t: (bool(t[5]), t[0], t[1]))  # no anomalous U(1) first
import time
t0 = time.time()
budget = 60 * float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
out = pickle.load(open(here / 'walls.pkl', 'rb')) if (here / 'walls.pkl').exists() else {}
cache = {}
mods = {}
for name, pi, label, a, nf, anom, reg, dia in three:
    if (name, pi, a) in out:
        continue
    if time.time() - t0 > budget:
        break
    tag = name.replace('^', '')
    if tag not in mods:
        mods[tag] = (pickle.load(open(here / f'census_{tag}.pkl', 'rb')),
                     pickle.load(open(here / f'models_{tag}.pkl', 'rb')))
    cen, mo = mods[tag]
    p = cen['planes'][pi - 1]
    key = (name, pi)
    if key not in cache:
        u, w = np.array(p['u']), np.array(p['w'])
        m = C.background(name, u, w)
        _, g1 = invariant_data(m)
        _, rq = C.i_root_charges(name, m, u, w)
        cache[key] = (m, g1, rq)
    m, g1, rq = cache[key]
    d = mo[(pi - 1, a)]
    embs = [e for e in d['three'] if e[0] == 'regular']
    t1 = time.time()
    flags = [C.wall_flags(d['fields'], g1, rq, e[2], e[3], e[4]) for e in embs]
    gg = sum(1 for f in flags if f['gg'])
    gg_break = sum(1 for f in flags if f['gg'] and f['su5_breakers'])
    ps_any = sum(1 for f in flags if any(x[0] or x[1] for x in f['ps']))
    ps_pair = sum(1 for f in flags if any(x[0] and x[1] for x in f['ps']))
    out[(name, pi, a)] = dict(label=label, nfields=nf, anomalous=anom, n_emb=len(embs), gg=gg,
                              gg_break=gg_break, ps_any=ps_any, ps_pair=ps_pair, flags=flags)
    print(name, pi, label, a, 'fields', nf, 'anomU1', anom, '| 3-fam regular embeddings', len(embs),
          '| in SU(5):', gg, 'with SU(5)-breaking SM singlets:', gg_break,
          '| SU(4)xSU(2)_R with (4,1,2) or (4b,1,2):', ps_any, 'with both:', ps_pair, f'{time.time() - t1:.0f}s', flush=True)
    if len(out) % 5 == 0:
        pickle.dump(out, open(here / 'walls.pkl', 'wb'))
pickle.dump(out, open(here / 'walls.pkl', 'wb'))
