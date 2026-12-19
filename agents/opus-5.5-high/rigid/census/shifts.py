# ruff: noqa  (scratch: central shift orbits of every background)
"""For every plane orbit of census_<name>.pkl: central shift classes mod I*, their O(I)-orbits,
and the level-matched order-6 orbits. Writes shifts_<name>.pkl. Usage: python shifts.py NAME..."""
import sys, time, pickle
from collections import Counter
from pathlib import Path
import numpy as np
import strings4d.rigid_lattice_census as C
from strings4d.rigid_wilson_lines import invariant_data

here = Path(__file__).parent
LIMIT = 300000
for name in sys.argv[1:]:
    t0 = time.time()
    tag = name.replace('^', '')
    cen = pickle.load(open(here / f'census_{tag}.pkl', 'rb'))
    out = here / f'shifts_{tag}.pkl'
    res = pickle.load(open(out, 'rb')) if out.exists() else {}
    for i, p in enumerate(cen['planes']):
        if i in res:
            continue
        u, w = np.array(p['u']), np.array(p['w'])
        m = C.background(name, u, w)
        _, g1 = invariant_data(m)
        _, rq = C.i_root_charges(name, m, u, w)
        ncl = C.central_class_count(rq, g1)
        if ncl > LIMIT:
            res[i] = dict(label=p['label'], classes=ncl, skipped=True)
            print(name, i, p['label'], 'classes', ncl, 'SKIPPED', flush=True)
        else:
            s = C.shift_orbits(name, p)
            assert s['classes'] == ncl
            o6 = [o for o in s['orbits'] if o['order'] == 6 and o['lm']]
            res[i] = dict(label=p['label'], classes=ncl, orbits=s['orbits'], o6=o6, skipped=False)
            print(name, i, p['label'], 'classes', ncl, 'orbits', len(s['orbits']), 'o6lm orbits', len(o6),
                  f'{time.time()-t0:.0f}s', flush=True)
        pickle.dump(res, open(out, 'wb'))
