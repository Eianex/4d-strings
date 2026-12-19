# ruff: noqa  (scratch: the precision fix of the fast spectrum leaves earlier spectra unchanged)
import pickle, random, sys, time
import numpy as np
import strings4d.rigid_lattice_census as C
from pathlib import Path
here = Path(__file__).parent
random.seed(1)
bad = 0; n = 0; t0 = time.time()
for tag, name in [('A83', 'A8^3'), ('D64', 'D6^4'), ('A64', 'A6^4'), ('D46', 'D4^6'), ('E64', 'E6^4')]:
    cen = pickle.load(open(here / f'census_{tag}.pkl', 'rb'))
    mo = pickle.load(open(here / f'models_{tag}.pkl', 'rb'))
    keys = random.sample(sorted(mo), min(8, len(mo)))
    for i, a in keys:
        p = cen['planes'][i]
        m = C.background(name, np.array(p['u']), np.array(p['w']))
        f = C.spectrum_fast(m, list(a))
        n += 1; ok = f == mo[(i, a)]['fields']; bad += not ok
        print(name, i + 1, a, ok, flush=True)
print('checked', n, 'differences', bad, f'{time.time()-t0:.0f}s')
