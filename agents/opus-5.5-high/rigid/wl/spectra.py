# ruff: noqa  (scratch scan script)
"""Spectra of the order-6 level-matched central shifts of every distinct Wilson-line background
found by survey.py. One representative plane per (Dynkin, class data) key. Caches fields in
spectra.pkl: {(lattice, key_index, a): (dynkin, fields)}. Usage: python spectra.py NAME [NAME..]"""
import sys, time, pickle
from collections import Counter
from pathlib import Path
import numpy as np
import sympy as sp
import strings4d.rigid_wilson_lines as W

here = Path(__file__).parent
cache = here / 'spectra.pkl'
done = pickle.load(open(cache, 'rb')) if cache.exists() else {}
t0 = time.time()
for name in sys.argv[1:]:
    rows = pickle.load(open(here / f"survey_{name.replace('^', '')}.pkl", 'rb'))
    seen = {}
    for row in rows:
        key = (tuple(row['dynkin']), row['classes'], tuple(sorted(row['orders'].items())), row['o6lm'])
        if key in seen or not row['o6s']:
            continue
        seen[key] = row
    for ki, (key, row) in enumerate(seen.items()):
        m = W.model(name, row['u'], row['w'])
        b1, g1 = W.invariant_data(m)
        for a in row['o6s']:
            ck = (name, ' '.join(row['dynkin']), tuple(a))
            if ck in done:
                continue
            fs = W.fields(m, a)
            chi = W.chiral_weights(fs)
            gs = W.green_schwarz_ok(fs, g1) if chi else True
            L = [sum(sp.Rational(q[i]) for q, _, _ in fs) for i in range(22)]
            done[ck] = dict(u=row['u'], w=row['w'], fields=fs, chiral=chi, gs=gs, anomalous=any(L))
            pickle.dump(done, open(cache, 'wb'))
            tw = Counter(t for _, t, _ in fs)
            print(name, ' '.join(row['dynkin']), a, 'fields', len(fs), 'chiral', chi, 'GS', gs,
                  'anomalousU1', any(L), dict(sorted(tw.items())), f'{time.time()-t0:.0f}s', flush=True)
print('done', f'{time.time()-t0:.0f}s')
