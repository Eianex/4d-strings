# ruff: noqa  (scratch: spectra of every level-matched order-6 orbit)
"""Spectra, chirality, Green-Schwarz, anomalous U(1) and family indices (regular and diagonal-weak
embeddings) of every level-matched order-6 central-shift orbit in shifts_<name>.pkl.
Caches models_<name>.pkl {(plane index, a): data}. Usage: python models.py NAME [max_minutes]"""
import sys, time, pickle
from collections import Counter
from pathlib import Path
import numpy as np
import strings4d.rigid_lattice_census as C
from strings4d.rigid_wilson_lines import invariant_data
import strings4d.leech, strings4d.z6ii_g3, strings4d.z6ii_chirality

# speed: LLL by PARI (any reduced basis gives the same lattice-point enumeration; the spectra
# were checked identical against strings4d.niemeier_e6_shift.shift_counts)
from fractions import Fraction
import cypari2
_pari = cypari2.Pari()


def _cached_lll(g, *args):
    n = len(g)
    den = 1
    for row in g:
        for x in row:
            den = den * Fraction(x).denominator // __import__('math').gcd(den, Fraction(x).denominator)
    G = _pari.matrix(n, n, [int(Fraction(x) * den) for row in g for x in row])
    T = _pari.qflllgram(G)
    assert int(_pari.matsize(T)[1]) == n
    t = [[int(T[i, j]) for i in range(n)] for j in range(n)]
    gf = [[Fraction(x) for x in row] for row in g]
    gr = [[sum(t[i][k] * gf[k][l] * t[j][l] for k in range(n) for l in range(n) if t[i][k] and t[j][l])
           for j in range(n)] for i in range(n)]
    return t, gr


strings4d.z6ii_g3.lll_gram = _cached_lll
strings4d.z6ii_chirality.lll_gram = _cached_lll

here = Path(__file__).parent
name = sys.argv[1]
budget = 60 * float(sys.argv[2]) if len(sys.argv) > 2 else 1e9
tag = name.replace('^', '')
cen = pickle.load(open(here / f'census_{tag}.pkl', 'rb'))
sh = pickle.load(open(here / f'shifts_{tag}.pkl', 'rb'))
out = here / f'models_{tag}.pkl'
res = pickle.load(open(out, 'rb')) if out.exists() else {}
t0 = time.time()
for i, p in enumerate(cen['planes']):
    s = sh.get(i)
    if not s or s.get('skipped') or not s['o6']:
        continue
    todo = [o for o in s['o6'] if (i, o['a']) not in res]
    if not todo:
        continue
    u, w = np.array(p['u']), np.array(p['w'])
    m = C.background(name, u, w)
    _, g1 = invariant_data(m)
    _, rq = C.i_root_charges(name, m, u, w)
    for o in todo:
        if time.time() - t0 > budget:
            print('budget reached', flush=True); sys.exit(0)
        t1 = time.time()
        try:
            fs = C.spectrum_fast(m, list(o["a"]))
        except AssertionError as e:
            print('fast path failed, exact fallback', i, o['a'], repr(e)[:120], flush=True)
            try:
                fs = C.spectrum(m, list(o["a"]))
            except AssertionError as e2:
                print('EXACT FAILED', i, o['a'], repr(e2)[:200], flush=True)
                res[(i, o['a'])] = dict(label=p['label'], error=repr(e2), size=o['size'])
                pickle.dump(res, open(out, 'wb'))
                continue
        chiral, gs, anom = C.anomaly_data(fs, g1)
        reg, dia, three = C.family_indices(fs, g1, rq) if chiral else ({}, {}, [])
        res[(i, o['a'])] = dict(label=p['label'], fields=fs, nfields=sum(fs.values()), chiral=chiral,
                                gs=gs, anomalous=anom, reg=reg, dia=dia, three=three, size=o['size'])
        pickle.dump(res, open(out, 'wb'))
        print(name, i, p['label'], o['a'], 'fields', sum(fs.values()), 'chiral', chiral, 'GS', gs,
              'anom', anom, 'reg', dict(sorted(reg.items())), 'diag', dict(sorted(dia.items())),
              f'{time.time()-t1:.0f}s', flush=True)
print('done', name, f'{time.time()-t0:.0f}s')
