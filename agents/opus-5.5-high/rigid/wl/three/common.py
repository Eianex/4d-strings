# ruff: noqa  (scratch)
"""Load the three-family Wilson-line models from ../spectra.pkl (cached by ../spectra.py)."""
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

import strings4d.rigid_wilson_lines as W
import strings4d.rigid_wl_three as T

HERE = Path(__file__).parent
D = pickle.load(open(HERE.parent / 'spectra.pkl', 'rb'))
_cache = HERE / 'models.pkl'
_MC = pickle.load(open(_cache, 'rb')) if _cache.exists() else {}

THREE = [  # (background, shift) of the models with a regular family-type n = 3 (index_log.txt)
    ('A6 A6 A3 A3', (0, 0, 1, 1, 2, 2, 4, 0, 2, 4, 4, 1, 4, 0, 0, 0, 2, 0, 4, 0, 0, 4)),
    ('A6 A6 A3 A3', (0, 0, 1, 4, 2, 2, 4, 0, 2, 4, 4, 1, 4, 0, 0, 0, 2, 0, 4, 0, 0, 4)),
    ('A6 A6 A3 A3', (0, 0, 3, 1, 0, 2, 4, 0, 2, 4, 4, 5, 0, 0, 0, 0, 2, 0, 4, 0, 0, 4)),
    ('A6 A6 A3 A3', (0, 0, 3, 2, 0, 4, 2, 0, 4, 2, 2, 1, 0, 0, 0, 0, 4, 0, 2, 0, 0, 2)),
    ('A6 A6 A4 A1 A1', (0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 1, 2, 3, 3, 3, 3, 0, 0, 0, 0, 2, 0)),
    ('A6 A6 A4 A1 A1', (0, 0, 2, 2, 4, 0, 0, 0, 0, 0, 3, 4, 3, 3, 5, 5, 0, 0, 0, 0, 2, 0)),
    ('A7 A5 A3 A2 A1 A1', (0, 0, 0, 2, 0, 0, 2, 4, 2, 0, 3, 4, 1, 1, 3, 1, 0, 0, 1, 0, 0, 0)),
    ('A7 A5 A3 A2 A1 A1', (0, 0, 0, 2, 0, 3, 2, 1, 2, 0, 0, 4, 4, 4, 0, 4, 0, 0, 1, 0, 0, 0)),
    ('A7 A5 A3 A2 A1 A1', (0, 0, 0, 2, 0, 3, 2, 1, 2, 0, 2, 0, 4, 4, 4, 2, 0, 0, 2, 0, 0, 0)),
    ('A7 A6 A3 A2', (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 3, 0, 0, 3, 0, 0, 0, 0, 0, 0)),
    ('A7 A6 A3 A2', (0, 0, 3, 0, 3, 0, 0, 0, 0, 0, 1, 1, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0)),
    ('A8 A5 A3 A2 A1 A1', (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 2, 4, 5, 2, 0, 0, 0, 0, 0, 0)),
    ('A8 A5 A3 A2 A1 A1', (0, 0, 0, 2, 0, 0, 2, 4, 0, 0, 2, 5, 4, 0, 5, 0, 0, 0, 0, 0, 0, 0)),
    ('A8 A5 A5', (0, 0, 0, 3, 0, 3, 0, 3, 0, 3, 2, 4, 0, 2, 1, 1, 0, 0, 1, 0, 3, 0)),
    ('A8 A5 A5', (0, 0, 0, 3, 0, 3, 0, 3, 0, 3, 2, 4, 0, 2, 1, 5, 0, 0, 2, 0, 3, 0)),
]


def fr(x):
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


def load(dyn, a):
    """(T.Model, record) for one model; exact Gram inverse and roots cached in models.pkl."""
    d = D['A8^3', dyn, tuple(a)]
    key = ('A8^3', dyn)
    if key not in _MC:
        m = W.model('A8^3', d['u'], d['w'])
        _, g1 = W.invariant_data(m)
        gi = g1.inv()
        _MC[key] = dict(gi=[[fr(gi[i, j]) for j in range(22)] for i in range(22)],
                        roots=[tuple(fr(x) for x in r) for r in W.root_charges('A8^3', m).tolist()],
                        u=d['u'], w=d['w'])
        pickle.dump(_MC, open(_cache, 'wb'))
    mc = _MC[key]
    fields = []
    for (q, t, r), n in d['fields'].items():
        fields += [tuple(fr(x) for x in q)] * n
    return T.Model(mc['gi'], mc['roots'], fields), d
