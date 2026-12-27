# ruff: noqa: E501
r"""controlled_sets_zero.py for sets with triplets of the hidden SU(2) (task m13): their invariants have roots of 2, so `e62f_set_rules.exact` cannot write them with whole numbers.

Here the reduced echelon form is kept as floats when it is not twelfths of whole numbers, and A v = 0 is checked to 1e-8; a coefficient r sqrt(2) keeps its root with 90 digits, so that the zero can be sharpened.  The coefficients are random draws.
With a model key in M13_SIZES the size of every cubic term is the exact one, y / (g sqrt 2) of a2cubed_filters.strength (g_st = sqrt 2 g); its phase and all higher terms are still draws.
Run as controlled_sets_zero.py; with M13_RUN=NAME the main of the module NAME runs with these replacements.
"""

import importlib
import os
import sys
import tempfile
from fractions import Fraction

import controlled_sets_zero as cz
import e62f_set_rules as sr
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np

plain = sr.exact


def exact(v, a):
    try:
        return plain(v, a)
    except AssertionError:
        v, row = v.T.copy(), 0
        for c in range(v.shape[1]):
            if row == len(v):
                break
            k = row + int(np.abs(v[row:, c]).argmax())
            if abs(v[k, c]) < 1e-7:
                continue
            v[[row, k]] = v[[k, row]]
            v[row] /= v[row, c]
            o = np.arange(len(v)) != row
            v[o] -= np.outer(v[o, c], v[row])
            row += 1
        v[np.abs(v) < 1e-10] = 0
        assert row == len(v) and np.abs(a @ v.T).max(initial=0) < 1e-8
        return 12 * v.T


MODEL = []


def strength(comps):
    """y / g of a cubic term between components (multiplet, component)."""
    import a2cubed_filters as fl
    if not MODEL:
        import a2cubed_rank_fields as rf
        import allorders_labels as al
        import m13_labels as ml
        m = ml.model(os.environ["M13_SIZES"])
        with tempfile.TemporaryDirectory() as d:
            MODEL.append(rf.load(al.defs(m, d), 0, m["order"], m["torsion"]))
    return fl.strength(MODEL[0], [c[0] for c in comps], [c[1] for c in comps])


class Zero(cz.Zero):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        with mp.workdps(90):
            r2 = mp.sqrt(2)
            for z in self.c:
                for i, (a, f) in enumerate(z):
                    if f.denominator > 144:
                        g = Fraction(float(f) / 2**0.5).limit_denominator(144)
                        assert abs(float(f) - float(g) * 2**0.5) < 1e-7, f
                        z[i] = mp.mpc(a) * r2, g
        if os.environ.get("M13_SIZES"):
            self.sizes = {}
            for i in np.flatnonzero(self.k == 3):
                js = [int(self.f[i]), *(int(self.t.on[k]) for k in np.repeat(np.arange(self.t.n), self.e[i].astype(int)))]
                assert len(set(js)) == 3, "repeated field in a cubic: factor not written"
                js.sort()
                y = strength([self.t.c.comp[j] for j in js]) / 2**0.5
                now = abs(sum(complex(a) * float(f) for a, f in self.c[i]))
                assert y > 0, js
                self.c[i] = [(mp.mpc(a) * y / now, f) for a, f in self.c[i]]
                self.sizes[" ".join(self.t.c.name[j] for j in js)] = y
        self.val = np.array([sum(complex(a) * float(y) for a, y in z) for z in self.c])


sr.exact, mv.tidy, cz.Zero = exact, list, Zero

if __name__ == "__main__":
    importlib.import_module(os.environ.get("M13_RUN", "controlled_sets_zero")).main(*sys.argv[1:])
