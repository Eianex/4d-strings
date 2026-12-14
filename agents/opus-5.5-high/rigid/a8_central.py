# ruff: noqa  (scratch scan script, see README.md)
from pathlib import Path
import sys, time, random
_ROOT = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(_ROOT / 'src')); sys.path.insert(0, str(_ROOT / 'tests'))
import sympy as sp
from collections import Counter
from strings4d.niemeier_a8 import ComponentCycle, FrameAction
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, roots_orthogonal
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.z6ii_chirality import invariant_basis
from strings4d.z6ii_flat import left_handed_with_r
from strings4d.lattice_lift import integer_kernel
import test_a8_colour_dynamics as cd
sf, v = cd._model()
model = sf.m
class InnerModel(GluedModelA8):
    @property
    def element(self):
        return self.action()[:24, :24]
sh = InnerModel(model.ku, model.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))
b1, gram = invariant_basis(sh, 1)
B = b1[:, :24] * ORTHO
E = sp.eye(27)
rq = [B * (E.row(i) - E.row(j)).T for i, j in roots_orthogonal(model.ku, model.kw)]
R = sp.Matrix.hstack(*rq).T   # roots x 22 (charges)
print('root rank', R.rank(), 'of', B.rows)
# check: Astra's v gives a; is it central? (should not be)
a_astra = 6 * v * B.T * gram.inv()
print('astra a', list(a_astra), 'central?', all(x % 6 == 0 for x in (R * a_astra.T)))
# central lattice: a in Z^22 with R a = 0 mod 6  <=> [R | 6I] kernel
print('R integral', all(x.is_integer for x in R))
ker = integer_kernel(sp.Matrix.vstack(R.T, 6 * sp.eye(R.rows)))  # rows: (a, t) with R a + 6 t = 0
A = sp.Matrix([list(r[:22]) for r in ker.tolist()])
print('central generators', A.rows)
from strings4d.leech import _int_row_reduce
import numpy as np
h, _, rk = _int_row_reduce(np.array(A.tolist(), dtype=object))
A = sp.Matrix([list(x) for x in h[:rk]])
print(A)
import pickle; pickle.dump((A, R), open(str(Path(__file__).with_name('a8_central.pkl')), 'wb'))
