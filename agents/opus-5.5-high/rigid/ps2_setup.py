# ruff: noqa  -- scratch: stage-1 PS data for the PS -> SM search (session 21), cached in a pickle
import sys, pickle, sympy as sp
from collections import Counter
sys.path.insert(0, 'tests')
import test_rigid_non_chiral as t
from strings4d.z6ii_chirality import invariant_basis
a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
F = t._rigid_fields(a)
print('mult', Counter(F.values()))
fields = [(tuple(q), tt, tuple(r), n) for (q, tt, r), n in F.items()]
_, sh = t._rigid_model()
gi = invariant_basis(sh, 1)[1].inv()
R = t._root_charges()
pos = [tuple(R.row(i)) for i in range(R.rows)]
vev = [tuple(sp.Rational(x) for x in row.split()) for row in t._PS_VACUUM]
pickle.dump(dict(fields=fields, gi=gi, pos=pos, vev=vev, w=t._PS_WEIGHTS), open(sys.argv[1], 'wb'))
