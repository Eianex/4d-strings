"""Picture-change and moving-lattice controls for the two R474 F7 candidates."""

from itertools import combinations

import sympy as sp
from astra20_flat_seven import CANDIDATES, A, T, full_singlets
from sympy.matrices.normalforms import smith_normal_form

from strings4d.niemeier_e6_shift import nsv_shift


def local_data(fields):
    r = tuple(sum(row) for row in zip(*(f[2] for f in fields), strict=True))
    assert r == (1, 2, 4)
    eligible = [{i for i, f in enumerate(fields) if f[2][k] > 0} for k in (1, 2)]
    choices = [
        (s, trio) for s in eligible[0] for trio in combinations(sorted(eligible[1] - {s}), 3)
    ]
    # For each such choice: 4 scalar zero-picture legs, 2 fermions and
    # 1 remaining scalar at -1, ignoring the order of the fermions.
    placements = 3 * len(choices)
    dims = []
    for plane in (1, 2):
        a = [sp.Rational(f[1] * (1, 2, 3)[plane], 6) % 1 for f in fields]
        twists = sum(x != 0 for x in a)
        winding = sum(a)
        assert winding.is_integer
        dims.append((twists, int(winding), int(twists - winding - 1), int(winding - 1)))
    return placements, dims


def moving_data(model):
    assert abs(model.gram.det()) == 1
    out = []
    for k in (1, 2, 3):
        g = model.action_in_basis(k)
        assert all(x.is_integer for x in g)
        diff = sp.eye(g.rows) - g
        smith = smith_normal_form(diff, domain=sp.ZZ)
        diag = tuple(abs(int(smith[j, j])) for j in range(diff.rank()))
        out.append((diag, nsv_shift(model, k)))
    return out


def check():
    model, *_ = A._model()
    moving = moving_data(model)
    assert moving == [((1,) * 6, 1), ((1,) * 4, 1), ((1, 1, 2, 2), 2)]
    print("moving Smith invariants and NSV multiplicities", moving, flush=True)
    y, singlets = full_singlets()
    v = sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == 0)
    assert len(v) == 73
    local = [local_data([v[i] for i in terms]) for terms in CANDIDATES]
    assert local == [(360, [(6, 2, 3, 1), (6, 3, 2, 2)]), (180, [(5, 2, 2, 1), (4, 2, 1, 1)])]
    print("local placements, plane data (moving legs, sum, two local bases):", local, flush=True)


if __name__ == "__main__":
    check()
