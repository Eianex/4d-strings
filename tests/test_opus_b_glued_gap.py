"""R5033-R5035: E6* norm classes and the glued hypercharge gap at levels 1, 2, 3 (exact)."""

import itertools
from fractions import Fraction as F

import sympy as sp

from strings4d.front_a29 import E6_CARTAN, tetracode


def _e6_dual_norms(box=2, cap=4):
    """{class: sorted norms <= cap} of E6* vectors in fundamental-weight coordinates."""
    g = sp.Matrix(E6_CARTAN)
    gi = g.inv()
    out = {0: set(), 1: set()}
    for m in itertools.product(range(-box, box + 1), repeat=6):
        if not any(m):
            continue
        v = sp.Matrix([m])
        n = (v * gi * v.T)[0]
        if n > cap:
            continue
        root_coords = v * gi
        out[0 if all(x.is_integer for x in root_coords) else 1].add(F(str(n)))
    return {k: sorted(v) for k, v in out.items()}


def test_r5033_e6_dual_norm_classes():
    assert _e6_dual_norms() == {0: [F(2), F(4)], 1: [F(4, 3), F(10, 3)]}


def _min_ratio(k):
    """Minimum of r = 2|x|^2 - 7/3 + 2|z|^2/k over tetracode-compatible class patterns, x != 0,
    k permuted blocks (the first k coordinates) and 4 - k spectators; returns (r, patterns)."""
    code = {w for w in tetracode()}
    signed = {tuple((e[i] * w[i]) % 3 for i in range(4))
              for w in code for e in itertools.product((1, 2), repeat=4)}
    norms = {0: [F(0), F(2), F(4)], 1: [F(4, 3), F(10, 3)]}
    best, how = None, []
    for word in signed:
        if len({word[i] != 0 for i in range(k)}) != 1:
            continue                                   # diagonal x: all or none of the k blocks
        cx = int(word[0] != 0)
        xs = [n for n in norms[cx] if n > 0]
        for nx in xs:
            spect = [norms[int(word[i] != 0)] for i in range(k, 4)]
            for nzs in itertools.product(*spect):
                if any(word[i] != 0 and n == 0 for i, n in zip(range(k, 4), nzs, strict=True)):
                    continue
                r = 2 * nx - F(7, 3) + 2 * sum(nzs, F(0)) / k
                if best is None or r < best:
                    best, how = r, []
                if r == best:
                    how.append((word, nx, nzs))
    return best, how


def test_r5033_level_two_reaches_five_thirds_two_ways():
    r, how = _min_ratio(2)
    assert r == F(5, 3)
    kinds = {(w[0] != 0, sum(1 for n in nz if n)) for w, _, nz in how}
    assert kinds == {(False, 0), (True, 1)}            # root x, z = 0  |  weight x, one spectator


def test_r5035_levels_one_and_three():
    assert _min_ratio(1)[0] == F(5, 3)
    r3, how3 = _min_ratio(3)
    assert r3 == F(1, 3)
    assert all(w[3] == 0 and nz == (0,) for w, _, nz in how3)
