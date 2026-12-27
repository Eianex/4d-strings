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


def test_r5036_case_b_is_trinification_with_the_right_line_in_the_spectator():
    """In E6 with a trinification A2^3 (colour, left, right): the Q-type 27 weights x (colour
    triplet, left doublet weight) number 12 (both 27 and 27bar classes); y = x - T3 - omega_C has
    norm 1/6 and is orthogonal to colour, right and the weak root (pure T8_L). On the 27 + 27bar,
    y gives Q/D-type values +-1/6, -+1/3 on (3,3b,1) and (1,3,3b), and 0 on (3b,1,3): within the
    exchanged pair the antiquarks are Y-neutral; their hypercharge must come from the spectator."""
    from collections import Counter

    from strings4d.front_a29 import e6_roots

    g = sp.Matrix(E6_CARTAN)
    gi = g.inv()
    roots = [sp.Matrix([r]) for r in e6_roots()]

    def ip(a, b):
        return (a * g * b.T)[0]

    found = None
    for a in roots:
        for b in (r for r in roots if ip(a, r) == -1):
            sa = [a, b, a + b]
            sa += [-v for v in sa]
            rest = [r for r in roots if all(ip(r, v) == 0 for v in sa)]
            for c in rest:
                for d in (r for r in rest if ip(c, r) == -1):
                    sb = [c, d, c + d]
                    sb += [-v for v in sb]
                    rest2 = [r for r in rest if all(ip(r, v) == 0 for v in sb)]
                    if len(rest2) == 6:
                        found = (sa, sb, rest2)
                        break
                if found:
                    break
            if found:
                break
        if found:
            break
    colour, left, right = found

    def proj(w, s):
        m = sp.Matrix([[ip(s[0], s[0]), ip(s[0], s[1])], [ip(s[1], s[0]), ip(s[1], s[1])]])
        v = sp.Matrix([ip(w, s[0]), ip(w, s[1])])
        return (v.T * m.inv() * v)[0]

    weights = []
    for m in itertools.product(range(-2, 3), repeat=6):
        v = sp.Matrix([m])
        if (v * gi * v.T)[0] == sp.Rational(4, 3):
            rc = v * gi
            if not all(x.is_integer for x in rc):
                weights.append(rc)
    assert len(weights) == 54
    alpha = left[0]
    two_thirds = sp.Rational(2, 3)
    q_type = [w for w in weights if proj(w, colour) == two_thirds and proj(w, left) == two_thirds
              and proj(w, right) == 0 and ip(w, alpha) in (1, -1)]
    assert len(q_type) == 12
    x = q_type[0]
    t3 = alpha * sp.Rational(ip(x, alpha), 2)
    m = sp.Matrix([[ip(colour[0], colour[0]), ip(colour[0], colour[1])],
                   [ip(colour[1], colour[0]), ip(colour[1], colour[1])]])
    co = m.inv() * sp.Matrix([ip(x, colour[0]), ip(x, colour[1])])
    y = x - t3 - (co[0] * colour[0] + co[1] * colour[1])
    assert ip(y, y) == sp.Rational(1, 6)
    assert all(ip(y, r) == 0 for r in colour + right) and ip(y, alpha) == 0
    by_block = Counter()
    for w in weights:
        key = (proj(w, colour) != 0, proj(w, left) != 0, proj(w, right) != 0)
        by_block[(key, ip(y, w))] += 1
    sixth, third = sp.Rational(1, 6), sp.Rational(1, 3)
    for key in [(True, True, False), (False, True, True)]:
        assert {v for (k, v) in by_block if k == key} == {sixth, -sixth, third, -third}
    assert {v for (k, v) in by_block if k == (True, False, True)} == {0}
