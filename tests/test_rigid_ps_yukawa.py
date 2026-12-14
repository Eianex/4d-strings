"""Masses and Yukawa couplings of the rigid Pati-Salam vacuum (R037), notes/d4-rigidity.md 7.5.

opus-5.5-high, 2026-12-14. Class V, the nine vevs of R037 (the seven R036 vevs plus the weak-weak
components of a 15bar and a 15, both g^2). Unbroken SU(4)_C x SU(2)_L x SU(2)_A x SU(2)_B x SU(6)_h
x U(1)^3; SU(2)_A and SU(2)_B play the same role (either is SU(2)_R, the other is SU(2)').

Selection rules for a monomial psi_1 ... psi_m * prod phi_i^{n_i} (psi light, phi the vevs):
gauge invariance sum q_psi + n . V = 0 with integer n_i >= 0 (the vev rows have one relation k, so
n = n_0 + s k), twist sum 0 mod 6, and H-momentum sum (1, 1, 1) when the total degree is 3. They
are necessary rules: an allowed term may still vanish. Everything is exact (sympy / Fraction).
"""

import functools
import itertools
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import sympy as sp

A_CLASS_V = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)


def _add(x, y):
    return tuple(p + q for p, q in zip(x, y, strict=True))


def _neg(x):
    return tuple(-p for p in x)


def _frac(x):
    n, d = sp.fraction(sp.nsimplify(x))
    return Fraction(int(n), int(d))


@functools.lru_cache(maxsize=1)
def _vacuum():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_rigid_non_chiral as rn
    from strings4d.z6ii_chirality import invariant_basis

    fields = [(tuple(q), t, tuple(sp.Rational(x) for x in r))
              for q, t, r in rn._rigid_fields(A_CLASS_V)]
    info = {q: (t, r) for q, t, r in fields}
    vev = [tuple(sp.Rational(x) for x in row.split()) for row in rn._PS_VACUUM + rn._PS_FIFTEENS]
    _, sh = rn._rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()
    R = rn._root_charges()
    pos = [tuple(R.row(i)) for i in range(R.rows)]
    roots = set(pos) | {_neg(r) for r in pos}
    M = sp.Matrix([list(q) for q in vev])
    GB = M * gi
    unbroken = [r for r in roots if not any(sp.Matrix([r]) * GB.T)]
    ub = set(unbroken)
    parent = {r: r for r in unbroken}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for r in unbroken:
        for s in unbroken:
            if _add(r, s) in ub:
                parent[find(r)] = find(s)
    comps = defaultdict(list)
    for r in unbroken:
        comps[find(r)].append(r)
    comps = list(comps.values())
    assert sorted(len(c) for c in comps) == [1, 1, 1, 1, 1, 1, 12, 30]
    s4 = next(c for c in comps if len(c) == 12)
    s6 = next(c for c in comps if len(c) == 30)
    su2 = sorted(c[0] for c in comps if len(c) == 1 and c[0] > _neg(c[0]))
    # multiplets of the unbroken group: orbits under unbroken roots inside one (t, r) block
    light = {q: info[q] for q, _, _ in fields if q not in vev}
    seen, mults = set(), []
    for q in light:
        if q in seen:
            continue
        o, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for r in unbroken:
                y = _add(x, r)
                if light.get(y) == light[q] and y not in o:
                    o.add(y)
                    todo.append(y)
        seen |= o
        mults.append({"q": sorted(o), "t": light[q][0], "r": light[q][1]})

    def orbit(q, rts, S):
        o, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for r in rts:
                y = _add(x, r)
                if y in S and y not in o:
                    o.add(y)
                    todo.append(y)
        return len(o)

    h4 = gi * sum((j * j * sp.Matrix(r) for j, r in enumerate(sorted(s4), 3)), sp.zeros(22, 1))
    for m in mults:
        S = set(m["q"])
        d = [orbit(m["q"][0], g, S) for g in [s4] + [[e, _neg(e)] for e in su2] + [s6]]
        m["dims"] = tuple(d)
        m["a4"] = sp.sign(sum((sp.Matrix([x]) * h4)[0] ** 3 for x in S))
    # SU(2)_L: the SU(2) under which some SU(4) quartet is a doublet and the other two are trivial
    iL = next(i for i in range(3) for m in mults
              if m["dims"][0] == 4 and m["dims"][1 + i] == 2 and sum(m["dims"][1:4]) == 4)
    iA, iB = (i for i in range(3) if i != iL)
    for m in mults:
        d = m["dims"]
        m["ps"] = (d[0], d[1 + iL], d[1 + iA], d[1 + iB], d[4])  # (SU4, L, A, B, h)
    # super-Higgs: broken roots acting on the vevs give the eaten (Goldstone) directions
    mid = {q: i for i, m in enumerate(mults) for q in m["q"]}
    eaten = Counter()
    for a in roots - ub:
        img = {mid[_add(p, a)] for p in vev if info.get(_add(p, a)) == info[p]}
        eaten[tuple(sorted(img))] += 1
    # linear algebra for the charge test: q = c . V8 + res (V8 = the vevs without the first)
    (k,) = M.T.nullspace()
    k = [int(x) for x in k * sp.ilcm(*[sp.fraction(x)[1] for x in k])]
    assert k == [1, 1, -2, 2, 2, 1, 1, 2, 2]
    M8 = M[1:, :]
    G = M8 * gi * M8.T
    G = G.inv()
    lin = {}
    for q in info:
        c = sp.Matrix([q]) * gi * M8.T * G
        res = sp.Matrix([q]) - c * M8
        lin[q] = (tuple(_frac(x) for x in res), [Fraction(0)] + [_frac(x) for x in c])
    tw = [info[q][0] for q in vev]
    return dict(info=info, vev=vev, mults=mults, eaten=eaten, lin=lin, k=k, tw=tw)


def _solutions(qs, maxdeg):
    """All (degree, z6_ok, h_ok, n) with sum q + n . V = 0, n >= 0 integral, degree <= maxdeg."""
    D = _vacuum()
    lin, k, tw, info, vev = D["lin"], D["k"], D["tw"], D["info"], D["vev"]
    a = [-sum(x) for x in zip(*(lin[q][1] for q in qs), strict=True)]
    s = -a[0] - math.floor(-a[0])  # k[0] = 1 fixes s mod 1
    if not all((x + s * y).denominator == 1 for x, y in zip(a, k, strict=True)):
        return []
    lo = max(-x / y for x, y in zip(a, k, strict=True) if y > 0)
    hi = min(-x / y for x, y in zip(a, k, strict=True) if y < 0)
    s += math.ceil(lo - s)
    out = []
    while s <= hi:
        n = [int(x + s * y) for x, y in zip(a, k, strict=True)]
        deg = len(qs) + sum(n)
        if deg > maxdeg:
            break
        z6 = (sum(info[q][0] for q in qs) + sum(x * t for x, t in zip(n, tw, strict=True))) % 6
        h = True
        if deg == 3:
            rs = [info[q][1] for q in qs] + [info[p][1] for x, p in zip(n, vev, strict=True)
                                             for _ in range(x)]
            h = tuple(map(sum, zip(*rs, strict=True))) == (1, 1, 1)
        out.append((deg, z6 == 0, h, tuple(n)))
        s += 1
    return out


def _monomials(ms, maxdeg=40):
    """Sorted solutions for one component of each multiplet in ms (meet in the middle)."""
    lin = _vacuum()["lin"]
    half = len(ms) // 2

    def sums(part):
        out = defaultdict(list)
        for comp in itertools.product(*(m["q"] for m in part)):
            out[tuple(map(sum, zip(*(lin[q][0] for q in comp), strict=True)))].append(comp)
        return out

    left, right = sums(ms[:half]), sums(ms[half:])
    found = set()
    for res, combos in right.items():
        for c1 in left.get(_neg(res), []):
            for c2 in combos:
                found.update(_solutions(list(c1 + c2), maxdeg))
    return sorted(found)


def _mass_degree(m1, m2):
    """Lowest degree of an allowed bilinear m1 m2 prod phi^n (None: forbidden at every order;
    2: an exact vector-like pair with n = 0 only, i.e. massless string states, mass 0)."""
    sols = [s for s in _monomials([m1, m2]) if s[1] and s[2]]
    return min(s[0] for s in sols) if sols else None


def _find(ps, a4=None):
    return [m for m in _vacuum()["mults"] if m["ps"] == ps and (a4 is None or m["a4"] == a4)]


def test_the_only_higgs_bidoublet_is_one_doublet_of_su2_prime_and_the_families_are_t1():
    """Light spectrum after the super-Higgs effect. The (4, 2_L) multiplets from g^2 (one 4, one
    4bar: the 15bar and 15 that carry vevs) are entirely eaten by the SU(6) / (SU(4) x SU(2)_L)
    gauge bosons, so the light families are the two (4, 2_L, 1, 1) from g^1, with identical twist,
    H-momentum and unbroken charges, and the antifamilies are one (4bar, 1, 2, 2). The only
    multiplet that is a doublet of both SU(2)_L and SU(2)_R is a single (1, 2, 2, 2) from g^2: no
    (1, 2, 2, 1) exists, whichever of SU(2)_A, SU(2)_B is called SU(2)_R."""
    D = _vacuum()
    mults, eaten = D["mults"], D["eaten"]
    assert len(mults) == 137
    vis = Counter((m["ps"][:4], m["a4"], m["t"]) for m in mults if m["ps"][:4] != (1, 1, 1, 1))
    f = next(m["a4"] for m in mults if m["ps"] == (4, 1, 2, 2, 1))  # the antifamily sign
    assert vis == {
        ((4, 2, 1, 1), -f, 1): 2, ((4, 2, 1, 1), -f, 2): 1, ((4, 2, 1, 1), f, 2): 1,
        ((4, 1, 2, 2), f, 2): 1, ((1, 2, 2, 2), 0, 2): 1,
        ((4, 1, 1, 1), -f, 1): 2, ((4, 1, 1, 1), -f, 2): 2, ((4, 1, 1, 1), -f, 3): 2,
        ((4, 1, 1, 1), f, 1): 2, ((4, 1, 1, 1), f, 2): 2, ((4, 1, 1, 1), f, 3): 2,
        ((6, 1, 1, 1), 0, 1): 2, ((6, 1, 1, 1), 0, 2): 2, ((6, 2, 1, 1), 0, 2): 1,
        ((1, 2, 1, 1), 0, 1): 4, ((1, 2, 1, 1), 0, 2): 2, ((1, 2, 1, 1), 0, 3): 4,
        ((1, 1, 2, 1), 0, 1): 2, ((1, 1, 2, 1), 0, 4): 2,
        ((1, 1, 1, 2), 0, 1): 2, ((1, 1, 1, 2), 0, 4): 2,
        ((1, 1, 2, 2), 0, 1): 2, ((1, 1, 2, 2), 0, 2): 2,
    }
    idx = {id(m): i for i, m in enumerate(mults)}
    g2 = [idx[id(m)] for m in _find((4, 2, 1, 1, 1)) if m["t"] == 2]
    assert all(eaten[(i,)] == 8 for i in g2)  # 8 broken roots each, a single image: fully eaten
    fam = [m for m in _find((4, 2, 1, 1, 1)) if m["t"] == 1]
    assert {(m["t"], m["r"], m["a4"]) for m in fam} == {(1, fam[0]["r"], -f)}
    lin = D["lin"]
    assert {lin[q][0] for q in fam[0]["q"]} == {lin[q][0] for q in fam[1]["q"]}


def test_one_family_gets_a_yukawa_at_degree_six_the_other_has_a_holomorphic_zero():
    """F_a F^c H phi_5 phi_8 phi_9 (degree 6; phi_5 the g^3 vev, phi_8, phi_9 the 15bar and 15
    components) passes gauge invariance and Z6. F_b F^c H is forbidden at every order: the two
    families differ by q_b - q_a = (0,0,-1,1,1,0,0,1,1) . V, so F_b would need a negative power of
    phi_3 (a holomorphic zero, not a discrete symmetry). F^c H is the only SU(2)' singlet in
    F^c x H, so the mass matrices M_{i alpha} = y_i eps_{alpha beta} <H^beta> have rank <= 1 in
    each sector at every order in the vevs; with y_b = 0 the second family is exactly massless in
    the holomorphic basis. The H^3 correction F_a F^c H H H (degree 9) is also F_a only."""
    D = _vacuum()
    fam = [m for m in _find((4, 2, 1, 1, 1)) if m["t"] == 1]
    (fc,) = _find((4, 1, 2, 2, 1))
    (h,) = _find((1, 2, 2, 2, 1))
    yuk = [_monomials([m, fc, h]) for m in fam]
    assert sorted(len(y) for y in yuk) == [0, 1]  # one family at degree 6 only, nothing else
    fa, fb = (fam[0], fam[1]) if yuk[0] else (fam[1], fam[0])
    ya = yuk[0] or yuk[1]
    assert ya[0] == (6, True, True, (0, 0, 0, 0, 1, 0, 0, 1, 1))
    lin = D["lin"]
    pairs = [(x, y) for x in fa["q"] for y in fb["q"] if lin[x][0] == lin[y][0]]
    assert len(pairs) == 8
    M = sp.Matrix([list(q) for q in D["vev"]])
    for x, y in pairs:
        d = sp.Matrix([_add(y, _neg(x))])
        assert d == sp.Matrix([[0, 0, -1, 1, 1, 0, 0, 1, 1]]) * M
    h3 = [_monomials([m, fc, h, h, h], 9) for m in (fa, fb)]
    assert h3 == [[(9, True, True, (0, 0, 0, 0, 1, 0, 0, 2, 1))], []]
    # no mu-term: H H phi_8 fails the H-momentum rule (and vanishes: a single (2,2,2) is
    # pseudoreal, so H.H is antisymmetric); H^4 phi_8^2 (degree 6) is allowed
    assert _monomials([h, h], 13) == [(3, True, False, (0, 0, 0, 0, 0, 0, 0, 1, 0))]
    assert _monomials([h] * 4, 6) == [(6, True, True, (0, 0, 0, 0, 0, 0, 0, 2, 0))]


def test_dimension_five_proton_decay_operators_are_absent():
    """QQQL and u^c u^c d^c e^c sit in F F F F and F^c F^c F^c F^c (eps_{abcd} of SU(4)). With
    eps antisymmetric and the superfields commuting, the SU(2)_L x family part must be totally
    antisymmetric, so a nonzero F^4 needs both families twice: F_a F_a F_b F_b. That one is
    forbidden at every order; F_a^3 F_b (degree 7) and F_a F_b^3 (degree 11) pass the charge
    rules but vanish identically. F^c^4 is forbidden at every order."""
    fam = [m for m in _find((4, 2, 1, 1, 1)) if m["t"] == 1]
    (fc,) = _find((4, 1, 2, 2, 1))
    (h,) = _find((1, 2, 2, 2, 1))
    fa, fb = (fam[0], fam[1]) if _monomials([fam[0], fc, h], 6) else (fam[1], fam[0])
    assert _monomials([fa, fa, fb, fb]) == []
    assert _monomials([fc] * 4) == []
    assert _monomials([fa, fa, fa, fa]) == [] and _monomials([fb] * 4) == []
    assert _monomials([fa, fa, fa, fb], 7) == [(7, True, True, (0, 0, 0, 0, 2, 0, 0, 0, 1))]
    assert [s[0] for s in _monomials([fa, fb, fb, fb], 11)] == [11]


def _generic_rank(rows, cols, kind, rng):
    """Rank of the allowed mass matrix with random integer coefficients (fixed seed), restricted
    to the complement of the eaten (Goldstone) combinations, which get their mass from the D-terms.
    kind: 'sym' (real multiplets), 'anti' (pseudoreal), 'rect' (R x Rbar)."""
    D = _vacuum()
    idx = {id(m): i for i, m in enumerate(D["mults"])}
    W = sp.zeros(len(rows), len(cols))
    for i, x in enumerate(rows):
        for j, y in enumerate(cols):
            if kind != "rect" and (j < i or (kind == "anti" and i == j)):
                continue
            d = _mass_degree(x, y)
            if d is None or d == 2:  # forbidden, or an exact massless vector-like pair
                continue
            c = rng.randint(1, 10**6)
            W[i, j] = c
            if kind != "rect":
                W[j, i] = c if kind == "sym" else -c

    def light(ms):
        ids = [idx[id(x)] for x in ms]
        vecs = []
        for e in D["eaten"]:
            if set(e) & set(ids):
                assert set(e) <= set(ids)
                v = sp.zeros(len(ms), 1)
                for i in e:
                    v[ids.index(i)] = rng.randint(1, 10**6)
                vecs.append(v)
        if not vecs:
            return sp.eye(len(ms))
        return sp.Matrix.hstack(*sp.Matrix.hstack(*vecs).T.nullspace())

    Pr, Pc = light(rows), light(cols)
    return Pr.cols, Pc.cols, (Pr.T * W * Pc).rank()


def test_mass_terms_of_the_vector_like_exotics():
    """Lowest allowed degree of every bilinear among the light exotics (degree 2 = an exact
    vector-like pair of massless string states: n = 0 is the only solution, so it stays massless
    at every order), and the rank of the mass matrix with generic coefficients (heuristic).
    - (1, 2, 2, 2) (the Higgs) and (6, 2_L, 1, 1): single pseudoreal multiplets, no mass term.
    - (6, 1, 1, 1): one pair (g^1 x g^2) at degree 3; the other two 6s stay massless.
    - SU(2)_A and SU(2)_B doublets (4 + 4): no mass term at any order.
    - (1, 1, 2, 2): degrees 3, 4, 8, generic rank 3 of 4.
    - 4 x 4bar (5 + 5 light after the super-Higgs effect): degrees 3 to 12, rank 4: one pair stays.
    - SU(2)_L doublets (8 light): degrees 3 to 10, rank 8: all massive.
    - hidden 20s and (6, 6bar)s of SU(6)_h: only exact degree-2 pairs, so all stay massless."""
    import random

    rng = random.Random(20261214)
    mults = _vacuum()["mults"]

    def table(ps, conj_ps=None, a4=None):
        rows = _find(ps, a4)
        cols = rows if conj_ps is None else _find(conj_ps, -a4)
        pseudoreal = ps[0] != 4 and ps[1:4].count(2) % 2 == 1
        out = {}
        for i, x in enumerate(rows):
            for j, y in enumerate(cols):
                if cols is rows and (j < i or (i == j and pseudoreal)):
                    continue
                d = _mass_degree(x, y)
                if d is not None:
                    out[(x["t"], i, y["t"], j)] = d
        return rows, cols, out

    assert table((1, 2, 2, 2, 1))[2] == {}
    assert table((6, 2, 1, 1, 1))[2] == {}
    rows, _, out = table((6, 1, 1, 1, 1))
    assert list(out.values()) == [3] and {(a, c) for a, _, c, _ in out} == {(1, 2)}
    assert _generic_rank(rows, rows, "sym", rng) == (4, 4, 2)
    for ps in [(1, 1, 2, 1, 1), (1, 1, 1, 2, 1)]:
        rows, _, out = table(ps)
        assert len(rows) == 4 and out == {}
    rows, _, out = table((1, 1, 2, 2, 1))
    assert sorted(out.values()) == [3, 4, 8]
    assert _generic_rank(rows, rows, "sym", rng) == (4, 4, 3)
    f = next(m["a4"] for m in mults if m["ps"] == (4, 1, 2, 2, 1))
    rows, cols, out = table((4, 1, 1, 1, 1), (4, 1, 1, 1, 1), -f)
    assert sorted(set(out.values())) == [2, 3, 4, 5, 6, 10, 12]
    assert _generic_rank(rows, cols, "rect", rng) == (5, 5, 4)
    rows, _, out = table((1, 2, 1, 1, 1))
    assert sorted(set(out.values())) == [2, 3, 4, 6, 10]
    assert _generic_rank(rows, rows, "anti", rng) == (8, 8, 8)
    _, _, out = table((1, 1, 1, 1, 20))
    assert set(out.values()) == {2}
    h6 = [m for m in mults if m["ps"] == (1, 1, 1, 1, 6)]
    degs = {_mass_degree(x, y) for i, x in enumerate(h6) for y in h6[i + 1:]}
    assert degs == {None, 2} and len(h6) == 14


def test_the_r037_vacuum_has_one_cubic_f_term_source():
    """Correction to R037. The charge test there writes n = n_0 + s k with n_0 from
    gauss_jordan_solve (free parameter 0) and tries integer s only. For one g^1 singlet psi,
    n_0 = (-1/2, -1/2, 1, -1, 0, -1/2, -1/2, -1, 0) and s = 1/2 gives n = (0,0,0,0,1,0,0,0,1):
    psi phi_5 phi_9 (phi_5 a g^3 vev, phi_9 the 15 component) is gauge invariant, has twist sum
    1 + 3 + 2 = 6 and H-momenta adding up to (1, 1, 1). So F_psi = lambda phi_5 phi_9 and the
    nine-vev vacuum is F-flat only if this cubic coupling vanishes. Every other source is one of
    the five bilinears with a twist-3 partner."""
    D = _vacuum()
    mid = {q: m for m in D["mults"] for q in m["q"]}
    found = Counter()
    for q in D["info"]:
        if q in D["vev"]:
            continue
        for deg, z6, h, n in _solutions([q], 60):
            found[(deg, z6, h, D["info"][q][0], n if deg > 2 else None)] += 1
            if deg == 3:
                assert mid[q]["ps"] == (1, 1, 1, 1, 1) and len(mid[q]["q"]) == 1
                M = sp.Matrix([list(p) for p in D["vev"]])
                n0, free = M.T.gauss_jordan_solve(-sp.Matrix(q))
                n0 = n0.subs({f: 0 for f in free})
                k = sp.Matrix(D["k"])
                assert list(n0) == [sp.Rational(x, 2) for x in (-1, -1, 2, -2, 0, -1, -1, -2, 0)]
                assert list(n0 + k / 2) == list(n)
    cubic = (3, True, True, 1, (0, 0, 0, 0, 1, 0, 0, 0, 1))
    assert found == {(2, True, True, 3, None): 5, cubic: 1}
