"""astra's block rules (R033, R034) applied to the rigid class V vacua, notes/d4-rigidity.md 7.6.

opus-5.5-high, 2026-12-14. Our charge test of F-flatness uses gauge invariance, twist sum 0 mod 6
and H-momentum (1, 1, 1) at cubic order. astra's `factor_allowed` (R033, issue #120,
`strings4d.class_v_sources`) is a stronger necessary rule. It rebuilds the right-moving vertices in
the phase frame (`PhaseVertices`), assumes the internal planes D4, A2, D4 and the factor-preserving
supercurrent, and asks that the right momenta of the term can be absorbed by the picture changes
fixed by its total H-momentum (for total H = (1, 2, 1): one A2 root and zero D4 momentum).
`False` excludes a term under these assumptions; `True` only means "may still be nonzero". It is
not used for bilinears. `picture_masks` (R034, `strings4d.a8_balance`) refines it with local poles.

The adapter: astra's vertices are labelled by (charge, twist, H) with the same invariant basis as
our `_rigid_fields`, and the labels match ours one to one in class V (420) and class VI (436).
"""

import functools
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).parent))

A_CLASS_V = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)


@functools.lru_cache(maxsize=2)
def _vertices(a):
    """{(charge, twist, H): [Vertex, ...]} for the central shift a/6 of the rigid model."""
    import test_rigid_non_chiral as rn
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    from strings4d.z6ii_chirality import invariant_basis

    _, sh = rn._rigid_model()
    assert sh.element == sp.eye(24)  # identity frame: the phase construction applies directly
    left = invariant_basis(sh, 1)[0][:, :24]
    phases = PhaseVertices(sh, sp.Matrix([a]) * left / 6)
    out = defaultdict(list)
    for k in range(1, 6):
        for v in phases.matter_vertices(k):
            charge = tuple(sp.Matrix([v.left]) * sh.form[:24, :24] * left.T)
            out[charge, k, tuple(v.scalar_h)].append(v)
    return dict(out)


def _by_charge(a):
    """charge -> the unique vertex with that charge (true in class V)."""
    out = {}
    for (q, _, _), vs in _vertices(a).items():
        assert q not in out and len(vs) == 1
        out[q] = vs[0]
    return out


def test_astra_vertices_match_our_class_v_fields():
    """One vertex per field, same (charge, twist, H) labels as `_rigid_fields`."""
    import test_rigid_non_chiral as rn

    ours = sorted((tuple(q), t, tuple(r)) for q, t, r in rn._rigid_fields(A_CLASS_V))
    theirs = _vertices(A_CLASS_V)
    assert len(ours) == 420 and sorted(theirs) == ours
    assert all(len(v) == 1 for v in theirs.values())
    assert len(_by_charge(A_CLASS_V)) == 420


def _ps():
    import test_rigid_ps_yukawa as y

    return y, y._vacuum()


def _term(qs, n):
    """Vertices of psi_1 ... psi_m * prod phi_i^{n_i} in the R038 vacuum."""
    _, D = _ps()
    v = _by_charge(A_CLASS_V)
    return [v[q] for q in qs] + [v[p] for x, p in zip(n, D["vev"], strict=True) for _ in range(x)]


def _allowed(qs, n):
    from strings4d.class_v_sources import factor_allowed

    return len(qs) + sum(n) <= 2 or factor_allowed(_term(qs, n))


def _components(ms, maxdeg=40, limit=None):
    """{(degree, n): [component tuples]} of the charge-allowed terms of the multiplets ms (gauge,
    Z6 and the cubic H rule), by meet in the middle on the residual charges as in R041."""
    y, D = _ps()
    lin = D["lin"]
    half = len(ms) // 2

    def sums(part):
        out = defaultdict(list)
        for comp in itertools.product(*(m["q"] for m in part)):
            out[tuple(map(sum, zip(*(lin[q][0] for q in comp), strict=True)))].append(comp)
        return out

    left, right = sums(ms[:half]), sums(ms[half:])
    found = defaultdict(list)
    for res, combos in right.items():
        for c1 in left.get(y._neg(res), []):
            for c2 in combos:
                for deg, z6, h, n in y._solutions(list(c1 + c2), maxdeg):
                    if z6 and h and (limit is None or len(found[deg, n]) < limit):
                        found[deg, n].append(c1 + c2)
    return dict(found)


def _verdicts(ms, maxdeg=40, limit=None):
    """{(degree, n): set of factor_allowed verdicts over the components}."""
    return {k: {_allowed(c, k[1]) for c in cs} for k, cs in _components(ms, maxdeg, limit).items()}


def test_the_r038_cubic_source_passes_the_block_rules():
    """(a) The cubic psi phi_5 phi_9 of 7.5 (g^1 singlet psi, twists 1 + 3 + 2, H sum (1, 1, 1)) has
    no picture change, and its right momenta add up to zero: factor_allowed and picture_masks
    both let it through. It is the only F-term source of degree >= 3 up to degree 60, so the
    stronger rules do not make the nine-vev vacuum F-safe."""
    from strings4d.a8_balance import picture_masks
    from strings4d.a8_masses import h_total

    y, D = _ps()
    sources = []
    for q in D["info"]:
        if q in D["vev"]:
            continue
        for deg, z6, h, n in y._solutions([q], 60):
            if deg >= 3 and z6 and h:
                sources.append((q, deg, n))
    ((q, deg, n),) = sources
    assert (deg, n) == (3, (0, 0, 0, 0, 1, 0, 0, 0, 1))
    term = _term([q], n)
    assert h_total(*term) == (1, 1, 1)
    assert not any(map(sum, zip(*(v.right for v in term), strict=True)))
    assert _allowed([q], n) and picture_masks(term) == {0}


def _families():
    y, _ = _ps()
    fam = [m for m in y._find((4, 2, 1, 1, 1)) if m["t"] == 1]
    (fc,) = y._find((4, 1, 2, 2, 1))
    (h,) = y._find((1, 2, 2, 2, 1))
    fa, fb = (fam[0], fam[1]) if y._monomials([fam[0], fc, h], 6) else (fam[1], fam[0])
    return fa, fb, fc, h


def test_block_rules_on_the_yukawa_and_quartic_couplings_of_r041():
    """(b) The degree-6 Yukawa F_a F^c H phi_5 phi_8 phi_9 passes factor_allowed on all 32
    gauge-invariant component products, with 10 picture masks each: it may be nonzero. So do the
    H^3 correction F_a F^c H^3 phi_5 phi_8^2 phi_9 (degree 9; first 64 of 864 products checked)
    and F_a^3 F_b, F_a F_b^3 (degrees 7 and 11; these vanish by group theory anyway). The quartic
    H^4 phi_8^2 (degree 6, total H (2, 2, 1)) fails on all 216 products: excluded under the block
    assumptions. The F_b Yukawa stays forbidden at every order (the holomorphic zero of 7.5)."""
    from strings4d.a8_balance import picture_masks

    fa, fb, fc, h = _families()
    yuk = _components([fa, fc, h])
    key = (6, (0, 0, 0, 0, 1, 0, 0, 1, 1))
    assert list(yuk) == [key] and len(yuk[key]) == 32
    assert {(_allowed(c, key[1]), len(picture_masks(_term(c, key[1])))) for c in yuk[key]} == {
        (True, 10)
    }
    assert _components([fb, fc, h]) == {}

    def summary(ms, maxdeg, limit=None):
        return {k: (len(v), {_allowed(c, k[1]) for c in v[:limit]})
                for k, v in _components(ms, maxdeg).items()}

    assert summary([fa, fc, h, h, h], 9, 64) == {(9, (0, 0, 0, 0, 1, 0, 0, 2, 1)): (864, {True})}
    assert summary([h] * 4, 6) == {(6, (0, 0, 0, 0, 0, 0, 0, 2, 0)): (216, {False})}
    assert summary([fa, fa, fa, fb], 7, 64) == {(7, (0, 0, 0, 0, 2, 0, 0, 0, 1)): (144, {True})}
    assert summary([fa, fb, fb, fb], 11, 64) == {
        (11, (1, 1, 0, 0, 2, 1, 1, 0, 1)): (144, {True})
    }


def _block_degree(m1, m2):
    """Lowest degree of a bilinear m1 m2 prod phi^n allowed by the charge rules and by
    factor_allowed (2: an exact vector-like pair of massless states; None: no term)."""
    degs = [k[0] for k, v in _verdicts([m1, m2], limit=4).items() if True in v]
    return min(degs, default=None)


def test_block_rules_on_the_exotic_mass_terms_of_r041(monkeypatch):
    """(b) Exotic mass entries of 7.5 under the block rules. The verdict is the same on every
    component checked (four per solution). Excluded: (1, 1, 2, 2) at degrees 4 and 8; 4 x 4bar at
    degrees 4, 5, 10 and one of the two degree-6 entries; SU(2)_L doublets at degrees 4, 6, 10.
    Kept: every degree-3 entry, the exact degree-2 pairs, one 4 x 4bar entry at degree 6 and one
    at degree 12. With random coefficients (heuristic, Goldstones removed) the ranks drop:
    (1, 1, 2, 2) 3 -> 2, 4 x 4bar 4 -> 3, SU(2)_L doublets 8 -> 6. The (6, 1, 1, 1) pair is
    unchanged (rank 2)."""
    import random

    y, D = _ps()
    monkeypatch.setattr(y, "_mass_degree", _block_degree)
    rng = random.Random(20261214)
    mults = D["mults"]
    f = next(m["a4"] for m in mults if m["ps"] == (4, 1, 2, 2, 1))
    blocks = {
        "6": (y._find((6, 1, 1, 1, 1)), None, "sym"),
        "1122": (y._find((1, 1, 2, 2, 1)), None, "sym"),
        "44": (y._find((4, 1, 1, 1, 1), -f), y._find((4, 1, 1, 1, 1), f), "rect"),
        "2L": (y._find((1, 2, 1, 1, 1)), None, "anti"),
    }
    out = {}
    for name, (rows, cols, kind) in blocks.items():
        table = {}
        for i, x in enumerate(rows):
            for j, z in enumerate(cols or rows):
                if cols is None and (j < i or (j == i and kind == "anti")):
                    continue
                for (deg, _), v in _verdicts([x, z], limit=4).items():
                    assert len(v) == 1  # the same verdict on every component checked
                    table[deg] = table.get(deg, set()) | v
        out[name] = (sorted(table.items()), y._generic_rank(rows, cols or rows, kind, rng))
    yes, no = {True}, {False}
    assert out == {
        "6": ([(3, yes)], (4, 4, 2)),
        "1122": ([(3, yes), (4, no), (8, no)], (4, 4, 2)),
        "44": ([(2, yes), (3, yes), (4, no), (5, no), (6, {False, True}), (10, no), (12, yes)],
               (5, 5, 3)),
        "2L": ([(2, yes), (3, yes), (4, no), (6, no), (10, no)], (8, 8, 6)),
    }


def _independent_sources(vev, maxdeg=None):
    """[(psi, n)] with sum n_i q_i = -q_psi, n >= 0 integral, for independent vev rows."""
    import test_rigid_non_chiral as rn

    B = sp.Matrix([list(q) for q in vev])
    assert B.rank() == len(vev)
    out = []
    for q, _, _ in rn._rigid_fields(A_CLASS_V):
        q = tuple(q)
        if q in vev:
            continue
        try:
            n, free = B.T.gauss_jordan_solve(-sp.Matrix(q))
        except ValueError:
            continue
        assert free.shape[0] == 0
        if all(x.is_integer and x >= 0 for x in n):
            out.append((q, tuple(int(x) for x in n)))
    return out


def _rules(q, vev, n):
    """(degree, twist rule, cubic H rule, factor_allowed) for psi prod phi^n."""
    from strings4d.a8_masses import h_total
    from strings4d.class_v_sources import factor_allowed

    v = _by_charge(A_CLASS_V)
    term = [v[q]] + [v[p] for x, p in zip(n, vev, strict=True) for _ in range(x)]
    deg = len(term)
    z6 = sum(_vertex_twist(x) for x in term) % 6 == 0
    h = deg != 3 or h_total(*term) == (1, 1, 1)
    return deg, z6, h, deg <= 2 or factor_allowed(term)


@functools.cache
def _twists():
    return {id(v): k[1] for k, vs in _vertices(A_CLASS_V).items() for v in vs}


def _vertex_twist(v):
    return _twists()[id(v)]


def test_block_rules_on_the_r025_and_r029_vacua():
    """(c) Sanity checks. R029 (four vevs): the only sources at all are the two bilinears, which
    the block rules do not judge; nothing of degree >= 3 exists even before Z6 and H. R025 (seven
    vevs): the two cubic candidates psi phi_1 phi_7 and psi phi_1 phi_2 of #106 pass gauge, Z6
    and H, and also factor_allowed (no picture change, right momenta add up to zero), so R025
    stays not F-safe. Its only other source, psi phi_1 phi_2 phi_7 (degree 4), passes Z6 but
    fails factor_allowed."""
    import test_rigid_non_chiral as rn

    flat = [tuple(sp.Rational(x) for x in row.split()) for row in rn._FLAT_VACUUM]
    r029 = [_rules(q, flat, n) for q, n in _independent_sources(flat)]
    assert sorted(r029) == [(2, True, True, True)] * 2
    r025 = sorted(_rules(q, rn._SU5_VACUUM, n) + (n,)
                  for q, n in _independent_sources(rn._SU5_VACUUM))
    assert r025 == [
        (3, True, True, True, (1, 0, 0, 0, 0, 0, 1)),
        (3, True, True, True, (1, 1, 0, 0, 0, 0, 0)),
        (4, True, True, False, (1, 1, 0, 0, 0, 0, 1)),
    ]


A_CLASS_VI = (2, 4, 2, 2, 4) + (0,) * 5 + (3, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
# D-flat class VI supports with no source that passes the block rules, as positions in the sorted
# list of the 436 distinct charges (sampled with agents/opus-5.5-high/rigid/indep.py, seed 7).
_VI_SUPPORTS = {
    "35": (1, 11, 21, 71, 129, 160, 219, 229, 267, 289, 387, 392, 407, 412, 419),
    "39": (9, 34, 66, 130, 191, 210, 287, 296, 300, 302, 304, 328, 400, 408, 410, 420),
    "60": (2, 12, 133, 156, 190, 219, 267, 288, 308, 387, 397, 407, 419, 430),
    "170": (2, 4, 66, 71, 132, 210, 288, 296, 298, 328, 384, 392, 398, 409, 419),
    "174": (11, 19, 23, 33, 134, 211, 213, 259, 261, 327, 431, 432),
}


def _vi_sources(vev, qs, V, twist):
    """Charge-test sources psi prod phi^n of degree >= 3 (gauge, Z6, cubic H), each with its
    factor_allowed verdict. The rows are independent, so n is unique for each psi."""
    from strings4d.a8_masses import h_total
    from strings4d.class_v_sources import factor_allowed

    B = sp.Matrix([list(q) for q in vev])
    Q = sp.Matrix([list(q) for q in qs])
    N = -Q * B.T * (B * B.T).inv()
    resid = Q + N * B
    out = []
    for i, q in enumerate(qs):
        if q in vev or any(resid.row(i)):
            continue
        n = list(N.row(i))
        if not all(x.is_integer and x >= 0 for x in n) or sum(n) < 2:
            continue
        term = [q] + [p for x, p in zip(n, vev, strict=True) for _ in range(int(x))]
        if sum(twist[x] for x in term) % 6:
            continue
        term = [V[x] for x in term]
        if len(term) == 3 and h_total(*term) != (1, 1, 1):
            continue
        out.append((len(term), factor_allowed(term)))
    return sorted(out)


def _components_of(roots):
    parent = {r: r for r in roots}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for r in roots:
        for s in roots:
            if tuple(x + y for x, y in zip(r, s, strict=True)) in roots:
                parent[find(r)] = find(s)
    comps = defaultdict(list)
    for r in roots:
        comps[find(r)].append(r)
    return sorted(comps.values(), key=len)


def _georgi_glashow(chiral, su6, ip):
    """{index with Y = 0: number of colour triples} for which Y = diag(-1/3, -1/3, -1/3, 1/2,
    1/2, 0) on a 6 of su6 (SU(2)_L on the two 1/2 indices) turns the net chiral content into
    exactly two Standard-Model families (either orientation)."""
    from fractions import Fraction as Fr

    def sub(x, y):
        return tuple(p - q for p, q in zip(x, y, strict=True))

    roots = set(su6)
    q0 = next(q for q in chiral if sum(sub(y, q) in roots for y in chiral) == 5)
    mus = [q0] + [y for y in chiral if sub(y, q0) in roots]
    basis = sp.Matrix.hstack(*[sp.Matrix(x) for x in su6]).columnspace()[:5]
    lam = sp.symbols("l0:5")
    family = {(1, 1, Fr(1, 6)): 6, (2, 0, Fr(-2, 3)): 3, (2, 0, Fr(1, 3)): 3,
              (0, 1, Fr(-1, 2)): 2, (0, 0, Fr(1)): 1}
    targets = [{k: 2 * n for k, n in family.items()},
               {((3 - t) % 3, d, -y): 2 * n for (t, d, y), n in family.items()}]
    hits = defaultdict(int)
    for six in range(6):
        for col in itertools.combinations([i for i in range(6) if i != six], 3):
            pair = [i for i in range(6) if i != six and i not in col]
            y = [Fr(-1, 3) if i in col else Fr(1, 2) if i in pair else Fr(0) for i in range(6)]
            v = sum((x * b for x, b in zip(lam, basis, strict=True)), sp.zeros(22, 1))
            sol = sp.solve([ip(mus[j], v) - ip(mus[0], v) - (y[j] - y[0]) for j in range(1, 6)],
                           lam, dict=True)[0]
            v = v.subs(sol)
            a1, a2 = sub(mus[col[0]], mus[col[1]]), sub(mus[col[1]], mus[col[2]])
            w = sub(mus[pair[0]], mus[pair[1]])
            net = defaultdict(int)
            for q, n in chiral.items():
                k = (int((ip(q, a1) + 2 * ip(q, a2)) % 3), int(ip(q, w) % 2), Fr(str(ip(q, v))))
                net[k] += n
                net[(3 - k[0]) % 3, k[1], -k[2]] -= n
            if {k: n for k, n in net.items() if n > 0} in targets:
                hits[six] += 1
    return dict(hits)


def test_block_rules_make_five_class_vi_vacua_f_safe():
    """(d) Class VI. Five D-flat supports (sampled with indep.py, seed 7, 300 draws; 233 of the
    262 distinct supports are chiral) have charge-test sources starting at degree 4, the best
    case of 7.3, and every one of their sources of degree >= 3 fails factor_allowed. Under the
    block assumptions they are F-safe (to all orders: the rows are independent). Unbroken
    groups: SU(6) x SU(2)^k with k = 2, 1, 3, 2 (no U(1)), and SU(6) x SU(6) for "174". The four
    SU(6) x SU(2)^k vacua carry net chiral content 2 x 15bar plus four net 6s of SU(6), i.e. two
    families 2 x (15bar + 6 + 6) as in R036; here Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2, 0), the
    Georgi-Glashow hypercharge of an SU(5) inside SU(6), gives exactly two Standard-Model families
    for all 6 x 10 choices of the Y = 0 index and the colour triple (Weyl images of one another).
    Checked here for "39"; the scratch scan found the same for "35", "60", "170"."""
    import test_rigid_non_chiral as rn
    from strings4d.z6ii_chirality import invariant_basis

    verts = _vertices(A_CLASS_VI)
    assert len(verts) == 436 and all(len(v) == 1 for v in verts.values())
    V, twist = {}, {}
    for (q, k, _), (v,) in verts.items():
        assert q not in V  # one field per charge in class VI too
        V[q], twist[q] = v, k
    qs = sorted(V)
    L = sum((sp.Matrix([q]) for q in qs), sp.zeros(1, 22))
    R = rn._root_charges()
    pos = [tuple(R.row(i)) for i in range(R.rows)]
    roots = set(pos) | {tuple(-x for x in r) for r in pos}
    _, sh = rn._rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix(y))[0]

    sources, groups = {}, {}
    for name, ids in _VI_SUPPORTS.items():
        vev = [qs[i] for i in ids]
        B = sp.Matrix([list(q) for q in vev])
        assert B.rank() == len(vev)
        w, free = B.T.gauss_jordan_solve(-L.T)
        assert free.shape[0] == 0 and min(w) > 0  # FI and Cartan D-terms cancel
        assert all(p == q or tuple(x - y for x, y in zip(p, q, strict=True)) not in roots
                   for p in vev for q in vev)
        sources[name] = _vi_sources(vev, qs, V, twist)
        unbroken = {r for r in roots if not any(sp.Matrix([r]) * gi * B.T)}
        comps = _components_of(unbroken)
        groups[name] = ([len(c) for c in comps], 22 - len(vev))
        if name == "39":
            mi = (B * gi * B.T).inv()
            P = defaultdict(int)
            for q in qs:
                P[tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * B.T) * mi * B)] += 1
            chiral = {q: n - P.get(tuple(-x for x in q), 0) for q, n in P.items()}
            chiral = {q: n for q, n in chiral.items() if n > 0}
            assert sum(chiral.values()) == 102  # 2 x 15 + 8 x 6 + 2 x (6bar, 2)
            # every choice of the Y = 0 index and of the colour triple (Weyl images)
            assert _georgi_glashow(chiral, comps[-1], ip) == {i: 10 for i in range(6)}
    assert all(not any(ok for _, ok in s) and min(d for d, _ in s) == 4
               for s in sources.values())
    assert {k: len(s) for k, s in sources.items()} == {
        "35": 3, "39": 6, "60": 6, "170": 2, "174": 4}
    assert groups == {
        "35": ([1, 1, 1, 1, 30], 7), "39": ([1, 1, 30], 6),
        "60": ([1, 1, 1, 1, 1, 1, 30], 8), "170": ([1, 1, 1, 1, 30], 7),
        "174": ([30, 30], 10),
    }
