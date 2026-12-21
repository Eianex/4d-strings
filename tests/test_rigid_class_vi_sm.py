"""Class VI SU(6) x SU(2)^k vacua: light spectrum, hypercharge and the road to the Standard Model.

opus-5.5-high, 2026-12-15; notes/d4-rigidity.md section 7.7. The four F-safe class VI vacua of 7.6
("35", "39", "60", "170", astra's block rule R033) leave SU(6) x SU(2)^k with no U(1), and their
net chiral content is two families 2 x (15bar + 6 + 6). With no U(1) the hypercharge must lie in
the Cartan algebra of SU(6) x SU(2)^k. Results (exact arithmetic unless stated):
- light spectrum of "39" (super-Higgs effect included);
- hypercharge: on a grid of sixths, the only Y that turns the net chiral content into exactly two
  Standard-Model families, for SU(3) x SU(2)_L regular in SU(6) x SU(2)^k (or SU(2)_L diagonal in
  SU(2)_W x SU(2)_j), is Georgi-Glashow (plus, in "60", T3 terms that do not act on chiral matter,
  and two Pati-Salam-like families of solutions);
- obstruction of R030 type: with Y = Y_GG + sum gamma_j T3_j every light SM singlet with Y = 0 is an
  SU(5) singlet, so D-flat vevs that keep the Standard Model leave SU(5) unbroken;
- obstruction of R038 type in "60": the Pati-Salam-like hypercharges stop at SU(4)_C x SU(2)_L,
  because the nu^c-like lepton directions carry one sign of a Cartan generator with no FI term.

Weights of SU(6) are written in the basis e_0 ... e_5 (traceless), from a chain of simple roots;
colour = indices 0, 1, 2, weak = 3, 4, the remaining index = 5. The Weyl group of SU(6) permutes
complete multiplets, so fixing the indices loses nothing.
"""

import functools
import itertools
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))


def _neg(x):
    return tuple(-a for a in x)


def _add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def _sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def _fr(x):
    return Fr(int(x.p), int(x.q))


@functools.cache
def _model():
    """Class VI fields as Fractions: (charges sorted, {charge: (twist, H)}, Gram inverse, roots,
    {charge: astra's vertex}). The fields are astra's phase-frame vertices, whose (charge, twist,
    H) labels match `_rigid_fields` one to one (7.6); this is `test_rigid_block_rules._vertices`
    and `test_rigid_non_chiral._root_charges` with a single `invariant_basis` call."""
    import sympy as sp

    import test_rigid_block_rules as br
    import test_rigid_non_chiral as rn
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = rn._rigid_model()
    b1, g1 = invariant_basis(sh, 1)
    left = b1[:, :24]
    phases = PhaseVertices(sh, sp.Matrix([br.A_CLASS_VI]) * left / 6)
    fields, verts = {}, {}
    for k in range(1, 6):
        for v in phases.matter_vertices(k):
            q = tuple(map(_fr, sp.Matrix([v.left]) * sh.form[:24, :24] * left.T))
            assert q not in fields  # one field per charge
            fields[q], verts[q] = (k, tuple(map(_fr, v.scalar_h))), v
    assert len(fields) == 436
    g = g1.inv()
    gi = [[_fr(g[i, j]) for j in range(22)] for i in range(22)]
    e = sp.eye(27)
    proj = left * ORTHO
    pos = [tuple(map(_fr, proj * (e.row(i) - e.row(j)).T))
           for i, j in roots_orthogonal(m.ku, m.kw)]
    return sorted(fields), fields, gi, set(pos) | {_neg(r) for r in pos}, verts


def _ip(x, y):
    gi = _model()[2]
    return sum(x[i] * gi[i][j] * y[j] for i in range(22) if x[i] for j in range(22)
               if y[j] and gi[i][j])


@functools.cache
def _vacuum(name):
    """The vacuum `name` of 7.6: vevs, unbroken roots, SU(6) simple-root chain, SU(2) roots and
    the weight map q -> (e-components of the SU(6) weight, T3 of each extra SU(2))."""
    import test_rigid_block_rules as br

    qs, _, _, roots, _ = _model()
    vev = [qs[i] for i in br._VI_SUPPORTS[name]]
    ub = frozenset(r for r in roots if all(_ip(r, v) == 0 for v in vev))
    comps = _factors(ub)
    s6 = next(c for c in comps if len(c) == 30)
    g = tuple(Fr(7**i % 101 + i) for i in range(22))

    def positive(r):
        return sum(a * b for a, b in zip(r, g, strict=True)) > 0

    su2 = sorted(next(r for r in c if positive(r)) for c in comps if len(c) == 2)
    posr = [r for r in s6 if positive(r)]
    simple = [r for r in posr if not any(_sub(r, x) in set(posr) for x in posr)]
    chain = [next(x for x in simple if sum(_ip(x, y) != 0 for y in simple if y != x) == 1)]
    while len(chain) < 5:
        chain.append(next(y for y in simple if y not in chain and _ip(chain[-1], y) != 0))

    def weight(q, chain=chain):
        a = [_ip(q, x) for x in chain]  # all roots have norm 2
        tot = sum((i + 1) * a[i] for i in range(5)) / 6
        return (tuple(sum(a[i:]) - tot for i in range(6)),
                tuple(_ip(q, x) / 2 for x in su2))

    net = _net(vev, weight)
    if any(Fr(2, 3) in e for e, _ in net):
        chain = chain[::-1]  # orient: the net two-index tensors are 15bar (entries -2/3)
    return dict(vev=vev, ub=ub, comps=comps, s6=s6, su2=su2,
                weight=functools.partial(weight, chain=chain))


def _factors(ub):
    """Simple factors of the unbroken roots (each SU(2) as its pair of roots)."""
    parent = {r: r for r in ub}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for r in ub:
        parent[find(r)] = find(_neg(r))
        for s in ub:
            if _add(r, s) in ub:
                parent[find(r)] = find(s)
    out = defaultdict(list)
    for r in ub:
        out[find(r)].append(r)
    return sorted((sorted(c) for c in out.values()), key=len)


def _net(vev, weight):
    """Net chiral content: {(e, t): multiplicity > 0} over the non-vev fields."""
    qs = _model()[0]
    n = Counter(weight(q) for q in qs if q not in vev)
    out = {k: m - n.get((_neg(k[0]), _neg(k[1])), 0) for k, m in n.items()}
    return {k: m for k, m in out.items() if m > 0}


def _rep(e):
    """SU(6) representation of a highest weight given by its sorted e-components."""
    tops = sorted(e, reverse=True)
    hi = Counter(tops)
    if not any(e):
        return "1"
    if hi[Fr(5, 6)] == 1:
        return "6"
    if hi[Fr(-5, 6)] == 1:
        return "6b"
    if hi[Fr(2, 3)] == 2:
        return "15"
    if hi[Fr(-2, 3)] == 2:
        return "15b"
    if hi[Fr(1, 2)] == 3:
        return "20"
    return str(tops)


def _multiplets(name):
    """Multiplets of SU(6) x SU(2)^k among the non-vev fields (orbits of the unbroken roots in
    the full charge lattice, where every weight is simple), and the eaten multiplets (orbits of
    the broken roots alpha with T_alpha <vev> != 0)."""
    V = _vacuum(name)
    qs, _, _, roots, _ = _model()
    vev, ub = V["vev"], V["ub"]

    def orbits(pool):
        seen, out = set(), []
        for q in sorted(pool):
            if q in seen:
                continue
            o, todo = {q}, [q]
            while todo:
                x = todo.pop()
                for r in ub:
                    y = _add(x, r)
                    if y in pool and y not in o:
                        o.add(y)
                        todo.append(y)
            seen |= o
            out.append(o)
        return out

    def label(o):
        ws = [V["weight"](x) for x in o]
        six = len({w[0] for w in ws})
        su6 = _rep(max((w[0] for w in ws), key=lambda e: sorted(e, reverse=True)))
        assert six == {"1": 1, "6": 6, "6b": 6, "15": 15, "15b": 15, "20": 20}[su6]
        return su6, len(o) // six

    fields = set(qs) - set(vev)
    mults = Counter(label(o) for o in orbits(fields))
    broken = set(roots) - ub
    eaten = Counter(label(o) for o in orbits(broken)
                    if any(_add(v, min(o)) in fields for v in vev))
    return mults, eaten


def test_light_spectrum_of_vacuum_39():
    """Vacuum "39": SU(6) x SU(2). Multiplets (SU(6) rep, SU(2) dimension) of the 420 non-vev
    fields, and those eaten by the 108 - 32 = 76 broken roots (64 singlets, one 6, one 6bar; the
    16 broken Cartan directions eat the 16 vev fields). Light: 16 x 6 + 8 x 6bar + 2 x (6bar, 2)
    + 3 x 15bar + 15 + 20 + 8 x (1, 2) + 80 singlets. Net: 2 x 15bar + 8 x 6 + 2 x (6bar, 2)."""
    mults, eaten = _multiplets("39")
    assert mults == {("1", 1): 144, ("1", 2): 8, ("6", 1): 17, ("6b", 1): 9, ("6b", 2): 2,
                     ("15b", 1): 3, ("15", 1): 1, ("20", 1): 1}
    assert eaten == {("1", 1): 64, ("6", 1): 1, ("6b", 1): 1}
    assert len(_model()[3]) - len(_vacuum("39")["ub"]) == 64 + 6 + 6  # every broken root eats


# Standard-Model content of two families: (colour weight, T3_L, Y) -> number of states.
def _sm_states(sign):
    out = Counter()
    for i in range(3):
        c = tuple(Fr(int(i == j)) - Fr(1, 3) for j in range(3))
        for t in (Fr(1, 2), Fr(-1, 2)):
            out[c, t, Fr(1, 6)] += 2
        out[_neg(c), Fr(0), Fr(-2, 3)] += 2
        out[_neg(c), Fr(0), Fr(1, 3)] += 2
    for t in (Fr(1, 2), Fr(-1, 2)):
        out[(Fr(0),) * 3, t, Fr(-1, 2)] += 2
    out[(Fr(0),) * 3, Fr(0), Fr(1)] += 2
    if sign < 0:
        out = Counter({(_neg(c), -t, -y): n for (c, t, y), n in out.items()})
    return dict(out)


def _colour(e):
    m = (e[0] + e[1] + e[2]) / 3
    return tuple(e[i] - m for i in range(3))


def _embeddings(k):
    """(name, T3_L(e, t), coordinates of the Cartan commutant of SU(3) x SU(2)_L). A: SU(2)_L on
    indices 3, 4 of SU(6); B_j: SU(2)_L is the extra SU(2)_j; C_j: SU(2)_L is the diagonal of the
    SU(2) on indices 3, 4 and SU(2)_j. Y = p . coordinates, with the index-5 entry set to 0 (Y is
    traceless on SU(6) weights, so this loses nothing)."""
    out = [("A", lambda e, t: (e[3] - e[4]) / 2,
            lambda e, t: [e[0] + e[1] + e[2], e[3] + e[4], *t])]
    for j in range(k):
        out.append((f"B{j}", lambda e, t, j=j: t[j],
                    lambda e, t, j=j: [e[0] + e[1] + e[2], e[3], e[4],
                                       *(x for i, x in enumerate(t) if i != j)]))
        out.append((f"C{j}", lambda e, t, j=j: (e[3] - e[4]) / 2 + t[j],
                    lambda e, t, j=j: [e[0] + e[1] + e[2], e[3] + e[4],
                                       *(x for i, x in enumerate(t) if i != j)]))
    return out


def _sm_content(states, p):
    """Net Standard-Model content of states [((colour, T3, coords), n)] for Y = p . coords."""
    cnt = Counter()
    for (c, t, x), n in states:
        cnt[c, t, sum(a * b for a, b in zip(x, p, strict=True))] += n
    net = Counter()
    for (c, t, y), n in cnt.items():
        net[c, t, y] += n
        net[_neg(c), -t, -y] -= n
    return {key: n for key, n in net.items()
            if n > 0 and (any(key[0]) or key[1] or key[2])}  # drop Y = 0 SM singlets


def _hypercharges(name, reach):
    """{embedding: [(sign, p)]}: every p on the grid (sixths, |p_i| <= reach / 6) that gives
    exactly two Standard-Model families (sign -1: their conjugates). Grid points are filtered by
    odd moments, which vector-like pairs do not change, then checked exactly."""
    V = _vacuum(name)
    net = _net(V["vev"], V["weight"])
    grid = np.arange(-reach, reach + 1) / 6
    out = {}
    for emb, t3, coords in _embeddings(len(V["su2"])):
        states = [((_colour(e), t3(e, t), tuple(coords(e, t))), n) for (e, t), n in net.items()]
        cm = np.array([[float(x) for x in s[0][2]] for s in states])
        w = np.array([n for _, n in states], float)
        tt = np.array([float(s[0][1]) for s in states])
        cc = np.array([float(s[0][0][0]) for s in states])

        def moments(y, tt, cc, w):
            fs = [y, y**3, y**5, y * tt, y**3 * tt, y * cc, y * cc**2, y * tt**2]
            return np.stack([(f * w).sum(-1) for f in fs], -1)

        pts = np.array(list(itertools.product(grid, repeat=cm.shape[1])))
        mom = np.concatenate([moments(pts[i:i + 40000] @ cm.T, tt, cc, w)
                              for i in range(0, len(pts), 40000)])
        hits = []
        for sign in (1, -1):
            tg = _sm_states(sign)
            ks = list(tg)
            tm = moments(np.array([[float(x[2]) for x in ks]]),
                         np.array([float(x[1]) for x in ks]),
                         np.array([float(x[0][0]) for x in ks]),
                         np.array([tg[x] for x in ks], float))[0]
            for i in np.where(np.abs(mom - tm).max(-1) < 1e-9)[0]:
                p = tuple(Fr(round(x * 6), 6) for x in pts[i])
                if _sm_content(states, p) == tg:
                    hits.append((sign, p))
        out[emb] = sorted(hits)
    return out


GG = (Fr(-1, 3), Fr(1, 2))  # Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2, 0) in embedding A


def test_the_hypercharge_is_georgi_glashow():
    """Vacua "39", "35", "170": on the grid of sixths with |p_i| <= 2, the only hypercharge that
    gives exactly two Standard-Model families (net, up to vector-like pairs) is the Georgi-Glashow
    Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2, 0) of an SU(5) inside SU(6), with no T3 of the extra
    SU(2)s. No solution has SU(2)_L outside SU(6) (B) or diagonal (C)."""
    for name, k in (("39", 1), ("35", 2), ("170", 2)):
        sols = _hypercharges(name, 12)
        assert {e: s for e, s in sols.items() if s} == {"A": [(-1, GG + (0,) * k)]}, name


def _sm_singlets(name, t3_zero):
    """Light non-vev fields whose weight is a singlet of SU(3)_C (indices 0, 1, 2) and of SU(2)_L
    (t3_zero), with their weights."""
    V = _vacuum(name)
    qs = _model()[0]
    out = []
    for q in qs:
        e, t = V["weight"](q)
        if q not in V["vev"] and e[0] == e[1] == e[2] and t3_zero(e, t) and (any(e) or any(t)):
            out.append((q, e, t))
    return out


def test_georgi_glashow_leaves_su5_unbroken():
    """R030-type obstruction, for all four vacua and every hypercharge of the form
    Y = Y_GG + sum_j gamma_j T3_j (the solutions found, including the T3 families of "60").
    The only SU(6) representations are 1, 6, 6bar, 15, 15bar, 20, and every 15, 15bar and 20 is a
    singlet of all the extra SU(2)s. An SM singlet weight of a 6 or 6bar sits on index 5, so it
    is an SU(5) singlet; the SM singlets of 15 (indices 3, 4) and 20 (0, 1, 2 or 3, 4, 5) have
    Y_GG = +-1 and T3 = 0, so Y != 0. Hence every vev that keeps SU(3) x SU(2) x U(1)_Y is a
    singlet of the SU(5) on indices 0-4: SU(5) cannot be broken, and level-1 SU(5) has no adjoint.
    SU(6) -> SU(5) itself is open: light 6 and 6bar fields with an index-5 weight and T3 = 0 exist
    on both sides (D-flat pairs)."""
    y = (Fr(-1, 3),) * 3 + (Fr(1, 2),) * 2 + (Fr(0),)
    for name in ("39", "35", "60", "170"):
        V = _vacuum(name)
        mults, _ = _multiplets(name)
        assert {r for r, _ in mults} <= {"1", "6", "6b", "15", "15b", "20"}
        assert all(d == 1 for r, d in mults if r in ("15", "15b", "20"))
        net = _net(V["vev"], V["weight"])
        assert sum(net.values()) == 102 and _sm_content(
            [((_colour(e), (e[3] - e[4]) / 2, (sum(a * b for a, b in zip(e, y, strict=True)),)),
              n) for (e, t), n in net.items()], (1,)) in (_sm_states(1), _sm_states(-1))
        sides = Counter()
        for _, e, t in _sm_singlets(name, lambda e, t: e[3] == e[4]):
            su5_singlet = len(set(e[:5])) == 1
            ygg = sum(a * b for a, b in zip(e, y, strict=True))
            assert su5_singlet or (not any(t) and abs(ygg) == 1)
            if su5_singlet and e[5] and not any(t):
                sides[e[5] > 0] += 1
        assert sides[True] and sides[False], name  # 6 and 6bar on index 5: SU(6) -> SU(5)
    # level-1 normalisation (roots of norm 2): |Y|^2 = 3/9 + 2/4 = 5/6, |T3_L|^2 = 1/2
    k_y = sum(x * x for x in y) / (2 * Fr(1, 2) ** 2)
    assert k_y == Fr(5, 3) and 1 / (1 + k_y) == Fr(3, 8)  # sin^2 theta_W at the string scale


def test_vacuum_60_pati_salam_hypercharges_stop_at_su4_x_su2():
    """R038-type obstruction in "60". Besides Georgi-Glashow, two families of hypercharges give two
    SM families: A with Y = diag(2/3, 2/3, 2/3, 1/2, 1/2, 0) - T3_0 - T3_2 (the Pati-Salam Y
    (B - L)/2 + T3_R with SU(2)_R inside SU(2)_0 x SU(2)_2), and B_1 (SU(2)_L = SU(2)_1, outside
    SU(6)) with Y = diag(1/6, 1/6, 1/6, -1/2, 0, 0) - T3_0 - T3_2 (signs of the T3s free).
    For both, H = -(T3_0 + T3_2) is >= 0 on every light SM singlet with Y = 0, and > 0 exactly
    on the nu^c-like lepton weights of 6bars (one sign only: no conjugate partner). H is a Cartan
    generator of the unbroken group, with no FI term, so D_H = 0 forces those vevs to zero. All
    the others are singlets of an SU(4)_C (colour + lepton index) and of SU(2)_L, which therefore
    stay unbroken. The grid of sixths (|p_i| <= 1) has no other solution."""
    V = _vacuum("60")
    sols = _hypercharges("60", 6)
    assert {e: len(s) for e, s in sols.items() if s} == {"A": 53, "B1": 12}
    assert all(sign == -1 for s in sols.values() for sign, _ in s)
    a_ps = [p for _, p in sols["A"] if p[:2] != GG]
    assert sorted(a_ps) == [(Fr(2, 3), Fr(1, 2), s0, 0, s2) for s0 in (-1, 1) for s2 in (-1, 1)]
    # the Georgi-Glashow family: Y_GG + gamma (+-T3_0 +- T3_1 +- T3_2), 6 x 8 + 1 grid points
    assert all(len({abs(x) for x in p[2:]}) == 1 for _, p in sols["A"] if p[:2] == GG)
    qs = _model()[0]
    L = tuple(sum(q[i] for q in qs) for i in range(22))
    assert all(_ip(L, r) == 0 for r in V["ub"])  # no FI term along the unbroken group
    cases = [
        ("A", (Fr(2, 3), Fr(1, 2), -1, 0, -1), lambda e, t: e[3] == e[4], (0, 1, 2, 5), (3, 4)),
        ("B1", (Fr(1, 6), Fr(-1, 2), 0, -1, -1), lambda e, t: t[1] == 0, (0, 1, 2, 3), None),
    ]
    for emb, p, weak, su4, pair in cases:
        coords = dict((n, c) for n, _, c in _embeddings(3))[emb]
        assert (-1, p) in sols[emb]
        seen = Counter()
        for _, e, t in _sm_singlets("60", weak):
            if sum(a * b for a, b in zip(coords(e, t), p, strict=True)):
                continue
            h = -(t[0] + t[2])
            assert h >= 0
            if h > 0:  # the nu^c-like weights: 6bar on the lepton index, one SU(2) doublet
                assert e == tuple(Fr(5, 6) if i == su4[3] else Fr(-1, 6) for i in range(6))
                seen["nu"] += 1
            else:
                assert len({e[i] for i in su4}) == 1  # SU(4)_C singlet
                if pair:
                    assert e[pair[0]] == e[pair[1]]
                seen["other"] += 1
        assert seen["nu"] == 2 and seen["other"] > 0, (emb, seen)


# Stage two in "39": a 6 and a 6bar with their weight on index 5 (positions in the sorted charges)
_SU5_PAIR = (119, 155)


def test_vacuum_39_reaches_su5_x_su2_f_safe_under_the_block_rule():
    """SU(6) -> SU(5) in "39", the furthest the R030-type obstruction allows. Add to the 16 vevs a
    6 (twist 1) and a 6bar (twist 3), both with their weight on index 5 and T3 = 0, neither eaten
    at stage one. No two of the 18 vev weights differ by a root. The rows have one relation, with
    mixed signs (no monomial of vevs alone), and the D-terms vanish on a one-parameter family
    (here |a|^2 = |b|^2 = 7). The charge test leaves seven sources psi * prod phi^n, of degrees
    4, 4, 4, 4, 6, 10, 12, and all of them fail astra's factor_allowed: F-safe to all orders under
    the block assumptions. Unbroken: SU(5) x SU(2) (22 roots, rank 5), with the Georgi-Glashow Y
    giving exactly two Standard-Model families, and SU(5) cannot break further (previous test).
    A scratch scan (not repeated here) finds it is the only F-safe one among the 128 (6, 6bar) pairs
    with T3 = 0 and no root differences."""
    import sympy as sp

    from strings4d.class_v_sources import factor_allowed

    qs, info, _, roots, verts = _model()
    V39 = _vacuum("39")
    vev, weight = V39["vev"], V39["weight"]
    a, b = (qs[i] for i in _SU5_PAIR)
    six = tuple(Fr(-1, 6) for _ in range(5)) + (Fr(5, 6),)
    assert weight(a) == (six, (0,)) and weight(b) == (_neg(six), (0,))
    assert (info[a][0], info[b][0]) == (1, 3)
    fields = set(qs) - set(vev)
    goldstones = set()
    for r in roots - V39["ub"]:
        hits = [_add(v, r) for v in vev if _add(v, r) in fields]
        if len(hits) == 1:
            goldstones |= set(hits)
    assert a not in goldstones and b not in goldstones
    V = vev + [a, b]
    assert all(p == q or _sub(p, q) not in roots for p in V for q in V)
    # exact linear algebra on the 16 independent old rows: q = c(q) . B + r(q)
    B = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in vev])
    P = B.T * (B * B.T).inv()
    P = [[Fr(str(P[i, j])) for j in range(16)] for i in range(22)]

    def split(q):
        c = [sum(q[i] * P[i][j] for i in range(22) if q[i]) for j in range(16)]
        return c, tuple(q[i] - sum(c[j] * vev[j][i] for j in range(16)) for i in range(22))

    (ca, ra), (cb, rb) = split(a), split(b)
    assert not any(_add(ra, rb))  # one relation: a + b = (c_a + c_b) . B
    k = [-(x + y) for x, y in zip(ca, cb, strict=True)]
    assert min(k) < 0 < max(k)  # mixed signs: no monomial of vevs alone, finitely many sources
    L = tuple(sum(q[i] for q in qs) for i in range(22))
    w = [-(x + 7 * y) for x, y in zip(split(L)[0], [p + q for p, q in zip(ca, cb, strict=True)],
                                    strict=True)]
    assert not any(split(L)[1]) and min(w) > 0  # D-flat: sum w q + 7 (a + b) = -L, w > 0
    piv = next(i for i in range(22) if ra[i])
    sources = []
    for q in qs:
        if q in V:
            continue
        cq, rq = split(q)
        d = -rq[piv] / ra[piv]  # -q = n_old . B + n_a a + n_b b forces n_a - n_b = d
        if any(-rq[i] != d * ra[i] for i in range(22)):
            continue
        for nb in itertools.count(max(0, math.ceil(-d))):  # n_old = n_old(0) + nb k
            na = nb + d
            n = [-(x + na * y + nb * z) for x, y, z in zip(cq, ca, cb, strict=True)]
            if min(n[i] for i in range(16) if k[i] < 0) < 0:
                break
            if na.denominator == 1 and all(x.denominator == 1 and x >= 0 for x in n):
                term = [q] + [p for x, p in zip(n, vev, strict=True) for _ in range(int(x))]
                term += [a] * int(na) + [b] * int(nb)
                if len(term) < 3 or sum(info[x][0] for x in term) % 6:
                    continue
                if len(term) == 3 and tuple(map(sum, zip(*(info[x][1] for x in term),
                                                         strict=True))) != (1, 1, 1):
                    continue
                sources.append((len(term), factor_allowed([verts[x] for x in term])))
    assert sorted(sources) == [(d, False) for d in (4, 4, 4, 4, 6, 10, 12)]
    ub = [r for r in roots if all(_ip(r, v) == 0 for v in V)]
    assert sorted(len(c) for c in _factors(set(ub))) == [2, 20]  # SU(2) x SU(5)
    assert 22 - sp.Matrix([[sp.Rational(str(x)) for x in q] for q in V]).rank() == 5
