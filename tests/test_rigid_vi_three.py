"""Three-family vacua of the rigid A8^3 class VI with colour inside SU(7)
(notes/rigid-vi-three-families.md).

opus-5.5-high, 2026-12-15. Exact arithmetic unless a test says otherwise.

1. Class VI has 520 family-type embeddings with n = 3; 256 pass the FI cone test, 48 of them with
   colour only in SU(7) (float LP). Colour 3 and 3bar give the same subgroup, so the 48 are 24
   subgroups SU(3)_C x SU(2)_L. In 14 of them SU(2)_L is a diagonal of doublet blocks only.
2. The vevs of a vacuum that keeps H = SU(3)_C x SU(2)_L are H-invariant vectors. The stabiliser of
   a generic H-invariant point bounds the unbroken group from below. It is exactly H for B1-type
   embeddings (weak = diag(root SU(2) of SU(7), root SU(2) of an SU(6), an SU(2) factor)) and for
   A5/B6-type ones, but it keeps two extra SU(2) for A1 (no SM vacuum is possible there).
3. A5- and B6-type embeddings have no FI-cancelling support of H-invariant vectors without
   off-diagonal D-terms (float MILP); B1 has such supports.
4. An exact D-flat, FI-cancelling B1 vacuum: 16 H-invariant vevs, unbroken group
   SU(4) x SU(2) x SU(2) (dim 21, rank 5): colour in SU(4), SU(2)_L the diagonal of the two SU(2).
   Net content 3 x [Q + u^c + d^c + L + e^c + nu^c] under (colour, T3, X ~ B - L), with
   X(u^c) = X(d^c): there is no hypercharge. Two cubic F-term sources pass astra's block rule.
"""

import functools
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_family_number as tf  # noqa: E402

_A = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)

# Weak SU(2)_L as doublet blocks (factor, i): the root e_i - e_{i+1} of that factor (factors in
# the order SU(7), SU(6)_1, SU(6)_2, SU(2)_a, SU(2)_b, SU(2)_c; indices along the Dynkin chain).
# Colour is always the SU(3) on indices 0, 1, 2 of SU(7).
_WEAK = {
    "A1": ((2, 0), (4, 0), (5, 0)),
    "A3": ((2, 0), (2, 2), (2, 4)),
    "A5": ((1, 0), (2, 0), (2, 2)),
    "B1": ((0, 3), (2, 0), (5, 0)),
    "B6": ((0, 3), (1, 0), (2, 0), (2, 2), (4, 0), (5, 0)),
}

# The B1 vacuum: (|vev|^2 weight, component charges of one H-invariant vector, twist).
_VACUUM = (
    (116, ("0 0 -1/3 0 0 0 0 0 0 0 1 0 0 0 0 -10/3 1 34 -92/3 0 18 0",), 4),
    (116, ("0 0 2/3 0 1 0 0 0 0 0 -1 0 0 0 0 -16/3 2 50 -134/3 0 34 0",), 4),
    (96, ("0 0 1/6 0 1/2 0 0 0 0 0 0 0 0 0 0 11/3 -1/2 -19 46/3 -1 -11/2 0",), 1),
    (96, ("0 0 1/2 0 1/2 0 0 0 0 0 0 0 0 0 0 3 -1/2 -23 19 0 -19/2 0",), 3),
    (104, ("0 0 1/2 0 -1/2 0 0 0 1 -1 -1 0 0 0 0 0 -1/2 -10 10 0 -17/2 0",), 3),
    (40, ("0 0 -5/6 0 -1/2 0 0 0 -1 1 1 0 0 0 0 -10/3 1/2 22 -56/3 0 19/2 0",), 1),
    (128, ("0 0 1/6 -1 1/2 0 0 1 -1 0 -1 0 0 0 0 5/3 -1/2 -14 37/3 0 -17/2 0",
           "0 0 7/6 1 -1/2 0 1 -1 0 0 -1 0 0 0 0 5/3 -1/2 -18 49/3 0 -19/2 0"), 1),
    (64, ("0 0 -2/3 0 1 0 -1 0 0 1 0 0 0 0 0 -2/3 0 6 -16/3 0 1 0",), 2),
    (48, ("1 -1 1/6 0 -1/2 0 0 0 0 0 0 0 0 0 -1 5/3 -1/2 -12 34/3 0 -17/2 0",), 1),
    (48, ("-1 0 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 -2 1/2 17 -15 0 25/2 0",), 3),
    (96, ("-1 1 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 2 -1/2 -17 15 0 -25/2 1",), 3),
    (48, ("1 -1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 2 -1/2 -17 15 1 -25/2 -1",), 3),
    (48, ("1 0 -1/2 0 -1/2 0 0 0 0 0 1 0 0 0 0 -2 1/2 13 -11 1 17/2 -1",), 3),
    (48, ("0 0 -3/2 0 -1/2 0 0 0 0 0 1 0 1 -1 1 1 -1/2 -13 12 0 -17/2 0",), 3),
    (48, ("0 0 -1/2 0 1/2 0 0 0 0 0 -1 0 0 1 0 1 -1/2 -13 12 0 -17/2 0",), 3),
    (48, ("0 0 1/2 0 -1/2 0 0 0 0 0 1 0 -1 0 0 0 1/2 13 -12 0 17/2 0",), 3),
)


# ------------------------------------------------------------------ exact linear algebra
def _rref(rows, ncols):
    M = [list(r) for r in rows]
    piv, r = [], 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r], strict=True)]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def _nullspace(rows, n):
    R, piv = _rref(rows, n)
    out = []
    for f in (c for c in range(n) if c not in piv):
        v = [F(0)] * n
        v[f] = F(1)
        for i, p in enumerate(piv):
            v[p] = -R[i][f]
        out.append(v)
    return out


def _v(s):
    return tuple(F(x) for x in s.split())


def _neg(x):
    return tuple(-a for a in x)


def _add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


# ------------------------------------------------------------------ model data
@functools.lru_cache(maxsize=1)
def _data():
    """States {q: (twist, H-momentum)}, inverse Gram, L = sum of charges, chains."""
    from strings4d.z6ii_flat import left_handed_with_r

    lh = left_handed_with_r({k: tf._sector(_A, k) for k in (1, 2, 3)})
    states = {}
    for (q, t, r), n in lh.items():
        key = tuple(F(int(x.p), int(x.q)) for x in q)
        assert n == 1 and key not in states
        states[key] = (int(t), tuple(F(int(x.p), int(x.q)) for x in r))
    _, gi, _ = tf._model()
    L = tuple(sum(q[i] for q in states) for i in range(22))
    return states, gi, L, tf._chains()


@functools.cache
def _qg(q):
    gi = _data()[1]
    return tuple(sum(q[i] * gi[i][j] for i in range(22) if q[i]) for j in range(22))


def _ip(x, y):
    a = _qg(tuple(x))
    return sum(a[j] * y[j] for j in range(22) if y[j])


@functools.lru_cache(maxsize=1)
def _root_index():
    out = {}
    for f, ch in enumerate(_data()[3]):
        n = len(ch) + 1
        for i in range(n):
            for j in range(i + 1, n):
                r = tuple(sum(ch[k][x] for k in range(i, j)) for x in range(22))
                out[r] = (f, i, j)
                out[_neg(r)] = (f, j, i)
    return out


@functools.lru_cache(maxsize=1)
def _root_of():
    return {v: k for k, v in _root_index().items()}


def _occupation(part):
    for n1 in (0, 1):
        n = [n1]
        for x in part:
            n.append(n[-1] - x)
        if all(x in (0, 1) for x in n):
            return n
    raise ValueError(part)


@functools.cache
def _occ(q):
    return tuple(tuple(_occupation(tuple(int(_ip(q, a)) for a in ch))) for ch in _data()[3])


def _E(root, vec):
    """E_root on {q: c}: fermionic Fock signs on the minuscule factors (as the class-VII test)."""
    states = _data()[0]
    f, i, j = _root_index()[root]
    out = Counter()
    for q, c in vec.items():
        q2 = _add(q, root)
        if q2 not in states or states[q2] != states[q]:
            continue
        n = _occ(q)[f]
        assert n[j] == 1 and n[i] == 0
        out[q2] += c * (-1) ** sum(n[min(i, j) + 1:max(i, j)])
    return {q: c for q, c in out.items() if c}


@functools.lru_cache(maxsize=1)
def _multiplets():
    states = _data()[0]
    par = {q: q for q in states}

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    for q in states:
        for r in _root_index():
            q2 = _add(q, r)
            if q2 in states and states[q2] == states[q]:
                par[find(q)] = find(q2)
    groups = defaultdict(list)
    for q in states:
        groups[find(q)].append(q)
    return sorted((sorted(v) for v in groups.values()), key=lambda v: (len(v), v))


class _Embedding:
    """H = SU(3)_C x SU(2)_L: colour on indices 0-2 of SU(7), SU(2)_L the diagonal of doublet
    blocks. t' = the Cartan of the commutant of H (zero on the colour and block roots)."""

    def __init__(self, weak):
        ro = _root_of()
        self.col = [ro[(0, 0, 1)], ro[(0, 1, 2)]]
        self.wk = [ro[(f, i, i + 1)] for f, i in weak]
        self.t = _nullspace([list(_qg(r)) for r in self.col + self.wk], 22)
        self.L = self.tc(_data()[2])

    def tc(self, q):
        g = _qg(tuple(q))
        return tuple(sum(g[j] * h[j] for j in range(22) if h[j]) for h in self.t)

    def invariants(self, qs):
        ops = [[r] for c in self.col for r in (c, _neg(c))] + [self.wk, [_neg(r) for r in self.wk]]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r in op:
                    for q2, c in _E(r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += c
        return _nullspace(list(rows.values()), len(qs))

    @functools.cached_property
    def eff(self):
        """Effective fields (multiplet, t'-weight mu, H-invariant vector)."""
        out = []
        for k, m in enumerate(_multiplets()):
            by = defaultdict(list)
            for q in m:
                if _ip(q, self.col[0]) == 0 and _ip(q, self.col[1]) == 0:
                    by[self.tc(q)].append(q)
            for mu, qs in by.items():
                for v in self.invariants(qs):
                    out.append((k, mu, {q: c for q, c in zip(qs, v, strict=True) if c}))
        return out

    def conflicts(self):
        """a, b conflict iff they share a multiplet and <v_a|E_r|v_b> != 0 for some root r (only
        roots whose t'-projection is mu_a - mu_b can contribute)."""
        by = defaultdict(list)
        for r in _root_index():
            by[self.tc(r)].append(r)
        out = []
        for a, b in itertools.combinations(range(len(self.eff)), 2):
            (ka, ma, va), (kb, mb, vb) = self.eff[a], self.eff[b]
            d = tuple(x - y for x, y in zip(ma, mb, strict=True))
            if ka != kb or not any(d):
                continue
            if any(_overlap(va, _E(r, vb)) for r in by.get(d, ())) or any(
                    _overlap(vb, _E(r, va)) for r in by.get(_neg(d), ())):
                out.append((a, b))
        return out


def _overlap(u, v):
    return any(v.get(q, 0) * c for q, c in u.items())


def _stabiliser(vecs, emb):
    """(dimension, rank, root-component sizes, H-character peel) of the complex stabiliser of
    sum(vecs) in g (roots, Cartan of the chains, the three U(1)s). The torus is the one killing
    every component; the test asserts that it is maximal (rank + roots = dimension)."""
    states, _, _, chains = _data()
    roots = list(_root_index())
    gens = [("E", r) for r in roots] + [("H", a) for ch in chains for a in ch]
    gens += [("H", tuple(u)) for u in _nullspace([list(_qg(a)) for ch in chains for a in ch], 22)]
    assert len(gens) == 130
    rows = {}
    for g, (kind, x) in enumerate(gens):
        for v in vecs:
            out = _E(x, v) if kind == "E" else {q: c * _ip(q, x) for q, c in v.items() if _ip(q, x)}
            for q, c in out.items():
                rows.setdefault(q, [F(0)] * len(gens))[g] += c
    dim = len(_nullspace(list(rows.values()), len(gens)))
    torus = _nullspace([list(_qg(q)) for v in vecs for q in v], 22)

    def wt(r):
        g = _qg(r)
        return tuple(sum(g[j] * h[j] for j in range(22) if h[j]) for h in torus)

    by = defaultdict(list)
    for r in roots:
        by[wt(r)].append(r)
    zero = (F(0),) * len(torus)
    kept = {}
    for lam, cols in by.items():
        if lam == zero:
            continue
        eq = {}
        for a, r in enumerate(cols):
            for v in vecs:
                for q, c in _E(r, v).items():
                    eq.setdefault(q, [F(0)] * len(cols))[a] += c
        k = len(_nullspace(list(eq.values()), len(cols))) if eq else len(cols)
        if k:
            kept[lam] = (k, cols[0])
    assert len(torus) + sum(k for k, _ in kept.values()) == dim
    parent = {x: x for x in kept}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for a in kept:
        for b in kept:
            s = _add(a, b)
            if s in kept or s == zero:
                parent[find(a)] = find(b)
    comps = sorted(Counter(find(x) for x in kept).values(), reverse=True)
    char = Counter({(0, 0, 0): len(torus)})
    for k, r in kept.values():
        t3 = sum(_ip(r, w) for w in emb.wk)
        char[(int(_ip(r, emb.col[0])), int(_ip(r, emb.col[1])), int(t3))] += k
    return dim, len(torus), comps, dict(tf._peel(char)), torus, kept, find


# ------------------------------------------------------------------ tests
def test_class_vi_three_family_embeddings_with_colour_in_su7():
    """Float LP (scipy HiGHS), status `numerical` for the infeasible cases: the FI cone test of
    notes/rigid-three-families.md section 1 on the 520 family-type n = 3 embeddings of class VI.
    256 pass, 48 of them with colour only in SU(7). Each of the 48 has its partner with 3 <-> 3bar
    in SU(7), the same subgroup, so they are 24 subgroups; 14 of them have a weak SU(2) made of
    doublet blocks only, 10 contain a spin-1 block."""
    import numpy as np
    from scipy.optimize import linprog

    states, _, L, _ = _data()
    assert len(states) == 436
    net = tf._net_irreps(tf._fields(_A))
    b = -np.array([float(x) for x in L])
    stats, kept = Counter(), []
    for emb in tf._embeddings(net):
        n, ok = tf._family_number(net, emb)
        if not (ok and abs(n) == 3):
            continue
        W = [[w for c, k in rep for w in tf._irrep_weights(c, k)] for rep in emb]
        neutral = [q for q in states if all(
            sum(W[f][i][j] for f, o in enumerate(_occ(q)) for i, x in enumerate(o) if x) == 0
            for j in range(3))]
        A = np.array([[float(x) for x in q] for q in neutral]).T
        res = linprog(np.zeros(len(neutral)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(neutral),
                      method="highs")
        colour = tuple(f for f, rep in enumerate(emb) if any(c != (0, 0) for c, _ in rep))
        stats[colour, res.status == 0] += 1
        if colour == (0,) and res.status == 0:
            kept.append(emb)
    assert sum(stats.values()) == 520 and sum(v for (_, ok), v in stats.items() if ok) == 256
    assert stats[(0,), True] == 48 and stats[(0,), False] == 68

    def bar(emb):
        sw = {(1, 0): (0, 1), (0, 1): (1, 0), (0, 0): (0, 0)}
        return tuple(tuple(sorted((sw[c], k) for c, k in rep)) for rep in emb)

    canon = {tuple(tuple(sorted(rep)) for rep in emb) for emb in kept}
    assert all(bar(e) in canon for e in canon)
    subgroups = {min(e, bar(e)) for e in canon}
    assert len(subgroups) == 24
    spin1 = [e for e in subgroups if any(k == 3 for rep in e for _, k in rep)]
    assert len(spin1) == 10


def test_generic_invariant_point_bounds_the_unbroken_group():
    """Exact. Any vacuum that keeps H has its vevs in the H-invariant subspace, so its unbroken
    group contains the stabiliser of a generic H-invariant point (stabiliser dimension is upper
    semicontinuous). Generic = all effective fields with independent rational coefficients.
    B1, A5 and B6: exactly SU(3) x SU(2) (dim 11, no centraliser), so they are not excluded.
    A1: two extra SU(2) survive in every vacuum (SM-charged gauge bosons); A3: an SU(6) survives."""
    expect = {"A1": (14, [6, 2, 2]), "A3": (43, [30, 6]), "A5": (11, [6, 2]),
              "B1": (11, [6, 2]), "B6": (11, [6, 2])}
    for name, (dim, comps) in expect.items():
        emb = _Embedding(_WEAK[name])
        vecs = [{q: c * F(2 * a + 1, 3 * a + 7) for q, c in v.items()}
                for a, (_, _, v) in enumerate(emb.eff)]
        d, _, cs, peel, *_ = _stabiliser(vecs, emb)
        assert (d, cs) == (dim, comps), name
        if dim == 11:
            assert peel == {(1, 1, 0): 1, (0, 0, 2): 1}  # adjoint of SU(3) x SU(2), nothing else


def test_conflict_free_fi_supports():
    """Float MILP (scipy HiGHS), status `numerical`. Choose effective fields with w >= 0, no two
    with an off-diagonal D-term (a conflict), and sum w mu = -L on t'. A5 and B6 have no such
    support: their FI cone needs non-abelian multi-component vevs. (B1 has such supports, e.g. the
    exact vacuum of the next test.)"""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    sizes = {}
    for name in ("A5", "B6"):
        emb = _Embedding(_WEAK[name])
        n = len(emb.eff)
        A = np.array([[float(x) for x in mu] for _, mu, _ in emb.eff]).T
        b = -np.array([float(x) for x in emb.L])
        cons = [LinearConstraint(np.hstack([A, np.zeros_like(A)]), b, b),
                LinearConstraint(np.hstack([np.eye(n), -1e4 * np.eye(n)]), -np.inf, 0)]
        pairs = emb.conflicts()
        P = np.zeros((len(pairs), 2 * n))
        for i, (a, c) in enumerate(pairs):
            P[i, n + a] = P[i, n + c] = 1
        cons.append(LinearConstraint(P, -np.inf, 1))
        res = milp(np.r_[np.zeros(n), np.ones(n)], constraints=cons,
                   integrality=np.r_[np.zeros(n), np.ones(n)],
                   bounds=Bounds(np.zeros(2 * n), np.r_[np.full(n, np.inf), np.ones(n)]))
        sizes[name] = None if res.status != 0 else round(res.fun)
    assert sizes == {"A5": None, "B6": None}


def test_a_d_flat_b1_vacuum_keeps_su4_x_su2_x_su2_and_has_no_hypercharge():
    """The 16 vevs are H-invariant vectors of the B1 embedding (each the unique one on its weight
    space). D-flatness, exactly: <v_a|E_r|v_b> = 0 for every root and every pair, and
    sum_f w_f sum_q |c_q|^2 q / |v_f|^2 = -L. Unbroken group (complex stabiliser of sum v_f; the
    16 t'-weights are independent, so the complexified torus moves the D-flat point there):
    dim 21, rank 5, root systems of 12, 2, 2 roots = SU(4) x SU(2) x SU(2); colour sits in SU(4)
    and SU(2)_L is the diagonal of the two SU(2). The only Cartan element that kills the vevs and
    commutes with SU(3)_C x SU(2)_L is X, proportional to B - L of SU(4). Under (colour, 2T3, X)
    the net chiral content is exactly 3 x [Q + u^c + d^c + L + e^c + nu^c] with X in the ratios
    of B - L, so X(u^c) = X(d^c): Y = t X cannot give -2/3 and 1/3, and this vacuum has no
    hypercharge. It is also not F-flat: two
    cubic sources S phi phi pass gauge invariance, Z6, H-momentum (1, 1, 1) and astra's
    factor_allowed."""
    import test_rigid_block_rules as br
    from strings4d.class_v_sources import factor_allowed

    states, _, L, _ = _data()
    emb = _Embedding(_WEAK["B1"])
    vevs = []
    for w, charges, t in _VACUUM:
        qs = [_v(c) for c in charges]
        assert all(states[q][0] == t for q in qs)
        (v,) = emb.invariants(qs)
        vevs.append((F(w), dict(zip(qs, v, strict=True))))
    roots = list(_root_index())
    for (_, va), (_, vb) in itertools.product(vevs, repeat=2):
        assert not any(_overlap(va, _E(r, vb)) for r in roots)
    cartan = [F(0)] * 22
    for w, v in vevs:
        norm = sum(c * c for c in v.values())
        for q, c in v.items():
            cartan = [x + w * c * c * y / norm for x, y in zip(cartan, q, strict=True)]
    assert tuple(cartan) == _neg(L)
    mus = [emb.tc(next(iter(v))) for _, v in vevs]
    assert len(_rref(mus, len(emb.t))[1]) == 16  # independent t'-weights
    dim, rank, comps, peel, torus, *_ = _stabiliser([v for _, v in vevs], emb)
    assert (dim, rank, comps) == (21, 5, [12, 2, 2])
    # 15 of SU(4) -> 8 + 3 + 3bar + 1, two SU(2) adjoints -> two triplets of the diagonal SU(2)_L
    assert peel == {(1, 1, 0): 1, (1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 2): 2, (0, 0, 0): 1}
    (c,) = _nullspace([[_ip(r, h) for h in torus] for r in emb.col + emb.wk], len(torus))
    X = [sum(a * h[j] for a, h in zip(c, torus, strict=True)) for j in range(22)]
    net = Counter()
    for q in states:
        for s in (1, -1):
            net[(s * _ip(q, emb.col[0]), s * _ip(q, emb.col[1]),
                 s * sum(_ip(q, w) for w in emb.wk), s * _ip(q, X))] += s
    net = {k: n for k, n in net.items() if n}
    dominant = {k: n for k, n in net.items() if min(k[:3]) >= 0 and any(k[:3])}
    xq = next(k[3] for k in dominant if k[:3] == (1, 0, 1))
    scaled = {(*k[:3], k[3] / xq): n for k, n in dominant.items()}
    assert scaled == {(1, 0, 1, 1): -3, (0, 1, 1, -1): 3,     # quark doublets, one X value
                      (1, 0, 0, 1): 6, (0, 1, 0, -1): -6,     # u^c and d^c, the same X value
                      (0, 0, 1, 3): 3, (0, 0, 1, -3): -3}     # lepton doublets: X(L) = -3 X(Q)
    singlets = {k[3] / xq: n for k, n in net.items() if not any(k[:3])}
    assert singlets == {3: -6, -3: 6}                         # e^c and nu^c: X = 3 X(Q)
    # F-term sources: S = -(q_4 + q_5) and S' = -(q_4 + q_7) (vev positions in _VACUUM)
    verts = {}
    for (ch, _, _), vs in br._vertices(_A).items():
        verts[tuple(F(int(x.p), int(x.q)) for x in ch)] = vs[0]
    q = [next(iter(v)) for _, v in vevs]
    for i, j in ((4, 5), (4, 7)):
        s = tuple(-x - y for x, y in zip(q[i], q[j], strict=True))
        assert s in states
        assert emb.tc(s) == tuple(-x - y for x, y in zip(mus[i], mus[j], strict=True))
        (ts, rs), (ti, ri), (tj, rj) = states[s], states[q[i]], states[q[j]]
        assert (ts + ti + tj) % 6 == 0
        assert tuple(a + b + c for a, b, c in zip(rs, ri, rj, strict=True)) == (1, 1, 1)
        assert factor_allowed([verts[s], verts[q[i]], verts[q[j]]])
