"""Class VI vacua with U(1)s, SU(5) or two SU(6)s, and class VII, under astra's block rule.

opus-5.5-high (subagent), 2026-12-15; notes/d4-rigidity.md section 7.8. The seed scan of 7.7 found
25 new F-safe class VI vacua (block rule R033). Here, for the three new kinds:
  (a) SU(6) x SU(2) x U(1)^2, (b) SU(6) x SU(5) x SU(2), (c) SU(6) x SU(6) x SU(2),
we search EXACTLY (rational arithmetic, no grid) for every hypercharge Y in the Cartan commutant
of a regular SU(3) x SU(2)_L (central U(1)s included) that turns the net chiral content into
exactly n Standard-Model families for some n >= 1, and then ask whether Standard-Model-singlet,
Y = 0 light directions can break the unbroken group down to SU(3) x SU(2) x U(1)_Y.

The exact search. Every net chiral state (colour weight, T3_L, coordinates x in a basis of the
commutant) must, for a solution Y = p . x, either carry a Standard-Model value of Y for its type,
or be an SM singlet with Y = 0, or cancel against a state of the conjugate type (p . (x + x') = 0).
Each role is one linear equation for p. The search branches over roles, intersects the affine
subspaces exactly, prunes with the three linear anomaly conditions (Tr Y, Tr T3^2 Y, Tr_SU(3) Y)
and checks the net content exactly at every leaf. So the list of solutions is complete for the
embeddings named, not a grid scan.

The obstruction. A vev that keeps SU(3) x SU(2) x U(1)_Y sits in weights that pair to zero with the
SM roots and with Y. Every gauge root orthogonal to all such weights stays unbroken, whatever the
vevs ('all'). The Cartan D-terms of the unbroken group have no FI term (L lies in the span of the
stage-one vevs), so sum |phi_c|^2 pi(c) = 0 over the new vevs; a Farkas certificate h with
<h, c> >= 0 on every candidate and > 0 on some of them forces those to vanish ('D').
"""

import functools
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_class_vi_sm as vi  # noqa: E402

_neg, _add, _sub = vi._neg, vi._add, vi._sub

A_CLASS_VII = (2, 4, 2, 2, 4) + (0,) * 5 + (3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)

# F-safe class VI supports (positions in the sorted 436 charges), from the 7.7 seed scan
# (agents/opus-5.5-high/rigid/vi_seedscan.py; seeds 8-10).
U1_VACUA = {  # SU(6) x SU(2) x U(1)^2, seed 9
    "u1a": (11, 20, 36, 64, 69, 210, 257, 259, 286, 288, 291, 328, 429, 434),
    "u1b": (21, 32, 65, 81, 180, 187, 255, 290, 298, 308, 363, 386, 390, 430),
}
SU5_VACUA = {  # SU(6) x SU(5) x SU(2)
    "s5a": (64, 101, 158, 187, 195, 211, 252, 291, 301, 307, 327, 386),
}
SU6SQ_VACUA = {  # SU(6) x SU(6) x SU(2)
    "s6a": (2, 9, 10, 101, 158, 210, 328, 398, 409, 413, 432),
}


# ---------------------------------------------------------------- the model and its vacua
@functools.cache
def _model(a):
    """(sorted charges, {charge: (twist, H)}, Gram inverse, roots, {charge: vertex}) for the
    central shift a/6, built as in test_rigid_class_vi_sm._model; one field per charge."""
    import sympy as sp

    import test_rigid_non_chiral as rn
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = rn._rigid_model()
    b1, g1 = invariant_basis(sh, 1)
    left = b1[:, :24]
    phases = PhaseVertices(sh, sp.Matrix([a]) * left / 6)
    fields, verts = {}, {}
    for k in range(1, 6):
        for v in phases.matter_vertices(k):
            q = tuple(map(vi._fr, sp.Matrix([v.left]) * sh.form[:24, :24] * left.T))
            assert q not in fields  # one field per charge
            fields[q], verts[q] = (k, tuple(map(vi._fr, v.scalar_h))), v
    g = g1.inv()
    gi = [[vi._fr(g[i, j]) for j in range(22)] for i in range(22)]
    e = sp.eye(27)
    proj = left * ORTHO
    pos = [tuple(map(vi._fr, proj * (e.row(i) - e.row(j)).T))
           for i, j in roots_orthogonal(m.ku, m.kw)]
    return sorted(fields), fields, gi, set(pos) | {_neg(r) for r in pos}, verts


def _model_vi():
    return vi._model()


@functools.cache
def _gvec(x):
    gi = _model_vi()[2]
    return tuple(sum(x[i] * gi[i][j] for i in range(22) if x[i]) for j in range(22))


def _ip(x, y):
    return sum(a * b for a, b in zip(_gvec(tuple(x)), y, strict=True) if a and b)


def _nullspace(rows, n):
    """Rational basis of {y : r . y = 0 for every row r}."""
    piv, red = [], []
    for r in rows:
        r = list(r)
        for pc, pr in zip(piv, red, strict=True):
            if r[pc]:
                f = r[pc]
                r = [a - f * b for a, b in zip(r, pr, strict=True)]
        nz = next((i for i in range(n) if r[i]), None)
        if nz is None:
            continue
        r = [a / r[nz] for a in r]
        red = [[a - row[nz] * b for a, b in zip(row, r, strict=True)] for row in red]
        red.append(r)
        piv.append(nz)
    out = []
    for f in (i for i in range(n) if i not in piv):
        y = [Fr(0)] * n
        y[f] = Fr(1)
        for pc, pr in zip(piv, red, strict=True):
            y[pc] = -pr[f]
        out.append(tuple(y))
    return out


def _chain(comp):
    """Simple roots of an SU(n) factor, as a chain."""
    for s in itertools.count():
        g = tuple(Fr((7 + s) ** i % (101 + 2 * s) + i, 1 + s * i) for i in range(22))
        if all(sum(a * b for a, b in zip(r, g, strict=True)) for r in comp):
            break
    posr = [r for r in comp if sum(a * b for a, b in zip(r, g, strict=True)) > 0]
    if len(posr) == 1:
        return posr
    ps = set(posr)
    simple = [r for r in posr if not any(_sub(r, x) in ps for x in posr)]
    chain = [next(x for x in simple if sum(_ip(x, y) != 0 for y in simple if y != x) == 1)]
    while len(chain) < len(simple):
        chain.append(next(y for y in simple if y not in chain and _ip(chain[-1], y) != 0))
    return chain


@functools.cache
def _vac(sup):
    return _vac_of(_model_vi()[0], sup)


def _vac_of(qs, sup):
    roots = _model_vi()[3]  # the roots and the Gram matrix do not depend on the shift
    vev = [qs[i] for i in sup]
    ub = frozenset(r for r in roots if all(_ip(r, v) == 0 for v in vev))
    comps = vi._factors(ub)
    return dict(vev=vev, ub=ub, comps=comps, chains=[_chain(c) for c in comps],
                fields=[q for q in qs if q not in set(vev)], rank=22 - len(vev))


def _diag(V, f, y):
    """Diagonal entries (traceless) of the Cartan element y on the SU(n) factor f."""
    d = [Fr(0)]
    for r in V["chains"][f]:
        d.append(d[-1] - _ip(y, r))
    m = sum(d) / len(d)
    return tuple(x - m for x in d)


# ---------------------------------------------------------------- exact hypercharge search
_H = Fr(1, 2)
_TRI, _ATRI = {(1, 0), (-1, 1), (0, -1)}, {(0, 1), (1, -1), (-1, 0)}


def _targets(n):
    """n SM families, and their conjugates: {(Dynkin labels of colour, T3, Y): states}."""
    base = Counter()
    for c in _TRI:
        for t in (_H, -_H):
            base[c + (t, Fr(1, 6))] += n
    for c in _ATRI:
        base[c + (Fr(0), Fr(-2, 3))] += n
        base[c + (Fr(0), Fr(1, 3))] += n
    for t in (_H, -_H):
        base[(0, 0, t, -_H)] += n
    base[(0, 0, Fr(0), Fr(1))] += n
    return [dict(base), {(-a, -b, -t, -y): m for (a, b, t, y), m in base.items()}]


class _Aff:
    """Affine subspace {p : rows . p = rhs} in reduced row echelon form, exact."""

    def __init__(self, d):
        self.d, self.rows, self.piv = d, [], []

    def reduce(self, x):
        x, val = list(x), Fr(0)
        for (r, c), p in zip(self.rows, self.piv, strict=True):
            if x[p]:
                f = x[p]
                x = [a - f * b for a, b in zip(x, r, strict=True)]
                val += f * c
        return x, val

    def value(self, x):
        r, v = self.reduce(x)
        return None if any(r) else v

    def add(self, x, c):
        r, v = self.reduce(x)
        if not any(r):
            return v == c
        p = next(i for i in range(self.d) if r[i])
        cc = (c - v) / r[p]
        r = [a / r[p] for a in r]
        new = []
        for rr, c2 in self.rows:
            if rr[p]:
                g = rr[p]
                rr, c2 = [a - g * b for a, b in zip(rr, r, strict=True)], c2 - g * cc
            new.append((rr, c2))
        self.rows, self.piv = new + [(r, cc)], self.piv + [p]
        return True

    def copy(self):
        o = _Aff(self.d)
        o.rows, o.piv = list(self.rows), list(self.piv)
        return o

    def key(self):
        return tuple(sorted((tuple(r), c) for r, c in self.rows))

    def generic_point(self):
        p = [Fr(0)] * self.d
        for (_, c), pv in zip(self.rows, self.piv, strict=True):
            p[pv] = c
        for k, f in enumerate(_nullspace([r for r, _ in self.rows], self.d)):
            c = Fr(1000003 + 7919 * k, 997)
            p = [a + c * b for a, b in zip(p, f, strict=True)]
        return p


def _net_sm(states, p):
    cnt = Counter()
    for (tau, x), m in states:
        cnt[tau + (sum(a * b for a, b in zip(x, p, strict=True)),)] += m
    net = Counter()
    for k, m in cnt.items():
        net[k] += m
        net[tuple(-a for a in k)] -= m
    return {k: m for k, m in net.items() if m > 0 and any(k)}


def _hypercharges(V, col, lroots):
    """Every Y (as a 22-vector) in the commutant of SU(3) (simple roots col) x SU(2)_L (lroots;
    two roots = diagonal SU(2)) that gives exactly n SM families: [(n, sign, y)], one generic
    point of each solution subspace plus every special point the search meets."""
    gt = [_gvec(tuple(v)) for v in V["vev"] + list(col) + list(lroots)]
    basis = _nullspace(gt, 22)
    d = len(basis)
    raw = Counter()
    for q in V["fields"]:
        tau = (int(_ip(q, col[0])), int(_ip(q, col[1])), sum(_ip(q, r) for r in lroots) / 2)
        raw[tau, tuple(_ip(q, b) for b in basis)] += 1
    net = Counter()
    for (tau, x), m in raw.items():
        net[tau, x] += m
        net[(-tau[0], -tau[1], -tau[2]), _neg(x)] -= m
    states = [(k, m) for k, m in net.items() if m > 0 and (any(k[0]) or any(k[1]))]
    bytau = defaultdict(list)
    for i, ((tau, _), _) in enumerate(states):
        bytau[tau].append(i)
    out, found = [], set()
    for sign, tg in enumerate(_targets(1)):
        allowed = defaultdict(set)
        for a, b, t, y in tg:
            allowed[a, b, t].add(y)
        A0 = _Aff(d)
        for w in (lambda t: 1, lambda t: t[2] ** 2, lambda t: t[0] ** 2):  # linear anomalies
            vec = [sum(m * w(tau) * x[i] for (tau, x), m in states) for i in range(d)]
            assert A0.add(vec, Fr(0))

        def conj(tau):
            return (-tau[0], -tau[1], -tau[2])

        def options(i, allowed=allowed):
            (tau, x), _ = states[i]
            opts = [(x, y) for y in allowed.get(tau, ())]
            if tau == (0, 0, 0):
                opts.append((x, Fr(0)))
            opts += [(_add(x, states[j][0][1]), Fr(0)) for j in bytau.get(conj(tau), [])]
            return opts

        visited = set()

        def check(A, sign=sign, tg=tg):
            p = A.generic_point()
            nc = _net_sm(states, p)
            for n in range(1, 13):
                if nc == {k: n * m for k, m in tg.items()}:
                    y = tuple(sum(pk * b[i] for pk, b in zip(p, basis, strict=True))
                              for i in range(22))
                    if y not in found:
                        found.add(y)
                        out.append((n, 1 - 2 * sign, y))

        def rec(A, allowed=allowed, check=check, visited=visited, options=options):
            if A.key() in visited:
                return
            visited.add(A.key())
            vals = [A.value(s[0][1]) for s in states]
            for i, ((tau, _), _) in enumerate(states):
                v = vals[i]
                if v is None or v in allowed.get(tau, ()) or (tau == (0, 0, 0) and v == 0):
                    continue
                if not any(vals[j] is None or vals[j] == -v for j in bytau.get(conj(tau), [])):
                    return
            und = [i for i, v in enumerate(vals) if v is None]
            if not und:
                check(A)
                return
            shrink, hard = {}, []
            for i in und:
                opts, trivial = [], False
                for x, c in options(i):
                    r, v = A.reduce(x)
                    if any(r):
                        opts.append((x, c))
                    else:
                        trivial = trivial or v == c
                shrink[i] = opts
                if not trivial:
                    hard.append(i)
            if hard:
                todo = [min(hard, key=lambda i: len(shrink[i]))]
            else:
                check(A)
                todo = und
            for i in todo:
                for x, c in shrink[i]:
                    B = A.copy()
                    if B.add(x, c):
                        rec(B)

        rec(A0)
    return out


def _embeddings(V):
    """Regular SU(3) x SU(2)_L (up to Weyl): SU(3) on the first two simple roots of an SU(n)
    factor (n >= 3); SU(2)_L on its fourth simple root (n >= 5) or the first simple root of another
    factor. Names: 'c<f>-L<g>' and 'c<f>-L<f>w' (weak inside the colour factor)."""
    out = {}
    for fc, ch in enumerate(V["chains"]):
        if len(ch) < 2:
            continue
        if len(ch) >= 4:
            out[f"c{fc}-L{fc}w"] = ((ch[0], ch[1]), [ch[3]])
        for f2, ch2 in enumerate(V["chains"]):
            if f2 != fc:
                out[f"c{fc}-L{f2}"] = ((ch[0], ch[1]), [ch2[0]])
    return out


# ---------------------------------------------------------------- the obstruction
def _cartan(V):
    return _nullspace([_gvec(tuple(v)) for v in V["vev"]], 22)


def _proj_rank(V, S):
    H = _cartan(V)
    rows = [[_ip(c, h) for h in H] for c in S]
    return len(H) - len(_nullspace(rows, len(H))) if rows else 0


def _forced_zero(V, cands):
    """Candidates that every D-flat combination sum w_c pi(c) = 0 (w >= 0) sets to zero, with an
    exact Farkas certificate h: <h, c> >= 0 on all candidates and > 0 on the forced ones."""
    import numpy as np
    from scipy.optimize import linprog

    H = _cartan(V)
    M = np.array([[float(_ip(c, h)) for c in cands] for h in H])
    n = len(cands)
    res = linprog(np.r_[np.zeros(n), -np.ones(n)],
                  A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n),
                  A_eq=np.hstack([M, np.zeros_like(M)]), b_eq=np.zeros(len(H)),
                  bounds=[(0, 1e4)] * n + [(0, 1)] * n, method="highs")
    forced = [i for i in range(n) if res.x[n + i] < 0.5]
    if not forced:
        return []
    # exact certificate: h must vanish on every candidate that can be nonzero, so it lies in the
    # (small) exact subspace K of the Cartan orthogonal to those; search K
    rows = [[_ip(cands[i], h) for h in H] for i in range(n) if i not in forced]
    K = [tuple(sum(k[j] * H[j][i] for j in range(len(H))) for i in range(22))
         for k in _nullspace(rows, len(H))]
    # in K, the forced candidates give a few distinct rows R; if they are independent,
    # t = R^T (R R^T)^-1 (1, ..., 1) gives every one of them the value 1 exactly
    R = sorted({tuple(_ip(cands[i], k) for k in K) for i in forced})
    G = [[sum(a * b for a, b in zip(r1, r2, strict=True)) for r2 in R] + [Fr(1)] for r1 in R]
    m = len(R)
    for c in range(m):  # Gauss-Jordan; fails (StopIteration) if R is dependent
        p = next(k for k in range(c, m) if G[k][c])
        G[c], G[p] = G[p], G[c]
        G[c] = [x / G[c][c] for x in G[c]]
        for k in range(m):
            if k != c and G[k][c]:
                G[k] = [a - G[k][c] * b for a, b in zip(G[k], G[c], strict=True)]
    t = [sum(G[j][m] * R[j][i] for j in range(m)) for i in range(len(K))]
    h = tuple(sum(tk * k[i] for tk, k in zip(t, K, strict=True)) for i in range(22))
    vals = [_ip(h, c) for c in cands]
    assert min(vals) >= 0 and all(vals[i] > 0 for i in forced)
    return [cands[i] for i in forced]


def _stabiliser(V, S):
    st = frozenset(r for r in V["ub"] if all(_ip(r, q) == 0 for q in S))
    comps = vi._factors(st)
    u1 = V["rank"] - _proj_rank(V, S) - sum(len(_chain(c)) for c in comps)
    return comps, u1


def _obstruction(V, col, lroots, y):
    """('all', 'D'): the factor containing colour, the factor containing SU(2)_L, the number of
    U(1)s, and the sorted factor sizes of the group left unbroken by every SM-singlet Y = 0 vev
    ('all'), and by those the Cartan D-terms allow ('D')."""
    s1, s2 = col
    sm = {s1, s2, _add(s1, s2), *lroots}
    sm |= {_neg(r) for r in sm}
    cands = [q for q in V["fields"] if all(_ip(q, r) == 0 for r in sm) and _ip(q, y) == 0]
    key = (tuple(V["vev"]), tuple(col), tuple(lroots), frozenset(cands))
    if key in _OBS:
        return _OBS[key]
    out = []
    forced = set(_forced_zero(V, cands))
    for S in (cands, [c for c in cands if c not in forced]):
        comps, u1 = _stabiliser(V, S)
        cf = next(len(c) for c in comps if s1 in c)
        lf = next(len(c) for c in comps if lroots[0] in c)
        out.append((cf, lf, u1, tuple(sorted(len(c) for c in comps))))
    _OBS[key] = tuple(out)
    return _OBS[key]


_OBS = {}


SU5_STUCK = (20, 20, 0, (20,))  # SU(5) unbroken, nothing else
SU5_SU2_STUCK = (20, 20, 1, (2, 20))
SM_ALL = (6, 2, 1, (2, 6))  # weights alone would allow the Standard Model ...
SU4_D = (12, 2, 1, (2, 12))  # ... but the D-terms stop at SU(4)_C x SU(2)_L x U(1)


def _y_from(V, spec):
    """The Cartan element with diagonal entries spec[f] on each SU(n) factor f (n > 2), T3
    coefficient spec[f] on each SU(2) factor, and no U(1) part (factors not named: 0)."""
    roots = [r for ch in V["chains"] for r in ch]
    rhs = []
    for f, ch in enumerate(V["chains"]):
        s = spec.get(f, 0 if len(ch) == 1 else (0,) * (len(ch) + 1))
        rhs += [Fr(s)] if len(ch) == 1 else [Fr(s[i]) - Fr(s[i + 1]) for i in range(len(ch))]
    n = len(roots)
    M = [[_ip(a, b) for b in roots] + [r] for a, r in zip(roots, rhs, strict=True)]
    for i in range(n):  # Gauss-Jordan on the Gram matrix of the simple roots
        k = next(k for k in range(i, n) if M[k][i])
        M[i], M[k] = M[k], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        for k in range(n):
            if k != i and M[k][i]:
                M[k] = [a - M[k][i] * b for a, b in zip(M[k], M[i], strict=True)]
    return tuple(sum(M[j][n] * roots[j][i] for j in range(n)) for i in range(22))


def _sm_content(V, col, lroots, y):
    """Net Standard-Model content for the hypercharge y: {(colour labels, T3, Y): states}."""
    raw = Counter()
    for q in V["fields"]:
        raw[(int(_ip(q, col[0])), int(_ip(q, col[1])), sum(_ip(q, r) for r in lroots) / 2),
            (_ip(q, y),)] += 1
    return _net_sm(list(raw.items()), (Fr(1),))


def _norm2(y):
    return _ip(y, y)


def _is_root_span(V, y):
    """True if y has no U(1) part (lies in the span of the unbroken roots)."""
    rows = [list(r) for c in V["comps"] for r in c]
    basis = _nullspace(rows, 22)  # vectors orthogonal (Euclidean) to the root span
    return len(_nullspace(rows + [list(y)], 22)) == len(basis)


GG6 = (Fr(-1, 3),) * 3 + (Fr(1, 2),) * 2 + (Fr(0),)


def test_u1_vacua_hypercharges_and_obstructions():
    """(a) SU(6) x SU(2) x U(1)^2 ("u1a"; "u1b" is the same in the scratch scan). The exact
    search finds, for SU(3) x SU(2)_L inside SU(6) (indices 0-2, 3-4), only two kinds of
    hypercharge, both with exactly two families:
    - Georgi-Glashow on the root span, Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2, 0) + g T3 + Y_U(1).
      The U(1)s DO mix into Y, but only together with the SU(2): the U(1) part has |Y_U(1)|^2
      = g^2 (grid points g = 0, +-1, +-2 and one-parameter families). Every such Y leaves SU(5)
      unbroken (SU(5) x SU(2) if g != 0): no flipped-type assignment exists;
    - Pati-Salam-like, diag(1/6, 1/6, 1/6, 0, 0, -1/2) + Y_U(1) with |Y_U(1)|^2 = 1 (the U(1) plays
      T3_R): weights alone would allow the Standard Model, but the D-terms force the nu^c-like
      directions to zero and leave SU(4)_C x SU(2)_L x U(1).
    With SU(2)_L the SU(2) factor only the Pati-Salam-like kind exists (lepton index 3, 4 or 5),
    with the same SU(4) obstruction; the diagonal SU(2)_L has no solution."""
    for name in ("u1a",):  # "u1b" gives the same (scratch scan); one keeps the test short
        V = _vac(U1_VACUA[name])
        assert sorted(len(c) for c in V["comps"]) == [2, 30] and V["rank"] == 8, name
        f6, f2 = (next(i for i, c in enumerate(V["comps"]) if len(c) == k) for k in (30, 2))
        emb = _embeddings(V)
        assert set(emb) == {f"c{f6}-L{f6}w", f"c{f6}-L{f2}"}
        col, lr = emb[f"c{f6}-L{f6}w"]
        assert _hypercharges(V, col, [lr[0], V["chains"][f2][0]]) == []  # diagonal SU(2)_L
        kinds = Counter()
        for key, (col, lr) in emb.items():
            for n, sign, y in _hypercharges(V, col, lr):
                assert (n, sign) == (2, 1)
                d, g = _diag(V, f6, y), _ip(y, V["chains"][f2][0])
                u1 = _norm2(y) - _norm2(_y_from(V, {f6: d, f2: g}))
                ob = _obstruction(V, col, lr, y)
                if d == GG6:
                    assert key.endswith("w") and u1 == g * g
                    assert ob == ((SU5_STUCK,) * 2 if g == 0 else (SU5_SU2_STUCK,) * 2)
                    kinds["GG", g != 0, u1 != 0] += 1
                else:
                    assert d[:3] == (Fr(1, 6),) * 3 and sorted(d[3:]) == [Fr(-1, 2), 0, 0]
                    assert g == 0 and u1 == 1 and ob == (SM_ALL, SU4_D)
                    kinds["PS", key] += 1
        assert kinds[("GG", False, False)] == 1 and kinds[("GG", True, True)] >= 12, (name, kinds)
        assert kinds[("PS", f"c{f6}-L{f6}w")] == 6 and kinds[("PS", f"c{f6}-L{f2}")] == 18


def test_su6_su5_su2_vacuum():
    """(b) SU(6) x SU(5) x SU(2) ("s5a"; the SU(5) acts on 2 x 10). Exact search with colour in the
    SU(5) and SU(2)_L in the SU(6) (the scratch scan has every regular embedding: colour in the
    SU(6) never works; Georgi-Glashow in the SU(5) leaves SU(5); Pati-Salam-like Y with SU(2)_L the
    SU(2) factor stops at SU(4) x SU(2)). This embedding gives ONE family: Y = diag(1/6, 1/6, 1/6,
    -1/2, 0) on the SU(5) + a T3-like element of the SU(6) + +-T3 of the SU(2) (k_Y = 8/3,
    sin^2 theta_W = 3/11). Weights alone would allow the Standard Model, but the D-terms stop at
    SU(4)_C x SU(2)_L x SU(2) x SU(2), with no U(1) left. Georgi-Glashow (checked directly):
    two families, SU(5) unbroken."""
    V = _vac(SU5_VACUA["s5a"])
    assert [len(c) for c in V["comps"]] == [2, 20, 30] and V["rank"] == 10
    emb = _embeddings(V)
    col, lr = emb["c1-L2"]
    sols = _hypercharges(V, col, lr)
    assert len(sols) == 48 and {n for n, _, _ in sols} == {1}
    for _, _, y in sols:
        d = _diag(V, 1, y)
        assert d[:3] == (Fr(1, 6),) * 3 and sorted(d[3:]) == [Fr(-1, 2), 0]
        assert abs(_ip(y, V["chains"][0][0])) == 1 and _norm2(y) / (2 * _H**2) == Fr(8, 3)
        assert _obstruction(V, col, lr, y) == (SM_ALL, (12, 2, 0, (2, 2, 2, 12)))
    col, lr = emb["c1-L1w"]
    y = _y_from(V, {1: GG6[:5]})
    assert _diag(V, 1, y) == (Fr(-1, 3),) * 3 + (Fr(1, 2),) * 2
    content = _sm_content(V, col, lr, y)
    assert content in [{k: 2 * m for k, m in t.items()} for t in _targets(1)]
    assert _obstruction(V, col, lr, y) == (SU5_STUCK, SU5_STUCK)


def test_su6_squared_su2_vacuum():
    """(c) SU(6) x SU(6) x SU(2) ("s6a"). The two families sit in the second SU(6) (index 2 below).
    Checked directly: Georgi-Glashow in it gives two families and leaves SU(5); the Pati-Salam-like
    Y = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + a T3-like element of the first SU(6) gives two families
    and stops at SU(4) x SU(2) x U(1). (Scratch scan: with colour in the first SU(6) there is no
    solution at all; with colour and weak in the second, exactly these two kinds, 541 points.)"""
    V = _vac(SU6SQ_VACUA["s6a"])
    assert [len(c) for c in V["comps"]] == [2, 30, 30] and V["rank"] == 11
    emb = _embeddings(V)
    col, lr = emb["c2-L2w"]
    two = [{k: 2 * m for k, m in t.items()} for t in _targets(1)]
    y = _y_from(V, {2: GG6})
    assert _sm_content(V, col, lr, y) in two
    assert _obstruction(V, col, lr, y) == (SU5_STUCK, SU5_STUCK)
    half = Fr(1, 2)
    y = _y_from(V, {1: (0, -half, half, half, -half, 0), 2: (Fr(1, 6),) * 3 + (0, 0, -half)})
    assert _sm_content(V, col, lr, y) in two
    assert _obstruction(V, col, lr, y) == (SM_ALL, SU4_D)
    assert _norm2(y) / (2 * _H**2) == Fr(8, 3)


# Class VII supports (positions in the sorted 444 charges) with no source passing factor_allowed:
# the scratch scan (seeds 7-10, 300 draws each, 1178 distinct D-flat supports) finds these four.
VII_VACUA = {
    "7a": (71, 84, 146, 153, 178, 180, 208, 235, 280, 294, 369, 375, 386),  # seed 8
    "7b": (0, 5, 89, 121, 143, 146, 155, 172, 238, 339, 373, 377, 384, 400, 413, 440),  # seed 10
    "7c": (71, 86, 93, 144, 148, 178, 190, 206, 280, 296, 348, 379, 384),  # seed 10
    "7d": (72, 84, 94, 144, 149, 175, 183, 220, 280, 294, 338, 354, 384),  # seed 10
}


def test_class_vii_under_the_block_rule():
    """Class VII: astra's vertices match our 444 fields one to one, as in classes V and VI. Under
    the charge test alone no sampled D-flat support is F-safe (every one keeps a source); under
    the block rule four are. "7a", "7c", "7d" leave SU(6) x SU(2)^4 (rank 9, no U(1)) with net
    chiral content 4 x 6 + two (6bar, 2) (only fundamentals: no two-index tensor, so no SU(5)
    family), "7b" leaves SU(2)^4 x U(1)^2 (no colour). The exact search finds NO hypercharge with
    n >= 1 Standard-Model families for any regular embedding: zero families. Their charge-test
    sources (degrees 4-14) all fail factor_allowed."""
    import sympy as sp

    import test_rigid_block_rules as br
    import test_rigid_non_chiral as rn

    qs, info, gi, _, verts = _model(A_CLASS_VII)
    assert len(qs) == 444 and gi == _model_vi()[2]  # same lattice, same Gram matrix
    ours = sorted((tuple(vi._fr(sp.Rational(x)) for x in q), t,
                   tuple(vi._fr(sp.Rational(x)) for x in r))
                  for q, t, r in rn._rigid_fields(A_CLASS_VII))
    assert ours == sorted((q, info[q][0], info[q][1]) for q in qs)
    twist = {q: info[q][0] for q in qs}
    expected = {"7a": [4, 4, 8, 8, 10], "7b": [4, 4, 12, 14], "7c": [4, 4, 8, 8],
                "7d": [4, 4, 4, 6, 12]}
    for name, sup in VII_VACUA.items():
        vev = [qs[i] for i in sup]
        src = br._vi_sources(vev, qs, verts, twist)
        assert sorted(d for d, _ in src) == expected[name] and not any(ok for _, ok in src)
    V = _vac_of(qs, VII_VACUA["7a"])
    assert [len(c) for c in V["comps"]] == [2, 2, 2, 2, 30] and V["rank"] == 9
    emb = _embeddings(V)
    assert len(emb) == 5
    for key in ("c4-L4w", "c4-L0", "c4-L2"):  # the scratch scan also has c4-L1, c4-L3, diagonals
        assert _hypercharges(V, *emb[key]) == [], key
