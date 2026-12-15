"""A5^4D4 #23: all-order F-term sources, colour x hidden SU(3), couplings (R075-R079).

Author: opus-5.5-high (subagent), 2026-12-15. Note: notes/rigid-a5d4-23.md. Builds on
strings4d.rigid_census_vacua (R074).

- Every massless state of the model is one lattice vertex: each charge has exactly one right
  momentum (its fixed-point label in the phase frame) and one H-momentum, so the block rule of
  strings4d.class_v_sources.factor_allowed already sees the full space-group label.
- The block rule splits into congruences (h_total integral; the A2 conditions x, y = 0 mod 6,
  x + y + z = 0, and total = 0 mod 3) and inequalities (h >= 1, the A2 counts, the D4 sums of
  picture-changing momenta). With a kernel-1 support every source of a field is one tower
  n = n1 + t n0 and every quantity in the rules moves linearly in t, so the congruences depend only
  on t mod 6. A tower whose six residue classes all fail a congruence (or the twist rule) is dead at
  every order: this is what makes "no rule-passing source at any degree" provable.
- Full non-abelian gauge invariance (beyond the Cartan test) of a product of weight states, with
  Bose symmetry for states of one multiplet, and singlet counts of products of symmetric powers of
  SU(3)_c x SU(3)_h x SU(2) multiplets.

Exact arithmetic everywhere, except the invariant projections (float64 linear algebra on small
integer matrices, tolerance 1e-8).
"""

from __future__ import annotations

import itertools
from collections import defaultdict
from fractions import Fraction as Fr
from math import ceil

import numpy as np
import sympy as sp

import strings4d.rigid_census_vacua as V
import strings4d.rigid_wl_three as T


def _v(xs):
    return tuple(Fr(x) for x in xs)


# A5^4D4 #23 "A5^2 A2^2 A1^4", class (2, 5): data of tests/test_rigid_census_vacua.py (R074)
U23 = [0] * 5 + [3, 6, 9, 6, 3] + [0] * 5 + [3, 6, 9, 6, 3, 6, 6, 3, 3]
W23 = [0] * 5 + [-3, -6, -9, -6, -3] + [0] * 5 + [3, 0, -3, 0, 3, 0, 6, 3, 3]
A23 = (0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 4, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0)
E23 = (_v(["-1"] + ["0"] * 21), _v(["2", "-1"] + ["0"] * 20),
       _v("0 -1 1 0 1 0 0 0 0 4 0 -7 -2 -1 2 8 0 -6 0 0 -4 0".split()))
Y23 = _v("0 2/3 -1/6 0 -5/2 0 0 0 0 -1/2 0 5/2 0 -1/2 -4 -13 0 9 0 0 5 0".split())
S23 = [5, 14, 33, 37, 18, 29, 6]          # indices into the sorted Y = 0 singlets
W23_VEV = [3, 1, 3, 4, 3, 2, 2]           # |vev|^2 = the kernel vector n0


def load() -> V.CensusModel:
    return V.CensusModel("A5^4D4", U23, W23, A23)


def all_vertices(cm: V.CensusModel) -> dict:
    """{charge: [Vertex, ...]}: every massless positive-helicity vertex of the twisted sectors."""
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    left = cm.b1[:, :24]
    ph = PhaseVertices(cm.m, sp.Matrix([cm.a]) * left / 6)
    out: dict = defaultdict(list)
    for k in range(1, 6):
        for v in ph.matter_vertices(k):
            q = tuple(V._fr(x) for x in sp.Matrix([v.left]) * cm.m.form[:24, :24] * left.T)
            out[q].append(v)
    return dict(out)


# ------------------------------------------------------------------ the rules, split


def congruence(twist: int, h, need) -> str | None:
    """First failing congruence of a term (None if all pass): twist sum mod 6, h_total integral,
    the A2 conditions of factor_allowed (x + y + z = 0, x, y = 0 mod 6, total = 0 mod 3)."""
    if twist % 6:
        return "twist"
    if not all(Fr(x).denominator == 1 for x in h):
        return "h-frac"
    x, y, z = need[:3]
    if x + y + z or x % 6 or y % 6:
        return "A2-cong"
    if (int(h[1]) - 1 + y // 6 - x // 6) % 3:
        return "A2-mod3"
    return None


def inequalities(h, need) -> str:
    """The rest of factor_allowed once the congruences pass: 'pass' or the failing part."""
    from strings4d.a8_balance import right_sums
    if not all(x >= 1 for x in h):
        return "h<1"
    first, second, third = (int(x) - 1 for x in h)
    x, y, _ = need[:3]
    total = second + y // 6 - x // 6
    if min(total // 3, total // 3 - y // 6, total // 3 + x // 6) < 0:
        return "A2-count"
    if (0, 0, 0) + tuple(need[3:]) not in right_sums((first, 0, third)):
        return "D4"
    return "pass"


class KernelOne:
    """A kernel-1 D-flat support S with positive kernel vector n0 (I = prod phi^n0).

    extra: optional extra generators (unbroken simple roots + Y, Y last) for terms of several
    light multiplets: the product of highest weights times the vevs must be an integral
    combination of the unbroken roots with zero Y part."""

    def __init__(self, cm, verts, S, n0, extra=()):
        self.cm, self.S, self.n0, self.verts = cm, list(S), list(n0), verts
        assert min(n0) > 0
        assert all(sum(k * s[j] for k, s in zip(n0, S, strict=True)) == 0 for j in range(22))
        self.extra = list(extra)

    def tower(self, q):
        """Lowest non-negative integral n with sum n_i s_i = -q (modulo the extra generators);
        None if the field has no gauge-invariant completion at any order."""
        S, n0, k = self.S, self.n0, len(self.S)
        cols = [tuple(s[j] for s in S) + tuple(b[j] for b in self.extra) for j in range(22)]
        sol = T.solve_affine([(cols[j], -q[j]) for j in range(22)], k + len(self.extra))
        if sol is None:
            return None
        part, null = sol
        assert all(all(x == 0 for x in b[k:]) for b in null)
        if self.extra:
            c = part[k:]
            if c[-1] != 0 or any(x.denominator != 1 for x in c[:-1]):
                return None
        part = part[:k]
        j = min(range(k), key=lambda i: n0[i])
        for m in range(n0[j]):
            t = (m - part[j]) / n0[j]
            if all((a + t * b).denominator == 1 for a, b in zip(part, n0, strict=True)):
                tmin = max(-a / b for a, b in zip(part, n0, strict=True))
                tt = t + ceil(tmin - t)
                return [int(a + tt * b) for a, b in zip(part, n0, strict=True)]
        return None

    def member(self, fields, n):
        """(degree, twist sum, h_total, need) of the term fields * prod phi^n."""
        cm = self.cm
        fs = list(fields) + [s for s, c in zip(self.S, n, strict=True) for _ in range(c)]
        vv = [self.verts[q][0] for q in fs]
        h = tuple(map(sum, zip(*(v.scalar_h for v in vv), strict=True)))
        need = tuple(-sum(r) for r in zip(*(v.right for v in vv), strict=True))
        return len(fs), sum(cm.twist[q] for q in fs), h, need

    def _h3(self, fields, n):
        fs = list(fields) + [s for s, c in zip(self.S, n, strict=True) for _ in range(c)]
        return tuple(map(sum, zip(*(self.cm.hmom[q] for q in fs), strict=True))) == (1, 1, 1)

    def classify(self, fields, n1, dmax=40, min_vevs=2):
        """('dead', None): every residue class t mod 6 fails a congruence (exact, all orders);
        ('pass', d): first member of degree d <= dmax passing every rule (H-momentum at degree 3);
        ('alive', classes): congruences pass in these classes, no member passes up to dmax."""
        alive = [r for r in range(6)
                 if congruence(*self.member(fields, [a + r * b for a, b in
                                                    zip(n1, self.n0, strict=True)])[1:]) is None]
        if not alive:
            return "dead", None
        t = 0
        while True:
            n = [a + t * b for a, b in zip(n1, self.n0, strict=True)]
            d, tw, h, need = self.member(fields, n)
            if d > dmax:
                return "alive", alive
            if sum(n) >= min_vevs and t % 6 in alive and (d != 3 or self._h3(fields, n)) \
                    and inequalities(h, need) == "pass":
                return "pass", d
            t += 1

    def sources(self, dmax=40):
        """All-order classification: ({field: (kind, data)} for the fields with a tower, the
        vev-only powers I^t)."""
        out = {}
        sset = set(self.S)
        for q in sorted(self.cm.fset - sset):
            n1 = self.tower(q)
            if n1 is not None:
                out[q] = self.classify([q], n1, dmax)
        return out, self.classify([], list(self.n0), dmax, min_vevs=1)


# ------------------------------------------------------------------ non-abelian invariance


def multiplet_ids(cm) -> dict:
    """{charge: multiplet id}: weights joined by roots with the same twist and H-momentum."""
    M = cm.M
    idx: dict = {}
    for q in sorted(cm.fset):
        if q in idx:
            continue
        comp, st = {q}, [q]
        while st:
            p = st.pop()
            for r in M.roots:
                p2 = tuple(a + b for a, b in zip(p, r, strict=True))
                if p2 in cm.fset and p2 not in comp and cm.twist[p2] == cm.twist[p] \
                        and cm.hmom[p2] == cm.hmom[p]:
                    comp.add(p2)
                    st.append(p2)
        n = len(set(idx.values()))
        for p in comp:
            idx[p] = n
    return idx


def _sl_gens(n):
    gs = []
    for i in range(n):
        for j in range(n):
            if i != j:
                m = np.zeros((n, n))
                m[i, j] = 1
                gs.append(m)
    for i in range(n - 1):
        m = np.zeros((n, n))
        m[i, i], m[i + 1, i + 1] = 1, -1
        gs.append(m)
    return gs


def _fundamental(M, q, comp):
    """(n, conjugate?, index) of the weight q in the SU(n) factor with roots comp, None if q is
    a singlet; ValueError if q is not a weight of the fundamental or antifundamental."""
    if not any(M.ip(q, r) for r in comp):
        return None
    ch = M.chain(comp)
    n = len(ch) + 1
    lab = [int(M.ip(q, a)) for a in ch]
    for k in range(n):
        f = [(1 if i == k else 0) - (1 if i + 1 == k else 0) for i in range(n - 1)]
        if lab == f:
            return n, False, k
        if lab == [-x for x in f]:
            return n, True, k
    raise ValueError(f"not a (anti)fundamental weight: {lab}")


def _invariant_projector(slots):
    dims = [n for n, _ in slots]
    D = int(np.prod(dims))
    C = np.zeros((D, D))
    for g in _sl_gens(dims[0]):
        tot = np.zeros((D, D))
        for k, (_, conj) in enumerate(slots):
            m = np.eye(1)
            for j in range(len(slots)):
                m = np.kron(m, (-g.T if conj else g) if j == k else np.eye(dims[j]))
            tot += m
        C += tot.T @ tot
    w, v = np.linalg.eigh(C)
    null = v[:, w < 1e-8]
    return null @ null.T


def invariant_component(cm, fields, mid) -> bool:
    """True iff the bosonic symmetrisation (over fields of one multiplet) of the product of the
    weight states has a non-zero projection on the gauge invariants of the full group G. Every
    field must be a singlet or a (anti)fundamental weight in each simple factor."""
    M = cm.M
    per = []
    for comp in M.factors():
        st = [_fundamental(M, q, comp) for q in fields]
        idx = [k for k, s in enumerate(st) if s is not None]
        if idx:
            per.append((idx, {k: st[k][2] for k in idx}, st[idx[0]][0],
                        _invariant_projector([(st[k][0], st[k][1]) for k in idx])))
    groups: dict = defaultdict(list)
    for k, q in enumerate(fields):
        groups[mid[q]].append(k)
    perms = {tuple(range(len(fields)))}
    for g in groups.values():
        new = set()
        for p in perms:
            for pg in itertools.permutations(g):
                p2 = list(p)
                for a, b in zip(g, pg, strict=True):
                    p2[a] = p[b]
                new.add(tuple(p2))
        perms = new

    def vec(f, p):
        idx, ks, n, P = f
        flat = 0
        for k in idx:
            flat = flat * n + ks[p[k]]
        e = np.zeros(P.shape[0])
        e[flat] = 1
        return P @ e

    vecs = [[vec(f, p) for f in per] for p in sorted(perms)]
    gram = sum(np.prod([float(x @ y) for x, y in zip(a, b, strict=True)])
               for a in vecs for b in vecs)
    return bool(gram > 1e-8)


def _rep(t):
    """Generators per factor (SU(3)_c, SU(3)_h, SU(2)) of the multiplet t = (c, h, w), with
    c, h in {1, 3, -3 (= 3bar)} and w in {1, 2}."""
    dims = [abs(t[0]), abs(t[1]), t[2]]
    out = []
    for k, (d, N) in enumerate(zip(t, (3, 3, 2), strict=True)):
        fac = []
        for g in _sl_gens(N):
            gk = np.zeros((1, 1)) if d == 1 else (-g.T if d < 0 else g)
            m = np.eye(1)
            for j in range(3):
                m = np.kron(m, gk if j == k else np.eye(dims[j]))
            fac.append(m)
        out.append(fac)
    return int(np.prod(dims)), out


def _sym_power(D, gens, k):
    basis = list(itertools.combinations_with_replacement(range(D), k))
    index = {b: i for i, b in enumerate(basis)}
    out = []
    for fac in gens:
        nf = []
        for g in fac:
            m = np.zeros((len(basis), len(basis)))
            for col, b in enumerate(basis):
                for pos in range(k):
                    for j in np.nonzero(g[:, b[pos]])[0]:
                        m[index[tuple(sorted(b[:pos] + (j,) + b[pos + 1:]))], col] += g[j, b[pos]]
            nf.append(m)
        out.append(nf)
    return len(basis), out


def singlets(parts) -> int:
    """Number of SU(3)_c x SU(3)_h x SU(2) invariants in the tensor product of Sym^p of the
    multiplets: parts = [((c, h, w), p), ...] (bosonic chiral superfields)."""
    blocks = []
    for t, p in parts:
        D, g = _rep(t)
        blocks.append(_sym_power(D, g, p) if p > 1 else (D, g))
    Dt = int(np.prod([b[0] for b in blocks]))
    C = np.zeros((Dt, Dt))
    for f in range(3):
        for a in range(len(blocks[0][1][f])):
            tot = np.zeros((Dt, Dt))
            for k in range(len(blocks)):
                m = np.eye(1)
                for j, (Dj, gj) in enumerate(blocks):
                    m = np.kron(m, gj[f][a] if j == k else np.eye(Dj))
                tot += m
            C += tot.T @ tot
    return int((np.linalg.eigvalsh(C) < 1e-8).sum())


# ------------------------------------------------------------------ light multiplets


def _rep3(lab) -> int:
    lab = tuple(lab)
    if lab == (0, 0):
        return 1
    if lab in {(1, 0), (-1, 1), (0, -1)}:
        return 3
    if lab in {(0, 1), (1, -1), (-1, 0)}:
        return -3
    raise ValueError(lab)


def unbroken_data(cm, S):
    """(simple roots of the unbroken non-abelian group, colour roots, hidden SU(3) roots)."""
    M = cm.M
    ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
    facs = M.factors(ub)
    col = next(c for c in facs if E23[0] in c)
    h3 = next(c for c in facs if len(c) == 6 and c is not col)
    return [s for c in facs for s in M.chain(c)], col, h3


def multiplets(cm, S) -> dict:
    """{(c, h, w, Y): [highest weights]}: the multiplets of SU(3)_c x SU(3)_h x SU(2) x U(1)_Y
    (x SU(6)^2, which acts on no massless field) among the fields that are not vevs; c, h in
    {1, 3, -3}, w in {1, 2}. Each list is sorted (field order is not reproducible)."""
    M = cm.M
    simple, _, h3 = unbroken_data(cm, S)
    chh = M.chain(h3)
    sset = set(S)
    out: dict = defaultdict(list)
    for q in M.fields:
        if q in sset or not all(M.ip(q, a) >= 0 for a in simple):
            continue
        key = (_rep3((M.ip(q, E23[0]), M.ip(q, E23[1]))), _rep3((M.ip(q, chh[0]), M.ip(q, chh[1]))),
               2 if M.ip(q, E23[2]) else 1, M.ip(q, Y23))
        out[key].append(q)
    return {key: sorted(v) for key, v in out.items()}


def vacuum(cm, verts, extra=True, idx=None, n0=None) -> KernelOne:
    """A kernel-1 vacuum: by default the 7-vev vacuum of R074; idx = indices into the sorted
    Y = 0 singlets and n0 = its positive kernel vector for another one (CLEAN23 is the all-order
    clean vacuum of R078). With extra, the unbroken roots + Y are extra generators (couplings of
    light multiplets)."""
    idx = S23 if idx is None else idx
    S = [cm.singlets(E23, Y23)[i] for i in idx]
    n0 = W23_VEV if n0 is None else n0
    ex = unbroken_data(cm, S)[0] + [Y23] if extra else ()
    return KernelOne(cm, verts, S, n0, ex)


# an all-order clean kernel-1 vacuum (R078): equal |vev|^2 on 7 Y = 0 singlets
CLEAN23 = (2, 11, 12, 15, 31, 37, 41)


def coupling(k: KernelOne, fields, min_vevs=0, dmax=40):
    """All-order status of the product of light multiplets (highest weights) times vevs:
    ('none', None) if no gauge-invariant completion exists at any order, else K1.classify, with
    'alive' turned into ('dead', 'cone') when the D4 cone certificate holds (exact, all orders)."""
    t = tuple(map(sum, zip(*fields, strict=True)))
    n1 = k.tower(t)
    if n1 is None:
        return "none", None
    r = k.classify(list(fields), n1, dmax=dmax, min_vevs=min_vevs)
    if r[0] == "alive" and cone_certificate(k, list(fields), n1, r[1]):
        return "dead", "cone"
    return r


# ------------------------------------------------------------------ all kernel-1 vacua


def positive_circuits(cands) -> list:
    """Every 7-subset of the candidate weights (spanning 6 dimensions) with a one-dimensional
    kernel spanned by a positive vector: the kernel-1 D-flat supports that span everything.
    Float enumeration of the 6-subsets (bases), tolerances 1e-6 / 1e-9; the caller re-checks
    exactly (KernelOne asserts the positive kernel)."""
    A = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in cands])
    piv = A.rref()[1]
    assert len(piv) == 6
    X = np.array([[float(q[j]) for j in piv] for q in cands])
    combs = np.array(list(itertools.combinations(range(len(cands)), 6)), dtype=np.int16)
    found = set()
    for lo in range(0, len(combs), 100000):
        cb = combs[lo:lo + 100000]
        B = X[cb]
        ok = np.abs(np.linalg.det(B)) > 1e-6
        cb, B = cb[ok], B[ok]
        coef = np.einsum("mij,kj->mki", np.linalg.inv(np.transpose(B, (0, 2, 1))), X)
        for m, k in zip(*np.nonzero(np.all(coef < -1e-9, axis=2)), strict=True):
            found.add(tuple(sorted([int(x) for x in cb[m]] + [int(k)])))
    return sorted(found)


def positive_kernel(S) -> list:
    """The primitive positive integer kernel vector of a circuit (exact)."""
    from math import gcd, lcm
    (k0,) = V.kernel(S)
    if k0[0] < 0:
        k0 = [-x for x in k0]
    L = lcm(*[x.denominator for x in k0])
    n0 = [int(x * L) for x in k0]
    g = 0
    for x in n0:
        g = gcd(g, x)
    n0 = [x // g for x in n0]
    assert min(n0) > 0
    return n0


def lowest_passing_degree(k: KernelOne, dlow: int):
    """Lowest degree <= dlow of a source (psi.phi^n or I^t) passing every rule; None if none."""
    best = None
    sset = set(k.S)
    terms = [((), list(k.n0))] + [((q,), n1) for q in sorted(k.cm.fset - sset)
                                  for n1 in [k.tower(q)] if n1 is not None]
    for fields, n1 in terms:
        t = 0
        while True:
            n = [a + t * b for a, b in zip(n1, k.n0, strict=True)]
            d, tw, h, need = k.member(list(fields), n)
            if d > dlow or (best is not None and d >= best):
                break
            if sum(n) >= (2 if fields else 1) and congruence(tw, h, need) is None \
                    and (d != 3 or k._h3(list(fields), n)) and inequalities(h, need) == "pass":
                best = d
                break
            t += 1
    return best


def _solve6(cols, rhs):
    """Exact solution of the 6 x 6 system sum_j x_j cols[j] = rhs (Fractions)."""
    m = [[cols[j][i] for j in range(6)] + [rhs[i]] for i in range(6)]
    for i in range(6):
        p = next(r for r in range(i, 6) if m[r][i] != 0)
        m[i], m[p] = m[p], m[i]
        iv = 1 / m[i][i]
        m[i] = [x * iv for x in m[i]]
        for r in range(6):
            if r != i and m[r][i] != 0:
                f = m[r][i]
                m[r] = [x - f * y for x, y in zip(m[r], m[i], strict=True)]
    return [m[i][6] for i in range(6)]


def scan_circuits(cm, verts, cands, circuits, dlow: int = 6):
    """[(circuit, n0, lowest passing degree <= dlow or None)] for kernel-1 circuits of cands,
    with exact coordinates in the span of cands (fast path of KernelOne.tower + member)."""
    R_ = sp.Rational
    A = sp.Matrix([[R_(x.numerator, x.denominator) for x in q] for q in cands])
    piv = A.rref()[1]
    base = list(A.T.rref()[1])[:6]
    Binv = sp.Matrix([[A[i, j] for j in piv] for i in base]).T.inv()
    Bfull = sp.Matrix([[A[i, j] for i in base] for j in range(22)])

    def coords(q):
        qq = [R_(x.numerator, x.denominator) for x in q]
        a = Binv * sp.Matrix([qq[j] for j in piv])
        if list(Bfull * a) != qq:
            return None
        return [Fr(int(R_(x).p), int(R_(x).q)) for x in a]

    cc = [coords(q) for q in cands]
    fco = {q: a for q in sorted(cm.fset) for a in [coords(tuple(-x for x in q))] if a is not None}
    VH = {q: verts[q][0].scalar_h for q in cm.fset}
    VR = {q: verts[q][0].right for q in cm.fset}

    def lowest(idx):
        S = [cands[i] for i in idx]
        sc = [cc[i] for i in idx]
        v = [Fr(1)] + _solve6(sc[1:], [-x for x in sc[0]])
        n0 = positive_kernel_from(v)
        best = None
        sset = set(S)
        j0 = min(range(7), key=lambda i: n0[i])
        for q, a in [(None, None)] + list(fco.items()):
            if q in sset:
                continue
            if q is None:
                n1 = list(n0)
            else:
                part = [Fr(0)] + _solve6(sc[1:], a)
                n1 = None
                for m in range(n0[j0]):
                    t = (m - part[j0]) / n0[j0]
                    if all((p + t * b).denominator == 1 for p, b in zip(part, n0, strict=True)):
                        tmin = max(-p / b for p, b in zip(part, n0, strict=True))
                        tt = t + ceil(tmin - t)
                        n1 = [int(p + tt * b) for p, b in zip(part, n0, strict=True)]
                        break
                if n1 is None:
                    continue
            t = 0
            while True:
                nn = [x + t * y for x, y in zip(n1, n0, strict=True)]
                fs = ([q] if q else []) + [s for s, k in zip(S, nn, strict=True) for _ in range(k)]
                d = len(fs)
                if d > dlow or (best is not None and d >= best):
                    break
                if sum(nn) >= (1 if q is None else 2):
                    tw = sum(cm.twist[f] for f in fs)
                    h = tuple(map(sum, zip(*(VH[f] for f in fs), strict=True)))
                    need = tuple(-sum(r) for r in zip(*(VR[f] for f in fs), strict=True))
                    if congruence(tw, h, need) is None and (d != 3 or tuple(map(
                            sum, zip(*(cm.hmom[f] for f in fs), strict=True))) == (1, 1, 1)) \
                            and inequalities(h, need) == "pass":
                        best = d
                        break
                t += 1
        return n0, best

    out = []
    for idx in circuits:
        n0, best = lowest(idx)
        out.append((idx, n0, best))
    return out


def positive_kernel_from(v) -> list:
    """Primitive positive integer multiple of the rational vector v (all entries non-zero)."""
    from math import gcd, lcm
    L = lcm(*[x.denominator for x in v])
    w = [int(x * L) for x in v]
    g = 0
    for x in w:
        g = gcd(g, x)
    w = [x // g for x in w]
    w = w if w[0] > 0 else [-x for x in w]
    assert min(w) > 0
    return w


# ------------------------------------------------------------------ the D4 cone certificate


def _pco_momenta():
    """Picture-changing momenta (sixths) of planes 1 and 3, as in a8_balance.right_sums."""
    from strings4d.niemeier_a5d4_cubic import RIGHT_PHASE_SIXTHS, _right_shell
    from strings4d.z6ii_chirality import TWIST_V
    roots = _right_shell((0,) * 7, 72)
    return {i: [r for r in roots
                if (sp.Rational(sum(x * y for x, y in zip(r, RIGHT_PHASE_SIXTHS, strict=True)), 36)
                    - TWIST_V[i + 1]).is_integer] for i in (0, 2)}


def cone_certificate(k: KernelOne, fields, n1, alive):
    """Exact proof that every member t = r + 6j (r in alive, j >= 0) of the tower fails the D4
    part of the block rule: a functional f (rational, rechecked exactly) with
    f.need_t > (h1_t - 1) max_P1 f + (h3_t - 1) max_P3 f for all such t, found by an LP that
    maximises the margin at j = 0 subject to a non-negative growth. Returns True if found."""
    from scipy.optimize import linprog
    P = _pco_momenta()
    _, _, h0, need0 = k.member(fields, n1)
    _, _, h6, need6 = k.member(fields, [a + 6 * b for a, b in zip(n1, k.n0, strict=True)])
    v = (0, 0, 0) + tuple(b - a for a, b in zip(need0[3:], need6[3:], strict=True))
    d1, d3 = h6[0] - h0[0], h6[2] - h0[2]
    A = [list(p) + [-1, 0] for p in P[0]] + [list(p) + [0, -1] for p in P[2]]
    A.append([-float(x) for x in v] + [float(d1), float(d3)])
    for r in alive:
        _, _, h, need = k.member(fields, [a + r * b for a, b in zip(n1, k.n0, strict=True)])
        w = (0, 0, 0) + tuple(need[3:])
        e1, e3 = h[0] - 1, h[2] - 1
        lp = linprog(-np.r_[np.array(w, float), -float(e1), -float(e3)], A_ub=A,
                     b_ub=[0] * len(A), bounds=[(-1, 1)] * 7 + [(None, None)] * 2,
                     method="highs")
        if lp.status != 0:
            return False
        f = [Fr(x).limit_denominator(1000) for x in lp.x[:7]]
        m1 = max(sum(a * b for a, b in zip(f, p, strict=True)) for p in P[0])
        m3 = max(sum(a * b for a, b in zip(f, p, strict=True)) for p in P[2])
        g = sum(a * b for a, b in zip(f, v, strict=True)) - d1 * m1 - d3 * m3
        a0 = sum(a * b for a, b in zip(f, w, strict=True)) - e1 * m1 - e3 * m3
        if not (g >= 0 and a0 > 0):
            return False
    return True


def all_order_dead(k: KernelOne) -> bool:
    """True if no source of the support passes the rules at any order: every tower (and I^t) is
    dead by congruence in every class t mod 6, or by the cone certificate in its live classes."""
    sset = set(k.S)
    items = [([], list(k.n0))] + [([q], n1) for q in sorted(k.cm.fset - sset)
                                  for n1 in [k.tower(q)] if n1 is not None]
    for fields, n1 in items:
        alive = [r for r in range(6) if congruence(*k.member(
            fields, [a + r * b for a, b in zip(n1, k.n0, strict=True)])[1:]) is None]
        if alive and not cone_certificate(k, fields, n1, alive):
            return False
    return True
