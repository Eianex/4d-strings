"""Three-family Wilson-line models of the rigid Z6-II orbifold: hypercharges and vacua.

Author: opus-5.5-high (subagent), 2026-12-15. Note: notes/rigid-wl-three.md.

The models are those of notes/rigid-wilson-lines.md (section 5) whose net chiral content contains
exactly three families for a *regular* SU(3) x SU(2) (colour = an A2 inside one simple factor,
weak = one root orthogonal to it). Everything here is exact (fractions.Fraction).

Multiplet reduction. Fix the colour simple roots (alpha, beta) and the weak root gamma. Any
hypercharge Y is a Cartan element orthogonal to alpha, beta, gamma: a point of the 19-dimensional
commutant C. Write x(q) for the linear form Y -> <q, Y> restricted to C (coordinates in a basis of
C). All weights of one SU(3) x SU(2) multiplet have the same x, because they differ by alpha, beta,
gamma. So the massless fields group into *items* (rho, x, m): an irrep rho = (a, b; c) of
SU(3) x SU(2), a point x of C*, and an integer net multiplicity m (multiplets minus conjugate
multiplets at -x). Y = p . x is then constant on every item, and the condition "the net chiral
content is exactly n families" is a statement about items, not weights.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr

# ------------------------------------------------------------------ exact linear algebra


def nullspace(rows, n):
    """Rational basis of {y : r . y = 0 for every row r} (rows of length n)."""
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


def rank(rows, n):
    return n - len(nullspace(rows, n))


def solve_affine(eqs, n):
    """One solution and a basis of the solution space of {x . p = c} (eqs: [(x, c)]), or None."""
    rows = []
    for x, c in eqs:
        r = list(x) + [Fr(c)]
        for row, p in rows:
            if r[p]:
                f = r[p]
                r = [a - f * b for a, b in zip(r, row, strict=True)]
        p = next((i for i in range(n) if r[i]), None)
        if p is None:
            if r[n]:
                return None
            continue
        r = [a / r[p] for a in r]
        rows = [([a - row[p] * b for a, b in zip(row, r, strict=True)], q) for row, q in rows]
        rows.append((r, p))
    sol = [Fr(0)] * n
    for row, p in rows:
        sol[p] = row[n]
    return sol, nullspace([row[:n] for row, _ in rows], n)


class Model:
    """Exact data of one model: Gram inverse gi (22 x 22), roots and massless left-handed fields
    (22-component charge vectors, as Fractions). <q, q'> = q . gi . q'."""

    def __init__(self, gi, roots, fields):
        self.gi = [[Fr(x) for x in row] for row in gi]
        self.n = len(self.gi)
        self.roots = [tuple(Fr(x) for x in r) for r in roots]
        self.fields = [tuple(Fr(x) for x in q) for q in fields]
        self._g = {}

    def gvec(self, x):
        x = tuple(x)
        if x not in self._g:
            self._g[x] = tuple(sum(x[i] * self.gi[i][j] for i in range(self.n) if x[i])
                               for j in range(self.n))
        return self._g[x]

    def ip(self, x, y):
        return sum(a * b for a, b in zip(self.gvec(x), y, strict=True) if a and b)

    # -------------------------------------------------------------- group theory
    def factors(self, roots=None):
        """Simple factors of a closed root set (default: all roots), each a sorted list."""
        rs = list(self.roots if roots is None else roots)
        s = set(rs)
        parent = {r: r for r in rs}

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        for r in rs:
            for t in rs:
                summed = tuple(a + b for a, b in zip(r, t, strict=True))
                if summed in s or r == tuple(-a for a in t):
                    parent[find(r)] = find(t)
        out = defaultdict(list)
        for r in rs:
            out[find(r)].append(r)
        return sorted((sorted(c) for c in out.values()), key=lambda c: (-len(c), c))

    def chain(self, comp):
        """Simple roots of an SU(n) factor as a Dynkin chain (comp: all its roots)."""
        for s in itertools.count():
            g = tuple(Fr((7 + s) ** i % (101 + 2 * s) + i, 1 + s * i) for i in range(self.n))
            if all(sum(a * b for a, b in zip(r, g, strict=True)) for r in comp):
                break
        pos = [r for r in comp if sum(a * b for a, b in zip(r, g, strict=True)) > 0]
        ps = set(pos)
        simple = [r for r in pos
                  if not any(tuple(a - b for a, b in zip(r, x, strict=True)) in ps for x in pos)]
        if len(simple) == 1:
            return simple
        assert len(comp) == len(simple) * (len(simple) + 1), "only SU(n) factors"
        chain = [next(x for x in simple if sum(self.ip(x, y) != 0 for y in simple if y != x) == 1)]
        while len(chain) < len(simple):
            chain.append(next(y for y in simple if y not in chain and self.ip(chain[-1], y) != 0))
        return chain

    def embeddings(self):
        """Regular SU(3) x SU(2) up to the Weyl group: {(f, g): (alpha, beta, gamma)} with colour on
        the first two simple roots of factor f (rank >= 2) and weak on the fourth simple root of f
        (g = f, rank >= 4) or on the first simple root of another factor g."""
        chains = [self.chain(c) for c in self.factors()]
        out = {}
        for f, ch in enumerate(chains):
            if len(ch) < 2:
                continue
            for g, ch2 in enumerate(chains):
                if g == f and len(ch) >= 4:
                    out[f, g] = (ch[0], ch[1], ch[3])
                elif g != f:
                    out[f, g] = (ch[0], ch[1], ch2[0])
        return chains, out


# ------------------------------------------------------------------ SU(3) x SU(2) multiplets

_S3 = [((1, 0, 0, 1), 1), ((-1, 0, 1, 1), -1), ((1, 1, 0, -1), -1),
       ((-1, -1, 1, 0), 1), ((0, 1, -1, -1), 1), ((0, -1, -1, 0), -1)]  # (a,b) -> M.(a,b), sign


def decompose(weights):
    """{(a, b, c): multiplicity} of SU(3) x SU(2) irreps (Dynkin labels; c = 2 T3 max) in a
    Weyl-invariant multiset of weights {(a, b, c): n}, by Racah-Speiser (exact, may be virtual)."""
    out = {}
    for a, b, c in weights:
        if a < 0 or b < 0 or c < 0:
            continue
        tot = 0
        for (m11, m12, m21, m22), s in _S3:
            x, y = m11 * (a + 1) + m12 * (b + 1), m21 * (a + 1) + m22 * (b + 1)
            for cc, s2 in ((c + 1, 1), (-(c + 1), -1)):
                tot += s * s2 * weights.get((x - 1, y - 1, cc - 1), 0)
        if tot:
            out[a, b, c] = tot
    return out


def conj(rho):
    return (rho[1], rho[0], rho[2])


def neg(x):
    return tuple(-a for a in x)


def items(model, emb, face=()):
    """(basis of the commutant C, [(rho, x, m)]): the net multiplets. One entry per pair
    (rho, x) ~ (conj rho, -x), with m != 0; for rho = conj rho the pair (rho, x) ~ (rho, -x) is
    stored once (x lexicographically positive). With face (roots of H), Y is also orthogonal to
    them: C is then the centre of the commutant of SU(3) x SU(2) x L, L the Levi subgroup they
    generate, and the items are SU(3) x SU(2) multiplets with the same Y on all of L."""
    al, be, ga = emb
    basis = nullspace([model.gvec(v) for v in (al, be, ga, *face)], model.n)
    groups = defaultdict(Counter)
    for q in model.fields:
        lab = (int(model.ip(q, al)), int(model.ip(q, be)), int(model.ip(q, ga)))
        x = tuple(model.ip(q, b) for b in basis)
        groups[x][lab] += 1
    reps = {x: decompose(w) for x, w in groups.items()}
    net = Counter()
    for x, d in reps.items():
        for rho, m in d.items():
            net[rho, x] += m
            net[conj(rho), neg(x)] -= m
    out = []
    for (rho, x), m in net.items():
        if not m:
            continue
        key = max((rho, x), (conj(rho), neg(x)))
        if key == (rho, x):
            out.append((rho, x, m))
    return basis, out


# ------------------------------------------------------------------ the Standard-Model targets

H = Fr(1, 2)
Q, UC, DC, L, EC = (1, 0, 1), (0, 1, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)


def canon(rho, y, m):
    """Canonical (rho, y), sign: complex rho -> the larger of rho, conj rho; real rho -> y >= 0."""
    if rho != conj(rho):
        return ((rho, y), m) if rho > conj(rho) else ((conj(rho), -y), -m)
    if y == 0:
        return None, 0
    return ((rho, y), m) if y > 0 else ((rho, -y), -m)


def target(n, sign):
    """n Standard-Model families (sign = +1) or n families with conjugated colour (sign = -1):
    {canonical (rho, y): m}."""
    fam = [((1, 0, 1), Fr(1, 6)), ((0, 1, 0), Fr(-2, 3)), ((0, 1, 0), Fr(1, 3)),
           ((0, 0, 1), Fr(-1, 2)), ((0, 0, 0), Fr(1))]
    out = Counter()
    for rho, y in fam:
        if sign < 0:
            rho = conj(rho)
        k, m = canon(rho, y, n)
        out[k] += m
    return {k: m for k, m in out.items() if m}


def content(its, p):
    """Net {canonical (rho, y): m} for Y = p . x."""
    out = Counter()
    for rho, x, m in its:
        y = sum(a * b for a, b in zip(p, x, strict=True))
        k, mm = canon(rho, y, m)
        if k is not None:
            out[k] += mm
    return {k: m for k, m in out.items() if m}


def dim(rho):
    a, b, c = rho
    return (a + 1) * (b + 1) * (a + b + 2) // 2 * (c + 1)


def _index3(rho):
    """Dynkin index of the SU(3) part (fundamental = 1/2), times the SU(2) dimension."""
    a, b, c = rho
    d3 = (a + 1) * (b + 1) * (a + b + 2) // 2
    return Fr(d3 * (a * a + b * b + a * b + 3 * a + 3 * b), 24) * (c + 1)


def _index2(rho):
    a, b, c = rho
    d3 = (a + 1) * (b + 1) * (a + b + 2) // 2
    return Fr(c * (c + 1) * (c + 2), 12) * d3


# ------------------------------------------------------------------ the exact search


def _rref(rows, n):
    """Reduced row echelon form (list of tuples) of the row space."""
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
    order = sorted(range(len(piv)), key=lambda k: piv[k])
    return [tuple(red[k]) for k in order], [piv[k] for k in order]


class Space:
    """Affine subspace {p = p0 + sum_k t_k f_k} of C. Every tracked linear form (the items' x,
    then the d coordinate forms of p) is stored as c + w . t."""

    def __init__(self, its, d, ineq=()):
        self.its, self.d, self.n = its, d, len(its)
        unit = [tuple(Fr(int(i == j)) for j in range(d)) for i in range(d)]
        self.ni = len(ineq)
        self.c = [Fr(0)] * (self.n + d + self.ni)
        self.w = [tuple(x) for _, x, _ in its] + unit + [tuple(x) for x in ineq]

    def copy(self):
        o = Space.__new__(Space)
        o.its, o.d, o.n, o.ni = self.its, self.d, self.n, self.ni
        o.c, o.w = list(self.c), list(self.w)
        return o

    @property
    def dim(self):
        return len(self.w[0])

    def lin(self, coeffs):
        """(c, w) of the linear form sum_i coeffs[i] y_i."""
        c = sum((k * self.c[i] for i, k in coeffs), Fr(0))
        w = [Fr(0)] * self.dim
        for i, k in coeffs:
            if k:
                w = [a + k * b for a, b in zip(w, self.w[i], strict=True)]
        return c, w

    def impose(self, c, w, val):
        """Impose c + w . t = val: False if inconsistent, else True (the space may not change)."""
        piv = next((k for k, a in enumerate(w) if a), None)
        if piv is None:
            return c == val
        a0 = (val - c) / w[piv]
        sub = [-a / w[piv] for a in w]
        for i in range(len(self.c)):
            wi = self.w[i]
            f = wi[piv]
            if f:
                self.c[i] += f * a0
                self.w[i] = tuple(x + f * s for k, (x, s) in enumerate(zip(wi, sub, strict=True))
                                  if k != piv)
            else:
                self.w[i] = wi[:piv] + wi[piv + 1:]
        return True

    def point(self, t=None):
        """p at parameters t (default 0)."""
        t = t or [Fr(0)] * self.dim
        return [c + sum(a * b for a, b in zip(w, t, strict=True))
                for c, w in zip(self.c[self.n:self.n + self.d], self.w[self.n:self.n + self.d],
                                strict=True)]

    def directions(self):
        return [tuple(self.w[self.n + i][k] for i in range(self.d)) for k in range(self.dim)]

    def cone_empty(self):
        """True if {t : c_k + w_k . t >= 0 for the tracked inequalities} is empty, with an exact
        Farkas certificate (lambda >= 0, sum lambda w = 0, sum lambda c < 0); False otherwise
        (also when the float LP is unsure: the pruning stays sound)."""
        cs, ws = self.c[self.n + self.d:], self.w[self.n + self.d:]
        if not cs:
            return False
        if not self.dim:
            return any(c < 0 for c in cs)
        if all(c >= 0 for c in cs):                  # t = 0 is in the cone
            return False
        if any(c < 0 and not any(w) for c, w in zip(cs, ws, strict=True)):
            return True
        nz = [w for w in ws if any(w)]
        if rank(nz, self.dim) == len(nz):            # independent: all can be made = 0
            return False
        import numpy as np
        from scipy.optimize import linprog

        A = -np.array([[float(x) for x in w] for w in ws])
        b = np.array([float(c) for c in cs])
        res = linprog(np.zeros(self.dim), A_ub=A, b_ub=b, bounds=[(None, None)] * self.dim,
                      method="highs")
        if res.status != 2:
            return False
        # exact certificate on the support of the float dual
        far = linprog(np.zeros(len(cs)), A_eq=np.vstack([A.T, b[None, :]]),
                      b_eq=np.r_[np.zeros(self.dim), -1.0], bounds=[(0, None)] * len(cs),
                      method="highs")
        if far.status != 0:
            return False
        sup = [k for k in range(len(cs)) if far.x[k] > 1e-9]
        rows = [[ws[k][j] for k in sup] for j in range(self.dim)]
        for lam in nullspace(rows, len(sup)):
            if all(x <= 0 for x in lam):
                lam = [-x for x in lam]
            val = sum(x * cs[k] for x, k in zip(lam, sup, strict=True))
            if all(x >= 0 for x in lam) and val < 0:
                return True
        return False

    def key(self):
        dirs, piv = _rref(self.directions(), self.d)
        p0 = self.point()
        for r, pc in zip(dirs, piv, strict=True):
            if p0[pc]:
                f = p0[pc]
                p0 = [a - f * b for a, b in zip(p0, r, strict=True)]
        return tuple(dirs), tuple(p0)

    def contains(self, other):
        """other is a subspace of self (as affine spaces)."""
        dirs, _ = _rref(self.directions(), self.d)
        for v in other.directions():
            if len(_rref(dirs + [v], self.d)[0]) > len(dirs):
                return False
        p, q = other.point(), self.point()
        diff = [a - b for a, b in zip(p, q, strict=True)]
        return len(_rref(dirs + [diff], self.d)[0]) == len(dirs)


def _real(rho):
    return rho == conj(rho)


def _sm_values(rho, tgt):
    vals = {v for (r, v) in tgt if r == rho}
    if _real(rho):
        vals |= {-v for v in vals} | {Fr(0)}
    return sorted(vals)


def _fkey(rho, c, w, m):
    """Canonical (function, contribution) of an item with y = c + w . t: real irreps identify y
    with -y (contribution sign flips); y = 0 identically contributes nothing (None)."""
    if _real(rho):
        if not c and not any(w):
            return None, 0
        n = (-c, tuple(-a for a in w))
        if n > (c, w):
            return n, -m
    return (c, w), m


def hypercharges(its, tgt, d, linear=True, limit=None, ineq=(), log=None):
    """Every affine subspace of hypercharges p (Y = p . x) whose net content is exactly tgt.

    Complete: in a solution every item either sits at a Standard-Model value of its type (or at
    Y = 0 for a real SU(3) x SU(2) irrep), or lies in a zero-sum block, which then contains an item
    of opposite contribution with the same Y. The search branches over these equalities ("roles"),
    intersects the affine subspaces exactly, and, when every item already has a role satisfied
    identically, checks the content as functions on the subspace (exact: blocks are equal linear
    functions). A failing block must merge with an SM value or with another block, so the search
    branches on that. A passing subspace is a solution at every one of its points (merging
    zero-sum blocks with each other or with SM values changes nothing). Returns
    ([Space], number of nodes)."""
    groups = defaultdict(list)
    for i, (rho, _, _) in enumerate(its):
        groups[rho].append(i)
    if any(r not in groups for r, _ in tgt):
        return [], 0
    S0 = Space(its, d, ineq)
    if linear:  # first moments: sum_i m_i y_i over each irrep type equals that of the target
        for rho, idx in groups.items():
            c, w = S0.lin([(i, its[i][2]) for i in idx])
            val = sum(m * v for (r, v), m in tgt.items() if r == rho)
            if not S0.impose(c, w, val):
                return [], 0
    tv = {rho: _sm_values(rho, tgt) for rho in groups}
    sols, seen, nodes = [], set(), [0]

    def table(S):
        """{rho: {function: [(i, contribution)]}}."""
        out = {}
        for rho, idx in groups.items():
            b = defaultdict(list)
            for i in idx:
                k, m = _fkey(rho, S.c[i], S.w[i], its[i][2])
                if k is not None:
                    b[k].append((i, m))
            out[rho] = b
        return out

    def eq_opts(S, i, partners_only):
        """y_i = +-y_j for the other items j of the group: with partners_only, only the
        equalities that give opposite contributions (y_i = y_j for opposite signs of m, and for
        real irreps y_i = -y_j for equal signs)."""
        rho, _, m = its[i]
        out = []
        for j in groups[rho]:
            if j == i:
                continue
            if partners_only:
                same = (m > 0) == (its[j][2] > 0)
                sgns = ((-1,) if _real(rho) else ()) if same else (1,)
            else:
                sgns = (1, -1) if _real(rho) else (1,)
            for sgn in sgns:
                cc = S.c[i] - sgn * S.c[j]
                ww = tuple(a - sgn * b for a, b in zip(S.w[i], S.w[j], strict=True))
                if any(ww) or cc == 0:
                    out.append((cc, ww, Fr(0)))
        return out

    def val_opts(S, i):
        rho = its[i][0]
        return [(S.c[i], S.w[i], v) for v in tv[rho]]

    def consistent(S, c, w, v):
        return any(w) or c == v

    def branch_points(S, tab):
        """The unresolved structure with the fewest options: [(c, w, value)], or None if every
        block is resolved (a solution). Groups are visited from the smallest; exact option lists
        are only built when the crude bound (group size + SM values) can beat the best so far."""
        best = None
        order = sorted(tab, key=lambda r: len(groups[r]))
        for rho in order:
            b = tab[rho]
            real = _real(rho)
            crude = 2 * len(groups[rho]) + len(tv[rho]) + 2
            for f, mem in b.items():
                tot = sum(m for _, m in mem)
                if not any(f[1]):
                    want = tgt.get((rho, f[0]), 0)
                    if tot == want:
                        continue
                elif any(m > 0 for _, m in mem) and any(m < 0 for _, m in mem):
                    continue
                if best is not None and len(best) <= 1:
                    return best
                if best is not None and crude >= len(best):
                    if best is not None:
                        break
                if not any(f[1]):
                    need = 1 if want > tot else -1
                    opts = []
                    for j in groups[rho]:
                        if not any(S.w[j]):
                            continue
                        mj = its[j][2]
                        for sg in ((1, -1) if real else (1,)):
                            if (mj * sg > 0) == (need > 0):
                                opts.append((S.c[j], S.w[j], sg * f[0]))
                else:
                    i = mem[0][0]
                    opts = [o for o in val_opts(S, i) + eq_opts(S, i, True) if consistent(S, *o)]
                if best is None or len(opts) < len(best):
                    best = opts
        if best is not None:
            return best
        for (rho, v) in tgt:
            if (v, tuple(Fr(0) for _ in range(S.dim))) not in tab[rho]:
                opts = []
                for j in groups[rho]:
                    if any(S.w[j]):
                        for u in ((v, -v) if _real(rho) else (v,)):
                            opts.append((S.c[j], S.w[j], u))
                return opts
        return None

    def rec(S):
        if limit and nodes[0] > limit:
            raise RuntimeError("node limit")
        k = S.key()
        if k in seen:
            return
        seen.add(k)
        nodes[0] += 1
        if log and nodes[0] % log == 0:
            print("      nodes", nodes[0], "solutions", len(sols), "dim", S.dim, flush=True)
        if S.cone_empty():
            return
        tab = table(S)
        # prune: a constant block can only change by absorbing non-constant items of its group
        for rho, b in tab.items():
            free = sum(abs(m) for f, mem in b.items() if any(f[1]) for _, m in mem)
            for f, mem in b.items():
                if not any(f[1]):
                    s_ = sum(m for _, m in mem)
                    if abs(tgt.get((rho, f[0]), 0) - s_) > free:
                        return
        best = branch_points(S, tab)
        if best is None:
            sols.append(S)
            return
        for c, w, v in best:
            T = S.copy()
            if T.impose(c, list(w), v):
                rec(T)

    rec(S0)
    return sols, nodes[0]


def maximal(sols):
    """Drop the solution subspaces contained in another one."""
    out = []
    for S in sorted(sols, key=lambda s: -s.dim):
        if not any(T.contains(S) for T in out):
            out.append(S)
    return out


def commutant_group(model, emb):
    """Simple roots (chains) of H, the roots of G orthogonal to alpha, beta, gamma: the
    non-abelian part of the commutant of SU(3) x SU(2) in G."""
    hr = [r for r in model.roots if all(model.ip(r, v) == 0 for v in emb)]
    return [model.chain(c) for c in model.factors(hr)] if hr else []


def dominance(model, emb, basis):
    """Inequality forms <Y, sigma> >= 0 (sigma: simple roots of H) in the coordinates p of
    Y = sum p_j basis_j. W(H) fixes alpha, beta, gamma and permutes the spectrum, so every
    hypercharge is W(H)-conjugate to one satisfying them."""
    return [tuple(model.ip(b, s) for b in basis) for ch in commutant_group(model, emb) for s in ch]


# ------------------------------------------------------------------ the vacuum bound


def y_vector(basis, p):
    """Y as a 22-vector from its coordinates p in the commutant basis."""
    return tuple(sum(pk * b[i] for pk, b in zip(p, basis, strict=True))
                 for i in range(len(basis[0])))


def candidates(model, emb, y):
    """Massless field weights that are SU(3) x SU(2) singlets with Y = 0 (the only directions a
    vev keeping SU(3) x SU(2) x U(1)_Y may use; every irrep here is minuscule, so a weight
    orthogonal to the SM roots is an invariant)."""
    return [q for q in model.fields
            if all(model.ip(q, v) == 0 for v in emb) and model.ip(q, y) == 0]


def stabiliser(model, emb, S):
    """(size of the factor containing colour, of the one containing weak, number of U(1)s,
    sorted factor sizes) of the subgroup of G fixing every weight in S."""
    ub = [r for r in model.roots if all(model.ip(r, q) == 0 for q in S)]
    comps = model.factors(ub) if ub else []
    rk = sum(rank(c, model.n) for c in comps)
    u1 = model.n - rank([model.gvec(q) for q in S], model.n) - rk if S else model.n - rk
    cf = next(len(c) for c in comps if emb[0] in c)
    wf = next(len(c) for c in comps if emb[2] in c)
    return cf, wf, u1, tuple(sorted(len(c) for c in comps))


def d_flat_support(model, cands, fi):
    """D-flatness of single-weight vevs: w >= 0 with sum_c w_c c = -fi (as 22-vectors; fi = L
    for an anomalous model, 0 otherwise). Returns (feasible, allowed, certificate):
    allowed = the candidates some D-flat configuration switches on (max support LP), and an exact
    Farkas vector h with <h, c> >= 0 on every candidate, > 0 on the forced ones (and
    <h, fi> > 0 when the FI term cannot be cancelled at all)."""
    import numpy as np
    from scipy.optimize import linprog

    n = len(cands)
    G = (np.array([[float(x) for x in model.gvec(c)] for c in cands]).T if n
         else np.zeros((model.n, 0)))
    rhs = -np.array([float(x) for x in model.gvec(fi)]) if fi is not None else np.zeros(model.n)
    lp = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]),
                 b_ub=np.zeros(n), A_eq=np.hstack([G, np.zeros_like(G)]), b_eq=rhs,
                 bounds=[(0, 1e4)] * n + [(0, 1)] * n, method="highs")
    if lp.status != 0:
        return False, [], _certificate(model, cands, list(range(n)), fi)
    alive = [i for i in range(n) if lp.x[n + i] > 0.5]
    forced = [i for i in range(n) if i not in alive]
    h = _certificate(model, cands, forced, None) if forced else None
    return True, [cands[i] for i in alive], h


def _certificate(model, cands, forced, fi):
    """Exact Farkas vector h: <h, c> = 0 on the candidates not in forced, > 0 on the forced ones;
    or, if fi is given, <h, c> >= 0 on every candidate and <h, fi> > 0 (the FI term cannot be
    cancelled). Found by an LP in the
    exact subspace orthogonal to the other candidates, then rounded to small rationals and
    checked exactly; None if the exact check fails."""
    import numpy as np
    from scipy.optimize import linprog

    others = [c for i, c in enumerate(cands) if i not in forced]
    K = nullspace([model.gvec(c) for c in others], model.n) if others else \
        [tuple(Fr(int(i == j)) for j in range(model.n)) for i in range(model.n)]
    if not K:
        return None
    A = np.array([[float(model.ip(cands[i], k)) for k in K] for i in forced])
    m = len(K)
    rows, rhs = [-A], [-np.ones(len(forced)) if fi is None else np.zeros(len(forced))]
    if fi is not None:
        rows.append(-np.array([[float(model.ip(fi, k)) for k in K]]))
        rhs.append(-np.ones(1))
    lp = linprog(np.zeros(m), A_ub=np.vstack(rows), b_ub=np.concatenate(rhs),
                 bounds=[(-1e4, 1e4)] * m, method="highs")
    if lp.status != 0:
        return None
    for den in (1, 6, 60, 840, 27720, 10 ** 6):
        t = [Fr(x).limit_denominator(den) for x in lp.x]
        h = tuple(sum(tk * k[i] for tk, k in zip(t, K, strict=True)) for i in range(model.n))
        vals = [model.ip(h, c) for c in cands]
        if min(vals) >= 0 and (fi is not None or all(vals[i] > 0 for i in forced)) and \
                (fi is None or model.ip(h, fi) > 0):
            return h
    return None


# ------------------------------------------------------------------ the face decomposition


def _inverse(m):
    """Inverse of a square Fraction matrix (Gauss-Jordan)."""
    n = len(m)
    a = [list(r) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(k for k in range(c, n) if a[k][c])
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for k in range(n):
            if k != c and a[k][c]:
                f = a[k][c]
                a[k] = [x - f * y for x, y in zip(a[k], a[c], strict=True)]
    return [r[n:] for r in a]


class Frame:
    """The basis B = (alpha, beta, gamma, simple roots of H, centre) of the Cartan, its dual basis
    omega (<omega_k, B_l> = delta_kl) and, for every field q, kappa(q) = (<q, omega_l>) (so that
    q = sum_l kappa_l B_l) and its SU(3) x SU(2) labels. A hypercharge is Y = sum_l y_l omega_l
    with y = 0 on alpha, beta, gamma; then <q, Y> = sum_l y_l kappa_l(q) and <Y, sigma> = y_sigma
    for a simple root sigma of H: the dominant chamber of W(H) is y_sigma >= 0."""

    def __init__(self, model, emb):
        self.model, self.emb = model, emb
        self.simple = [s for ch in commutant_group(model, emb) for s in ch]
        cen = nullspace([model.gvec(v) for v in (*emb, *self.simple)], model.n)
        self.B = list(emb) + self.simple + list(cen)
        gram = [[model.ip(a, b) for b in self.B] for a in self.B]
        gi = _inverse(gram)                     # omega_k = sum_l gi[k][l] B_l
        self.omega = [tuple(sum(gi[k][j] * self.B[j][i] for j in range(len(self.B)))
                            for i in range(model.n)) for k in range(len(self.B))]
        self.ns = len(self.simple)
        self.kappa, self.labels = [], []
        for q in model.fields:
            g = model.gvec(q)
            self.kappa.append(tuple(sum(a * b for a, b in zip(g, w, strict=True) if a and b)
                                    for w in self.omega))
            self.labels.append(tuple(int(model.ip(q, v)) for v in emb))

    def items(self, free):
        """Items for the face where y_sigma = 0 except on the simple roots `free` (indices into
        H's simple roots): coordinates (y on free roots, then the centre)."""
        coords = [3 + i for i in free] + list(range(3 + self.ns, len(self.B)))
        groups = defaultdict(Counter)
        for k, lab in zip(self.kappa, self.labels, strict=True):
            groups[tuple(k[c] for c in coords)][lab] += 1
        net = Counter()
        for x, w in groups.items():
            for rho, m in decompose(w).items():
                net[rho, x] += m
                net[conj(rho), neg(x)] -= m
        out = []
        for (rho, x), m in net.items():
            if m and max((rho, x), (conj(rho), neg(x))) == (rho, x):
                out.append((rho, x, m))
        ineq = [tuple(Fr(int(j == i)) for j in range(len(coords))) for i in range(len(free))]
        return coords, out, ineq

    def y(self, coords, p):
        """Y (22-vector) from face coordinates."""
        return tuple(sum(pk * self.omega[c][i] for pk, c in zip(p, coords, strict=True))
                     for i in range(self.model.n))
