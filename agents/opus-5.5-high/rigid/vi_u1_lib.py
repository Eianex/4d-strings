# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
# exact hypercharge search + SM-singlet stabilizer analysis for rigid Z6-II vacua (scratch)
import functools
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

R = __import__('pathlib').Path(__file__).resolve().parents[3].as_posix()
sys.path.insert(0, R + '/tests')
sys.path.insert(0, R + '/src')
import test_rigid_class_vi_sm as T  # noqa: E402

_neg, _add, _sub = T._neg, T._add, T._sub


@functools.cache
def model(a):
    import sympy as sp

    import test_rigid_block_rules as br  # noqa: F401
    import test_rigid_non_chiral as rn
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = rn._rigid_model()
    b1, g1 = invariant_basis(sh, 1)
    left = b1[:, :24]
    phases = PhaseVertices(sh, sp.Matrix([a]) * left / 6)
    fields, verts, mult = {}, {}, Counter()
    for k in range(1, 6):
        for v in phases.matter_vertices(k):
            q = tuple(map(T._fr, sp.Matrix([v.left]) * sh.form[:24, :24] * left.T))
            mult[q] += 1
            fields[q], verts[q] = (k, tuple(map(T._fr, v.scalar_h))), v
    g = g1.inv()
    gi = [[T._fr(g[i, j]) for j in range(22)] for i in range(22)]
    e = sp.eye(27)
    proj = left * ORTHO
    pos = [tuple(map(T._fr, proj * (e.row(i) - e.row(j)).T)) for i, j in roots_orthogonal(m.ku, m.kw)]
    return sorted(fields), fields, gi, set(pos) | {_neg(r) for r in pos}, verts, mult


def ipf(gi):
    @functools.lru_cache(maxsize=None)
    def g(x):
        return tuple(sum(x[i] * gi[i][j] for i in range(22) if x[i]) for j in range(22))

    def ip(x, y):
        xg = g(tuple(x))
        return sum(a * b for a, b in zip(xg, y) if a and b)
    return ip


def nullspace(rows, n=22):
    """Rational basis of {y : r . y = 0 for r in rows}."""
    rows = [list(r) for r in rows]
    piv = []
    M = []
    for r in rows:
        r = list(r)
        for (pc, pr) in zip(piv, M):
            if r[pc]:
                f = r[pc]
                r = [a - f * b for a, b in zip(r, pr)]
        nz = next((i for i in range(n) if r[i]), None)
        if nz is None:
            continue
        f = r[nz]
        r = [a / f for a in r]
        M = [[a - row[nz] * b for a, b in zip(row, r)] for row in M]
        M.append(r)
        piv.append(nz)
    free = [i for i in range(n) if i not in piv]
    basis = []
    for fcol in free:
        y = [Fr(0)] * n
        y[fcol] = Fr(1)
        for pc, pr in zip(piv, M):
            y[pc] = -pr[fcol]
        basis.append(tuple(y))
    return basis


def chain_of(comp, ip):
    for s in itertools.count():
        g = tuple(Fr((7 + s)**i % (101 + 2 * s) + i, 1 + s * i) for i in range(22))
        if all(sum(a * b for a, b in zip(r, g)) for r in comp):
            break
    posr = [r for r in comp if sum(a * b for a, b in zip(r, g)) > 0]
    if len(posr) == 1:
        return posr
    sp_ = set(posr)
    simple = [r for r in posr if not any(_sub(r, x) in sp_ for x in posr)]
    chain = [next(x for x in simple if sum(ip(x, y) != 0 for y in simple if y != x) == 1)]
    while len(chain) < len(simple):
        chain.append(next(y for y in simple if y not in chain and ip(chain[-1], y) != 0))
    return chain


class Vac:
    def __init__(self, a, sup):
        qs, info, gi, roots, verts, _ = model(a)
        self.a, self.qs, self.info, self.gi, self.roots, self.verts = a, qs, info, gi, roots, verts
        self.ip = ipf(gi)
        self.vev = [qs[i] for i in sup]
        self.ub = frozenset(r for r in roots if all(self.ip(r, v) == 0 for v in self.vev))
        self.comps = T._factors(self.ub)
        self.chains = [chain_of(c, self.ip) for c in self.comps]
        self.ns = [len(ch) + 1 for ch in self.chains]
        self.fields = [q for q in qs if q not in self.vev]
        self.rank = 22 - len(self.vev)

    def ewt(self, q, f):
        """e-components of the weight of q under factor f (SU(n))."""
        ch = self.chains[f]
        n = len(ch) + 1
        a = [self.ip(q, x) for x in ch]
        tot = sum((i + 1) * a[i] for i in range(n - 1)) / n
        return tuple(sum(a[i:]) - tot for i in range(n))

    def embeddings(self):
        """(name, colour roots (s1, s2), L roots list)."""
        out = []
        for fc, ch in enumerate(self.chains):
            n = len(ch) + 1
            if n < 3:
                continue
            col = (ch[0], ch[1])
            ls = []
            if n >= 5:
                ls.append((f'{fc}w', ch[3]))
            for f2, ch2 in enumerate(self.chains):
                if f2 != fc:
                    ls.append((f'{f2}', ch2[0]))
            for nm, r in ls:
                out.append((f'c{fc}-L{nm}', col, [r]))
            for (n1, r1), (n2, r2) in itertools.combinations(ls, 2):
                if n1.rstrip('w') != n2.rstrip('w'):
                    out.append((f'c{fc}-L{n1}+{n2}', col, [r1, r2]))
        return out


# ---------- exact affine-subspace search ----------
class Aff:
    def __init__(self, d):
        self.d, self.rows, self.piv = d, [], []

    def reduce(self, x):
        x = list(x)
        val = Fr(0)
        for (r, c), p in zip(self.rows, self.piv):
            if x[p]:
                f = x[p]
                x = [a - f * b for a, b in zip(x, r)]
                val += f * c
        return x, val

    def value(self, x):
        r, v = self.reduce(x)
        return v if not any(r) else None

    def add(self, x, c):
        r, v = self.reduce(x)
        if not any(r):
            return v == c
        p = next(i for i in range(self.d) if r[i])
        f = r[p]
        r = [a / f for a in r]
        cc = (c - v) / f
        nrows = []
        for (rr, c2) in self.rows:
            if rr[p]:
                g = rr[p]
                rr = [a - g * b for a, b in zip(rr, r)]
                c2 = c2 - g * cc
            nrows.append((rr, c2))
        self.rows = nrows + [(r, cc)]
        self.piv = self.piv + [p]
        return True

    def copy(self):
        o = Aff(self.d)
        o.rows, o.piv = list(self.rows), list(self.piv)
        return o

    def point(self):
        p = [Fr(0)] * self.d
        for (r, c), pv in zip(self.rows, self.piv):
            p[pv] = c
        return p

    def key(self):
        return tuple(sorted((tuple(r), c) for r, c in self.rows))

    def free_dirs(self):
        return [tuple(x) for x in nullspace([r for r, _ in self.rows], self.d)]


TRI = {(1, 0), (-1, 1), (0, -1)}
ATRI = {(0, 1), (1, -1), (-1, 0)}
h = Fr(1, 2)


def targets(n):
    """4 targets: sign x colour orientation; {(d1, d2, t, y): count}."""
    outs = []
    for flip in (False,):  # the colour-flipped targets are those of -Y
        tri, atri = (ATRI, TRI) if flip else (TRI, ATRI)
        base = Counter()
        for c in tri:
            for t in (h, -h):
                base[c + (t, Fr(1, 6))] += n
        for c in atri:
            base[c + (Fr(0), Fr(-2, 3))] += n
            base[c + (Fr(0), Fr(1, 3))] += n
        for t in (h, -h):
            base[(0, 0, t, -h)] += n
        base[(0, 0, Fr(0), Fr(1))] += n
        outs.append(dict(base))
        outs.append({(-a, -b, -t, -y): m for (a, b, t, y), m in base.items()})
    return outs


def net_content(states, p):
    cnt = Counter()
    for (tau, x), m in states:
        y = sum(a * b for a, b in zip(x, p))
        key = tau + (y,)
        cnt[key] += m
    net = Counter()
    for k, m in cnt.items():
        net[k] += m
        net[(-k[0], -k[1], -k[2], -k[3])] -= m
    return {k: m for k, m in net.items() if m > 0 and any(k)}


def hyper_search(V, col, lroots, extra_rows=()):
    """All affine families of Y in the commutant giving exactly n SM families for some n>=1.
    Returns (basis, list of (Aff, n, target index))."""
    ip = V.ip
    vg = [[sum(v[i] * V.gi[i][j] for i in range(22)) for j in range(22)] for v in V.vev]
    rg = [[sum(r[i] * V.gi[i][j] for i in range(22)) for j in range(22)] for r in list(col) + list(lroots)]
    basis = nullspace(vg + rg + [list(r) for r in extra_rows])
    d = len(basis)
    raw = Counter()
    for q in V.fields:
        tau = (int(ip(q, col[0])), int(ip(q, col[1])), sum(ip(q, r) for r in lroots) / 2)
        x = tuple(ip(q, b) for b in basis)
        raw[tau, x] += 1
    net = Counter()
    for (tau, x), m in raw.items():
        net[tau, x] += m
        net[(-tau[0], -tau[1], -tau[2]), _neg(x)] -= m
    states = [(k, m) for k, m in net.items() if m > 0]
    states = [s for s in states if any(s[0][0]) or any(s[0][1])]  # drop SM singlets with Y = 0 identically
    # SM-type allowed values
    results = []
    seen = set()
    for ti, tg0 in enumerate(targets(1)):
        allowed = defaultdict(set)
        for (a, b, t, y) in tg0:
            allowed[(a, b, t)].add(y)
        A = Aff(d)
        ok = True
        for f in ('1', 't2', 'd2'):
            vec = [Fr(0)] * d
            for ((tau, x), m) in states:
                w = {'1': 1, 't2': tau[2] ** 2, 'd2': tau[0] ** 2}[f]
                for i in range(d):
                    vec[i] += m * w * x[i]
            ok &= A.add(vec, Fr(0))
        if not ok:
            continue
        bytau = defaultdict(list)
        for i, ((tau, x), m) in enumerate(states):
            bytau[tau].append(i)

        def options(i, A):
            (tau, x), m = states[i]
            opts = [(x, y) for y in allowed.get(tau, ())]
            if tau == (0, 0, 0):
                opts.append((x, Fr(0)))
            for j in bytau.get((-tau[0], -tau[1], -tau[2]), []):
                opts.append((tuple(a + b for a, b in zip(x, states[j][0][1])), Fr(0)))
            return opts

        def feasible(A):
            vals = [A.value(s[0][1]) for s in states]
            for i, ((tau, x), m) in enumerate(states):
                v = vals[i]
                if v is None:
                    continue
                if v in allowed.get(tau, ()) or (tau == (0, 0, 0) and v == 0):
                    continue
                if any(vals[j] is None or vals[j] == -v for j in bytau.get((-tau[0], -tau[1], -tau[2]), [])):
                    continue
                return None
            return vals

        visited = set()

        def check(A):
            p = A.point()
            fd = A.free_dirs()
            for k, f in enumerate(fd):
                c = Fr(1000003 + 7919 * k, 997)
                p = [a + c * b for a, b in zip(p, f)]
            nc = net_content(states, p)
            for n in range(1, 13):
                if nc == targets(n)[ti]:
                    results.append((A, n, ti, p))
                    return

        def rec(A):
            k = A.key()
            if k in visited:
                return
            visited.add(k)
            vals = feasible(A)
            if vals is None:
                return
            und = [i for i, v in enumerate(vals) if v is None]
            if not und:
                check(A)
                return
            shrink = {}
            hard = []
            for i in und:
                opts = []
                trivial = False
                for x, c in options(i, A):
                    r, v = A.reduce(x)
                    if not any(r):
                        trivial = trivial or v == c
                    else:
                        opts.append((x, c))
                shrink[i] = opts
                if not trivial:
                    hard.append(i)
            if hard:
                best = min(hard, key=lambda i: len(shrink[i]))
                todo = [best]
            else:
                check(A)
                todo = und
            for i in todo:
                for x, c in shrink[i]:
                    B = A.copy()
                    if B.add(x, c):
                        rec(B)

        rec(A)
    return basis, states, results


def describe(V, basis, p):
    """Y as: diag entries per SU(n) factor (n>2), T3 coefficients of SU(2) factors, and the U(1) remainder."""
    y = [sum(pk * b[i] for pk, b in zip(p, basis)) for i in range(22)]
    y = tuple(y)
    out = []
    rest = list(y)
    for ch in V.chains:
        n = len(ch) + 1
        diffs = [V.ip(y, r) for r in ch]
        if n == 2:
            out.append(('T3', diffs[0]))
            continue
        # Y_i - Y_{i+1} = diffs[i], sum Y_i = 0
        d0 = [Fr(0)]
        for dd in diffs:
            d0.append(d0[-1] - dd)
        m = sum(d0) / n
        out.append(tuple(x - m for x in d0))
    # U(1) remainder: is y in the span of unbroken roots?
    rows = [list(r) for c in V.comps for r in c]
    gy = [sum(y[i] * V.gi[i][j] for i in range(22)) for j in range(22)]
    # remainder charge vector: y minus its projection on root span -> report whether zero
    ns = nullspace([[sum(r[i] * V.gi[i][j] for i in range(22)) for j in range(22)] for r in rows] + [list(v) for v in []])
    return out, y


def cartan_basis(V):
    """Rational basis of the unbroken Cartan (orthogonal complement of the vev span)."""
    vg = [[sum(v[i] * V.gi[i][j] for i in range(22)) for j in range(22)] for v in V.vev]
    return nullspace(vg)


def rank_of(vecs):
    return 22 - len(nullspace([list(v) for v in vecs])) if vecs else 0


def stab_roots(V, qs):
    return frozenset(r for r in V.ub if all(V.ip(r, q) == 0 for q in qs))


def sm_roots(col, lroots):
    s1, s2 = col
    c = [s1, s2, _add(s1, s2)]
    return set(c) | {_neg(x) for x in c}, set(lroots) | {_neg(x) for x in lroots}


def d_allowed(V, cands):
    """Candidates that can be nonzero in a D-flat combination (sum w pi(c) = 0, w >= 0), plus exact
    Farkas certificates h (Cartan vector) for the rest: <h, c> >= 0 on all candidates, > 0 on the forced ones."""
    import numpy as np
    from scipy.optimize import linprog
    if not cands:
        return [], []
    H = cartan_basis(V)
    M = np.array([[float(V.ip(c, hb)) for c in cands] for hb in H])
    n = len(cands)
    # variables (w, s): max sum s, s <= w, 0 <= s <= 1, w >= 0 (a cone: every coordinate that can be
    # positive reaches s = 1 in one optimum)
    A_eq = np.hstack([M, np.zeros_like(M)])
    A_ub = np.hstack([-np.eye(n), np.eye(n)])
    res = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=A_ub, b_ub=np.zeros(n), A_eq=A_eq,
                  b_eq=np.zeros(len(H)), bounds=[(0, 1e4)] * n + [(0, 1)] * n, method='highs')
    sup = [i for i in range(n) if res.x[n + i] > 0.5]
    forced = [i for i in range(n) if i not in sup]
    certs = []
    if forced:
        # find h = sum t_k H_k with <h, c> >= 0 all, sum over forced >= 1
        A_ub = -M.T
        b_ub = np.zeros(n)
        A_ub = np.vstack([A_ub, -M[:, forced].sum(1)])
        b_ub = np.r_[b_ub, -1]
        r2 = linprog(np.zeros(len(H)), A_ub=A_ub, b_ub=b_ub, bounds=[(-1e3, 1e3)] * len(H), method='highs')
        assert r2.status == 0, r2.message
        for den in (12, 60, 1000, 10**5, 10**7):
            t = [Fr(x).limit_denominator(den) for x in r2.x]
            h = tuple(sum(tk * hb[i] for tk, hb in zip(t, H)) for i in range(22))
            vals = [V.ip(h, c) for c in cands]
            if all(v >= 0 for v in vals) and all(vals[i] > 0 for i in forced):
                certs.append(h)
                break
        else:
            certs.append(None)  # no exact certificate found: the forced set is float-only
    return [cands[i] for i in sup], certs


def obstruction(V, col, lroots, yvec):
    """SM-singlet, Y=0 non-vev fields; D-allowed subset; stabilizer of both."""
    smc, sml = sm_roots(col, lroots)
    smr = smc | sml
    cands = [q for q in V.fields if all(V.ip(q, r) == 0 for r in smr) and V.ip(q, yvec) == 0]
    key = (id(V), tuple(col), tuple(lroots), frozenset(cands))
    if key in _OBS:
        return _OBS[key]
    allowed, certs = d_allowed(V, cands)
    out = {}
    for nm, S in (('all', cands), ('D', allowed)):
        st = stab_roots(V, S)
        comps = T._factors(st)
        cart = V.rank - rank_of_proj(V, S)
        cf = next(c for c in comps if col[0] in c)
        lf = next(c for c in comps if lroots[0] in c)
        out[nm] = dict(n=len(S), comps=sorted(len(c) for c in comps), colour=len(cf), weak=len(lf), cartan=cart,
                       nonab_rank=sum(len(chain_of(c, V.ip)) for c in comps))
    _OBS[key] = (cands, allowed, certs, out)
    return _OBS[key]


_OBS = {}


def rank_of_proj(V, S):
    H = cartan_basis(V)
    rows = [[V.ip(c, hb) for hb in H] for c in S]
    if not rows:
        return 0
    return len(H) - len(nullspace(rows, len(H)))


def u1_part(V, y):
    """(|y|^2, |root-span part of y|^2): the difference is the norm of the U(1) admixture."""
    rts = [r for ch in V.chains for r in ch]
    # Gram of simple roots
    Gm = [[V.ip(a, b) for b in rts] for a in rts]
    rhs = [V.ip(a, y) for a in rts]
    # solve Gm c = rhs (exact)
    n = len(rts)
    M = [row[:] + [r] for row, r in zip(Gm, rhs)]
    for i in range(n):
        p = next(k for k in range(i, n) if M[k][i])
        M[i], M[p] = M[p], M[i]
        f = M[i][i]
        M[i] = [x / f for x in M[i]]
        for k in range(n):
            if k != i and M[k][i]:
                g = M[k][i]
                M[k] = [a - g * b for a, b in zip(M[k], M[i])]
    c = [M[i][n] for i in range(n)]
    return V.ip(y, y), sum(ci * r for ci, r in zip(c, rhs))
