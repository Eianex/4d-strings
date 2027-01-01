# ruff: noqa: E501, E731, E741, N803, N806
"""build-weakthree: the direction in which the weak SU(3) of string 73 becomes SU(2) (report build-weakthree.md; needs local/twelve_*_8.pkl of build_twelve.py)

flat NUMBER:PLACE N SECONDS : least sets with D = 0, F = 0 up to six fields, the weak SU(3) broken and the wanted masses; N sets
whole NUMBER:PLACE KINDS SECONDS OFF CHARGES : one set that gives mass to every extra pair of KINDS (products up to four or five), breaks the weak SU(3) and CHARGES of the left U(1); OFF = fields kept off
choices NUMBER:PLACE KINDS SECONDS CHARGES ORDERS SHOW : every way of giving mass to all the extra pairs of KINDS, one product per pair: can it have D = F = 0?
vacuum NUMBER:PLACE FIELDS CHARGES : one direction with those fields on (completed to D = F = 0): light content, up, bottom and tau matrices, sizes, alignment of the breakers
odd NUMBER:PLACE     : table of the couplings of the odd scalars (first time, before vacuum; build_onetest12.py and what it reads in local/onetest)
survey NUMBER:PLACE FIRST STEP HOLD : one direction for each way of giving mass to the extra Q, u, e, with the odd scalars held (HOLD = 0) or not (no)
grow NUMBER:PLACE CORE SECONDS HOLD SEED : from one of those ways, mass for as many extra pairs of d and L as possible
signs NUMBER:PLACE SET SET ... : one-loop mass^2 of the scalars that stay light there
eaten NUMBER:PLACE SET SET ... : the doublet pair that the breaking takes, and its partners d
twin NUMBER:PLACE ... : every scalar that feels our forces against the fermion with the same hidden charges and labels
third NUMBER:PLACE KIND : products of four and five fields that join the extra pairs of KIND, and the best rank they allow
fields NUMBER:PLACE  : neutral scalars by box, plane and forces; mass products of the extra pairs with one of them
"""
import collections
import itertools
import sys

import build_ten as T10
import build_twelve as W
import numpy as np
from build_nolock import KIND

C = collections.Counter
ONE = np.array([0] * 6 + [12] * 3)


def moves():
    """labels (E6 part, in twelfths) of the roots that the supercurrent adds in each plane when the picture goes up; order twelve: weights equal to the exponents"""
    _, _, _, _, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / 12
    v = np.array([1, 7, -8]) / 12
    out = []
    for i in range(3):
        ok = [r for r in r6 if abs((q := r @ x - v[i]) - round(q)) < 1e-6]
        out.append(np.round(12 * np.array(ok) @ S.T).astype(int))
    return out


def reach(most=3):
    """{number of moves in planes (1, 2, 3): set of sums of the E6 labels}"""
    M, out = moves(), {(0, 0, 0): {(0,) * 6}}
    for _ in range(most):
        for n, s in list(out.items()):
            if sum(n) < most:
                for i in range(3):
                    k = tuple(a + (b == i) for b, a in enumerate(n))
                    out.setdefault(k, set()).update(tuple((np.array(x) + m).tolist()) for x in s for m in M[i])
    return out


class Str:
    """chiral fields of string NUMBER:PLACE in even boxes: scalars (p, z) and fermions (p, z of their chiral field), z = labels with plane sum 12"""
    def __init__(self, name):
        i, j = map(int, name.split(":"))
        self.d, self.o = W.look(W.load()[i])[j]
        o = self.o
        p, s = o.p, o.s
        self.S = np.array(p.S)
        up = np.flatnonzero(p.br[:, 6:].sum(1) == 12)
        self.p, self.z, self.box = p.b[up], p.br[up], (12 - s.out["s"][2][up, 0]) % 12
        self.idx = {int(a): b for b, a in enumerate(up)}
        fe = np.flatnonzero(p.fr[:, 6:].sum(1) == -6)
        self.fp, self.fz = p.f, p.fr + np.array([0] * 6 + [6] * 3)
        assert set(fe) <= set(np.flatnonzero(s.out["f"][2][:, 2] == 0))
        self.chir = np.isin(np.arange(len(p.f)), fe)
        self.neutral = np.array([self.idx[int(a)] for a in o.neutral if int(a) in self.idx])
        self.R = reach()
        self.key = lambda a: tuple(np.round(72 * a).astype(int).tolist())
        self.at = collections.defaultdict(list)
        for a in range(len(self.p)):
            self.at[self.key(self.p[a])].append(a)
        weak = next(r for n, r, w in s.G if (np.abs(self.S[3] @ r.T) > 1e-6).any())
        col = next(r for n, r, w in s.G if (np.abs(self.S[:2] @ r.T) > 1e-6).any())
        self.wr = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(weak) @ weak).max(1) < 1e-6]
        self.cr = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(col) @ col).max(1) < 1e-6]
        self.names = [(f"{n}@{w}" + ("weak" if r is weak else "colour" if r is col else ""), r) for n, r, w in s.G]

    def ok(self, zs):
        """product of chiral fields with labels zs (sum of p already zero): allowed by the right-moving side"""
        s = np.sum(zs, 0)
        n = (s[6:] - 12) / 12
        if (n < -1e-9).any() or (n != np.round(n)).any() or n.sum() != len(zs) - 3:
            return False
        return tuple((-s[:6]).astype(int).tolist()) in self.R.get(tuple(int(x) for x in n), ())

    def rep(self, p):
        """charges: non-zero labels under every simple force"""
        out = []
        for n, r in self.names:
            l = np.round(r @ p).astype(int)
            if l.any():
                out.append(n + "".join(f"{x:+d}" if x else "0" for x in l))
        return " ".join(out) or "single"

    def born(self, a, z):
        return f"box {a}" if a else "plane " + str(int(np.argmax(z[6:])) + 1)

    def mass(self, A, B, on):
        """{(i, j): fields phi of ON with a product f_i f_j phi}"""
        out = {}
        for i in A:
            for j in B:
                if self.chir[i] and self.chir[j]:
                    v = [a for a in on if np.abs(self.fp[i] + self.fp[j] + self.p[a]).max() < 1e-6 and self.ok([self.fz[i], self.fz[j], self.z[a]])]
                    if v:
                        out[int(i), int(j)] = v
        return out


def fields(name):
    st = Str(name)
    F = st.o.p.F
    print("neutral chiral scalars", len(st.neutral))
    c = C()
    for a in st.neutral:
        c[st.born(st.box[a], st.z[a]), st.rep(st.p[a])] += 1
    for k, v in sorted(c.items()):
        print("   ", v, *k)
    for k in KIND:
        m = st.mass(F[k], F["~" + k], st.neutral)
        print(k, "pairs: rows", [st.rep(st.fp[i]) for i in F[k]] if len(F[k]) < 7 else len(F[k]), "columns", [st.rep(st.fp[i]) for i in F["~" + k]] if len(F["~" + k]) < 7 else len(F["~" + k]))
        for (i, j), v in sorted(m.items()):
            print("     ", int(np.flatnonzero(F[k] == i)[0]), int(np.flatnonzero(F["~" + k] == j)[0]), [(int(a), st.born(st.box[a], st.z[a]), st.rep(st.p[a])) for a in v])


def terms(st, on, most=6, off=True):
    """products of up to MOST fields of ON, or of ON with exactly one field outside: {(sorted on-fields), off field or None}"""
    on, out = sorted(int(a) for a in on), []
    wp, whole_on = np.round(72 * st.p).astype(int), set(on)
    for n in range(2, most + 1):
        for s in itertools.combinations_with_replacement(on, n):
            q = wp[list(s)].sum(0)
            if n >= 3 and not q.any() and st.ok(st.z[list(s)]):
                out.append((s, None))
            if off and n < most:
                for b in st.at.get(tuple((-q).tolist()), ()):
                    if b not in whole_on and st.ok(np.vstack([st.z[list(s)], st.z[b]])):
                        out.append((s, int(b)))
    return out


def insert(st, A, B, on, most=6):
    """{(i, j): (order, fields)} least product f_i f_j phi^k with fields of ON"""
    on, out = [int(a) for a in on], {}
    fp, wp = np.round(72 * st.fp).astype(int), np.round(72 * st.p).astype(int)
    by = collections.defaultdict(list)
    for n in range(1, most - 1):
        for s in itertools.combinations_with_replacement(on, n):
            by[tuple((-wp[list(s)].sum(0)).tolist())].append(s)
    for i in A:
        for j in B:
            if st.chir[i] and st.chir[j]:
                for s in by.get(tuple((fp[i] + fp[j]).tolist()), ()):
                    if st.ok(np.vstack([st.fz[i], st.fz[j], st.z[list(s)]])):
                        out.setdefault((int(i), int(j)), (len(s) + 2, s))
    return out


def rank(A, B, m, rng=None):
    rng = rng or np.random.default_rng(0)
    M = np.zeros((len(A), len(B)))
    for a, i in enumerate(A):
        for b, j in enumerate(B):
            if (int(i), int(j)) in m:
                M[a, b] = rng.normal() * .3**(m[int(i), int(j)][0] - 3)
    return int(np.linalg.matrix_rank(M, tol=1e-9)) if M.size else 0, M


def small(st, N, most=4):
    """sets of 1, 2, 3 (MOST - 1) neutral fields that cannot be on together: a product of up to MOST fields, one of them perhaps outside"""
    N = np.array([int(a) for a in N])
    h = np.random.default_rng(3).integers(-2**40, 2**40, 33)
    wp = np.round(72 * st.p).astype(np.int64)
    ha, order = wp @ h, np.argsort(wp @ h)
    hs, bad = ha[order], set()

    def hits(sums):
        lo, hi = np.searchsorted(hs, -sums, "left"), np.searchsorted(hs, -sums, "right")
        return [(k, order[m]) for k in np.flatnonzero(hi > lo) for m in range(lo[k], hi[k])]
    for n in range(2, most):
        sub = np.array(list(itertools.combinations_with_replacement(range(len(N)), n)))
        keep = np.array([not any(tuple(sorted(set(N[list(c)].tolist()))) in bad for m in range(1, n + 1) for c in itertools.combinations(s, m)) for s in sub.tolist()]) if bad else np.ones(len(sub), bool)
        sub = N[sub[keep]]
        for k, b in hits(ha[sub].sum(1)):
            s = sub[k]
            if st.ok(np.vstack([st.z[s], st.z[b]])):
                bad.add(tuple(sorted(set(s.tolist()))))
    return [b for b in bad if not any(c != b and set(c) < set(b) for c in bad if len(c) < len(b))]


def solve(st, want, ban, cuts, unit=.05, mass=(), limit=20, size=True):
    """least set (MILP): sum u p = 0, u > UNIT where on; WANT: lists of which at least one is on; BAN: fields that stay off; CUTS: sets not all on; MASS: for each kind {(row, column): [products]}, one product per column, rows all different"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix
    N = [int(a) for a in st.neutral]
    n, at = len(N), {a: k for k, a in enumerate(N)}
    prod = [(q, r, c, s) for q, m in enumerate(mass) for (r, c), v in m.items() for s in v]
    tot = 2 * n + len(prod)
    A, lo, hi = [], [], []

    def row(d, a, b):
        A.append(d)
        lo.append(a)
        hi.append(b)
    for x in np.round(st.p[N].T, 9):
        if np.abs(x).max() > 1e-9:
            row({k: v for k, v in enumerate(x) if v}, 0, 0)
    for k in range(n):
        row({k: 1, n + k: -1}, -np.inf, 0)
        row({k: -1, n + k: unit}, -np.inf, 0)
    for w in want:
        row({n + at[int(a)]: 1 for a in w if int(a) in at}, 1, np.inf)
    for c in cuts:
        row({n + at[a]: 1 for a in c}, -np.inf, len(c) - 1)
    for k, (_, _, _, s) in enumerate(prod):
        for a in set(s):
            row({2 * n + k: 1, n + at[a]: -1}, -np.inf, 0)
    for g in {(q, "c", c) for q, _, c, _ in prod} | {(q, "r", r) for q, r, _, _ in prod}:
        row({2 * n + k: 1 for k, (q, r, c, _) in enumerate(prod) if q == g[0] and g[2] == (c if g[1] == "c" else r)}, *((1, 1) if g[1] == "c" else (0, 1)))
    I = [i for i, d in enumerate(A) for _ in d]
    M = csr_matrix(([v for d in A for v in d.values()], (I, [k for d in A for k in d])), (len(A), tot))
    up = np.ones(tot)
    for a in ban:
        if int(a) in at:
            up[at[int(a)]] = up[n + at[int(a)]] = 0
    r = milp(np.r_[np.zeros(n), np.ones(n) * bool(size), np.zeros(len(prod))], constraints=LinearConstraint(M, lo, hi), integrality=np.r_[np.zeros(n), np.ones(tot - n)], bounds=Bounds(0, up), options=dict(time_limit=limit))
    if r.x is None:
        return r.status, None, None
    on = [N[k] for k in range(n) if r.x[n + k] > .5]
    return r.status, on, [float(r.x[at[a]]) for a in on]


def twins(st, N):
    """pairs of fields joined by a kept root with the same right-moving labels: both on would leave an off-diagonal D term"""
    R, out = {st.key(r) for r in st.o.s.roots}, []
    for a, b in itertools.combinations([int(x) for x in N], 2):
        if (st.z[a] == st.z[b]).all() and st.key(st.p[a] - st.p[b]) in R:
            out.append((a, b))
    return out


def report(st, on, u, most=6):
    F, s = st.o.p.F, st.o.s
    P = st.p[on]
    left = s.roots[np.abs(s.roots @ P.T).max(1) < 1e-6]
    from nosusy_z3_class import algebra
    print("  ON", [(a, st.born(st.box[a], st.z[a]), st.rep(st.p[a]), round(x, 3)) for a, x in zip(on, u, strict=True)])
    lock = np.linalg.matrix_rank(st.o.H, tol=1e-6)
    print("  forces left", "+".join(sorted(n for n, _ in [(g[0], g[1]) for g in algebra(left)])), "| extra U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([P, st.S]), tol=1e-6)) - lock)
    res = {}
    for k in KIND:
        m = insert(st, F[k], F["~" + k], on, most)
        r3 = rank(F[k], F["~" + k], {a: b for a, b in m.items() if b[0] == 3})[0]
        r, M = rank(F[k], F["~" + k], m)
        res[k] = (len(F["~" + k]), r3, r)
        print("    ", k, "extra pairs", len(F["~" + k]), "| rank at three", r3, "| up to", most, r, "| orders", dict(C(b[0] for b in m.values())))
    return res


def options(st, kind, most, bad):
    """{(row, column): products} of neutral fields, free of D and F by themselves, for the extra pairs of KIND"""
    F, N = st.o.p.F, [int(a) for a in st.neutral]
    fp, wp = np.round(72 * st.fp).astype(np.int64), np.round(72 * st.p).astype(np.int64)
    h = np.random.default_rng(3).integers(-2**40, 2**40, 33)
    out = {}
    for n in range(1, most - 1):
        s = np.array(list(itertools.combinations_with_replacement(N, n)))
        q = (wp @ h)[s].sum(1)
        o = np.argsort(q)
        qs = q[o]
        for a, i in enumerate(F[kind]):
            for b, j in enumerate(F["~" + kind]):
                w = -(fp[i] + fp[j]) @ h
                for k in o[np.searchsorted(qs, w, "left"):np.searchsorted(qs, w, "right")]:
                    c = s[k]
                    u = sorted(set(c.tolist()))
                    if st.chir[i] and st.chir[j] and not any(frozenset(x) in bad for m in range(1, len(u) + 1) for x in itertools.combinations(u, m)) and st.ok(np.vstack([st.fz[i], st.fz[j], st.z[c]])):
                        out.setdefault((a, b), []).append(tuple(c.tolist()))
    return out


def doublets(st, on, most=6):
    """scalar weak doublets H_u, H_d: numbers and rank of their mass matrix"""
    l = st.o.p.g * np.round(2 * st.p @ st.S.T).astype(int)
    U = np.flatnonzero((l == [0, 0, 0, -2]).all(1))
    D = np.flatnonzero((l == [0, 0, 0, 2]).all(1))
    wp, by, m = np.round(72 * st.p).astype(int), collections.defaultdict(list), {}
    for n in range(1, most - 1):
        for s in itertools.combinations_with_replacement([int(a) for a in on], n):
            by[tuple((-wp[list(s)].sum(0)).tolist())].append(s)
    for i in U:
        for j in D:
            for s in by.get(tuple((wp[i] + wp[j]).tolist()), ()):
                if st.ok(np.vstack([st.z[i], st.z[j], st.z[list(s)]])):
                    m.setdefault((int(i), int(j)), (len(s) + 2, s))
    return U, D, m


def whole(name, kinds="Que", seconds="60", off="", charges="0", orders="4", most="6"):
    import time
    t0, st = time.time(), Str(name)
    N = st.neutral
    cuts = [tuple(c) for c in twins(st, N) + small(st, N)]
    bad = {frozenset(c) for c in cuts}
    mass = [options(st, k, int(orders), bad) for k in kinds if k != "-"]
    print(name, "kinds", kinds, "entries", [{a: len(v) for a, v in m.items()} for m in mass], round(time.time() - t0), "s", flush=True)
    want, n, ban = [list(N[np.abs(st.p[N] @ st.wr.T).max(1) > 1e-6])], 0, [int(x) for x in off.split(",") if x]
    best = None
    lock = np.linalg.matrix_rank(st.o.H, tol=1e-6)
    while time.time() - t0 < float(seconds):
        status, on, u = solve(st, want, ban, cuts, mass=mass, limit=15, unit=.02)
        n += 1
        if on is None:
            print("no set, status", status, "(2 = none exists, 1 = clock)", "rounds", n, "cuts", len(cuts), "extra charges asked", len(want) - 1)
            break
        b = terms(st, on, int(most))
        if b:
            cuts += list({tuple(sorted(set(s))) for s, _ in b})
            continue
        best = on, u, status
        V = np.linalg.svd(np.vstack([st.p[on], st.S, st.o.H, 1e-3 * np.eye(33)]))[2]
        rk = np.linalg.matrix_rank(np.vstack([st.p[on], st.S, st.o.H]), tol=1e-6)
        q = np.abs(st.p[N] @ V[rk:].T).max(1) > 1e-6
        left = 22 - int(rk) if lock else None
        print("   set of", len(on), "status", status, "extra U(1) left", left, round(time.time() - t0), "s", flush=True)
        if len(want) > int(charges) or not left or not q.any():
            break
        want.append(list(N[q]))
    if best:
        on, u, status = best
        print("BEST", on, "least set" if status == 0 else "clock: not proved least", "rounds", n)
        report(st, on, u)
        U, D, m = doublets(st, on)
        print("     scalar doublets H_u", len(U), "H_d", len(D), "rank of their masses at three, six", rank(U, D, {a: b for a, b in m.items() if b[0] == 3})[0], rank(U, D, m)[0])


def matchings(m):
    """every choice of one product per column with different rows: sets of fields that must be on"""
    cols, out = sorted({c for _, c in m}), set()

    def go(k, rows, on):
        if k == len(cols):
            out.add(frozenset(on))
            return
        for (r, c), v in m.items():
            if c == cols[k] and r not in rows:
                for s in v:
                    go(k + 1, rows | {r}, on | set(s))
    go(0, frozenset(), frozenset())
    return out


def dive(st, want, core, cuts, nodes=400, seed=0):
    """set with D = 0 that holds CORE and one of each list of WANT and no set of CUTS: linear programmes with random costs, branching on the collisions; (set, sizes) or (None, whether the search closed)"""
    from scipy.optimize import linprog
    rng, N = np.random.default_rng(seed), [int(a) for a in st.neutral]
    at, P = {a: k for k, a in enumerate(N)}, st.p[N].T
    P = P[np.abs(P).max(1) > 1e-9]
    cost = 1 + rng.random(len(N))
    Aw = -np.array([[1. if a in set(w) else 0. for a in N] for w in want]) if want else None
    bw = -np.ones(len(want)) if want else None
    if hasattr(st, "hold"):
        h = np.unique(np.round(st.hold, 9), axis=0)
        Aw, bw = np.vstack([-h] + ([Aw] if want else [])), np.r_[np.zeros(len(h)), -np.ones(len(want))]
    has = [[] for _ in N]
    for q, c in enumerate(cuts):
        for a in c:
            has[at[a]].append(q)
    todo, n = [frozenset()], 0
    while todo and n < nodes:
        off = todo.pop()
        n += 1
        r = linprog(cost, A_eq=P, b_eq=np.zeros(len(P)), A_ub=Aw, b_ub=bw, bounds=[(1. if a in core else 0., 0. if a in off else None) for a in N], method="highs")
        if r.x is None:
            continue
        on = {N[k] for k in np.flatnonzero(r.x > 1e-7)}
        hit = next((cuts[q] for a in on for q in has[at[a]] if cuts[q] <= on), None)
        if hit is None:
            on = sorted(on)
            return on, [float(r.x[at[a]]) for a in on]
        for a in sorted(hit - core, key=lambda a: r.x[at[a]], reverse=True):  # last one pushed is tried first: the least used field goes off
            todo.append(off | {a})
    return None, not todo


def odd(name):
    """K of every odd scalar with every neutral field, with build_onetest12.py of the branch build-nosusytop; to local/odd_*.pkl"""
    import pickle
    sys.path.append("local/onetest/other")
    import build_choose as H
    import build_onetest12 as T
    from scipy.sparse.csgraph import connected_components
    s = T.string(name)
    Q = T.Rule12(s)
    comp = connected_components(Q.root)[1]
    N = np.flatnonzero((np.round(2 * Q.p @ s.sel.T) == 0).all(1) & (np.abs(Q.p @ H.strong(s).T).max(1) < 1e-6) & (Q.hand == 6))
    z = np.flatnonzero(Q.hand == 0)
    with open(f"local/odd_{name.replace(':', '_')}.pkl", "wb") as f:
        pickle.dump((Q.p[N], Q.r[N], comp[z], Q.sec[z][:, 0], np.array([Q.contact(i, N) for i in z])), f)
    import build_onetest as O
    with open(f"local/mass_{name.replace(':', '_')}.pkl", "wb") as f:
        pickle.dump((Q.p, O.rule_masses(s, Q)[0]), f)
    print(name, "neutral", len(N), "odd", len(z))


def push(st, name):
    """matrix K[odd scalar, field of st.neutral] (mass^2 of the odd scalar = start + sum K phi^2), and the multiplet of each row"""
    import pickle
    with open(f"local/odd_{name.replace(':', '_')}.pkl", "rb") as f:
        p, r, comp, _, K = pickle.load(f)
    at = collections.defaultdict(list)
    for k in range(len(p)):
        for g in (1, -1):
            at[st.key(g * p[k]), tuple((g * r[k]).tolist())].append(k)
    col = [at[st.key(st.p[a]), tuple(st.z[a].tolist())] for a in st.neutral]
    if any(len(c) != 1 for c in col):
        print("fields matched by weights only; copies", dict(C(len(c) for c in col)))
        q = collections.defaultdict(list)
        for k in range(len(p)):
            for g in (1, -1):
                q[st.key(g * p[k])].append(k)
        col = [q[st.key(st.p[a])] for a in st.neutral]
        assert all(len({tuple(np.round(K[:, k], 6)) for k in c}) == 1 for c in col)
    return K[:, [c[0] for c in col]], comp


def complete(st, core, cuts, charges=0, most=6, clock=8., nodes=400):
    """core of fields on -> set with D = F = 0 that contains it, or the reason why not.  CHARGES: how many times to ask for one more left U(1)"""
    import time
    N, core = [int(a) for a in st.neutral], set(core)
    weak = [a for a in N if np.abs(st.wr @ st.p[a]).max() > 1e-6]
    if any(c <= core for c in cuts):
        return "two of its own fields collide", None
    t0, want, best, seed = time.time(), [] if core & set(weak) else [weak], None, 0
    off = {next(iter(c - core)) for c in cuts if len(c - core) == 1}
    while time.time() - t0 < clock:
        on, u = dive(st, want, core, cuts, nodes, seed)
        if on is None:
            if best:
                return "done", best
            return ("closed: no set" if u else "search cut"), None
        b = terms(st, on, most)
        if b:
            new = {frozenset(s) for s, _ in b}
            if any(c <= core for c in new):
                return ("a longer product of its own fields collides" if best is None else "done"), best
            cuts += [c for c in new if not any(d < c for d in new)]
            continue
        best = on, u
        seed += 1
        rk = np.linalg.matrix_rank(np.vstack([st.p[on], st.S, st.o.H]), tol=1e-6)
        V = np.linalg.svd(np.vstack([st.p[on], st.S, st.o.H, 1e-4 * np.eye(33)]))[2]
        q = [a for a in N if np.abs(st.p[a] @ V[rk:].T).max() > 1e-6 and a not in off]
        if charges <= 0 or not q:
            return "done", best
        charges -= 1
        core, want = set(on), [q]
        if any(c <= core for c in cuts):
            return "done", best
    return ("done" if best else "clock"), best


def room(st, core, cuts):
    """fields that do not collide with the core, and a positive solution of D = 0 with the core on (linear, without looking at collisions among the others)"""
    from scipy.optimize import linprog
    N, core = [int(a) for a in st.neutral], set(core)
    off = {next(iter(c - core)) for c in cuts if len(c - core) == 1}
    K = [a for a in N if a not in off]
    r = linprog(np.ones(len(K)), A_eq=st.p[K].T, b_eq=np.zeros(33), bounds=[(1. if a in core else 0., None) for a in K], method="highs")
    return K, r.x


def choices(name, kinds="Que", seconds="50", charges="0", orders="4", show="2", first="0", step="1"):
    import time
    t0, st = time.time(), Str(name)
    cuts = [tuple(c) for c in twins(st, st.neutral) + small(st, st.neutral)]
    bad = {frozenset(c) for c in cuts}
    M = [matchings(options(st, k, int(orders), bad)) for k in kinds]
    cores = {frozenset().union(*z) for z in itertools.product(*M)}
    ok = [c for c in cores if not any(b <= c for b in bad)]
    ok = sorted(ok, key=lambda c: (len(c), sorted(c)))
    # one of each: same charges up to the order of the copies is not used; all are tried
    print(name, kinds, "ways", [len(m) for m in M], "together", len(cores), "without a collision of their own", len(ok), "by size", dict(C(len(c) for c in ok)), round(time.time() - t0), "s", flush=True)
    fc = [frozenset(x) for x in cuts]
    rm = [room(st, c, fc) for c in ok]
    print("with D = 0 possible among the fields that do not collide with them", sum(x is not None for _, x in rm), "| fields that stay free", sorted(C(len(k) for k, _ in rm).items()), round(time.time() - t0), "s", flush=True)
    why = C()
    for c, (_K, x) in zip(ok, rm, strict=True):
        if x is None:
            why[tuple(sorted(a for a in c if np.abs(st.wr @ st.p[a]).max() > 1e-6))] += 1
    print("no D = 0: fields of the weak SU(3) in the core", dict(why.most_common(12)))
    ok = [c for c, (_, x) in zip(ok, rm, strict=True) if x is not None]
    c, good = C(), []
    for k in range(int(first), len(ok), int(step)):
        if time.time() - t0 > float(seconds):
            print("CLOCK at", k)
            break
        why, b = complete(st, ok[k], fc, int(charges))
        c[why] += 1
        if b:
            good.append((len(b[0]), sorted(ok[k]), b))
    print("tried", sum(c.values()), dict(c), round(time.time() - t0), "s")
    for _, co, b in sorted(good, key=lambda x: x[0])[:int(show)]:
        print("CORE", co)
        report(st, b[0], b[1])
        U, D, m = doublets(st, b[0])
        print("     scalar doublets H_u", len(U), "H_d", len(D), "rank of their masses at three, six", rank(U, D, {a: x for a, x in m.items() if x[0] == 3})[0], rank(U, D, m)[0], flush=True)


def kernel(M, tol=1e-7):
    """rows: states that stay light"""
    if not M.size or not np.abs(M).max():
        return np.eye(len(M))
    u, s, _ = np.linalg.svd(M)
    return u[:, (s > tol * s[0]).sum():].T


def table(st, A, B, on, most, zA, zB, pA, pB, rng):
    """generic numbers in the entries A B phi^k (k = 1 ... MOST - 2)"""
    by, wp, M = collections.defaultdict(list), np.round(72 * st.p).astype(int), np.zeros((len(A), len(B)))
    for n in range(1, most - 1):
        for s in itertools.combinations_with_replacement(on, n):
            by[tuple((-wp[list(s)].sum(0)).tolist())].append(s)
    for a, i in enumerate(A):
        for b, j in enumerate(B):
            for s in by.get(tuple(np.round(72 * (pA[i] + pB[j])).astype(int).tolist()), ()):
                if st.ok(np.vstack([zA[i], zB[j], st.z[list(s)]])):
                    M[a, b] += rng.normal()
    return M


def yukawa(st, A, B, H, on, extra, sA=0., sH=0.):
    """{number of fields phi (0 ... EXTRA): tensor A B H} with generic numbers; sA, sH: shift of the weights to the right component"""
    rng, out = np.random.default_rng(11), {}
    wp = np.round(72 * st.p).astype(int)
    pA, pB, pH = (np.round(72 * (x + y)).astype(int) for x, y in ((st.fp[A], sA), (st.fp[B], 0.), (st.p[H], sH)))
    for n in range(extra + 1):
        Y, by = np.zeros((len(A), len(B), len(H))), collections.defaultdict(list)
        for s in itertools.combinations_with_replacement(on, n):
            by[tuple((-wp[list(s)].sum(0)).tolist()) if n else (0,) * 33].append(s)
        for a, b, h in itertools.product(range(len(A)), range(len(B)), range(len(H))):
            if not (st.chir[A[a]] and st.chir[B[b]]):
                continue
            for s in by.get(tuple((pA[a] + pB[b] + pH[h]).tolist()), ()):
                if st.ok(np.vstack([st.fz[A[a]], st.fz[B[b]], st.z[H[h]], *([st.z[list(s)]] if n else [])])):
                    Y[a, b, h] += rng.normal()
        out[n] = Y
    return out


def light(st, on, u, most=6, verbose=True):
    """what is left in the direction: numbers of light states, rank of the up, bottom and tau matrices of the light ones by number of fields"""
    F, rng = st.o.p.F, np.random.default_rng(5)
    K, n = {}, {}
    for k in KIND:
        M = table(st, F[k], F["~" + k], on, most, st.fz, st.fz, st.fp, st.fp, rng)
        K[k] = kernel(M)
        n[k], n["~" + k] = len(K[k]), len(kernel(M.T))
    c = st.o.p.g * st.S[3]
    U, D, _ = doublets(st, [])
    M = table(st, U, D, on, most, st.z, st.z, st.p, st.p, rng)
    KU, KD = kernel(M), kernel(M.T)
    out = dict(light={k: (n[k], n["~" + k]) for k in KIND}, scalar_doublets=(len(KU), len(KD)))
    sizes = {}
    for nm, (A, B, H, a, h, kA, kB, kH) in dict(up=(F["Q"], F["u"], U, 0., 0., K["Q"], K["u"], KU), bottom=(F["Q"], F["d"], D, -c, 0., K["Q"], K["d"], KD), tau=(F["L"], F["e"], D, 0., -c, K["L"], K["e"], KD)).items():
        Y = yukawa(st, A, B, H, on, 2 if verbose else 0, a, h)
        r = {}
        for q, y in Y.items():
            w = np.einsum("ia,jb,hc,abc->ijh", kA, kB, kH, y)
            r[q] = [int(np.linalg.matrix_rank(w[:, :, x], tol=1e-7)) for x in range(w.shape[2])] if w.size else []
            g = np.einsum("ijh,h->ij", w, np.random.default_rng(1).normal(size=w.shape[2]))
            r[q] = dict(generic_Higgs=int(np.linalg.matrix_rank(g, tol=1e-7)), columns=[round(float(z), 2) for z in np.linalg.norm(w, axis=(0, 2))], box_of_H=sorted({int(st.box[H[x]]) for x in np.flatnonzero(np.abs(np.einsum("ijh,hc->c", np.abs(w), np.abs(kH))) > 1e-7)}))
        out[nm] = r
        sizes[nm] = Y
    if verbose:
        print("     light u by field", [[(st.born((12 - st.o.s.out["f"][2][F["u"][x], 0]) % 12, st.fz[F["u"][x]]), round(float(v[x])**2, 2)) for x in np.flatnonzero(np.abs(v) > 1e-6)] for v in K["u"]])
        for k, v in out.items():
            print("     ", k, v)
    return out


def vacuum(name, core, charges="4", seed="0", most="6", hold=""):
    """HOLD = number: K summed over the direction not below -HOLD times sum phi^2 for every odd scalar"""
    st = Str(name)
    K, comp = push(st, name)
    if hold:
        st.hold = K + float(hold)
    fc = [frozenset(x) for x in twins(st, st.neutral) + small(st, st.neutral)]
    why, b = complete(st, [int(x) for x in core.split(",")], fc, int(charges), clock=45.)
    print(name, "core", core, why)
    if not b:
        return
    on, u = b
    s = np.array(u) / sum(u)
    report(st, on, u)
    at = {int(a): k for k, a in enumerate(st.neutral)}
    k = K[:, [at[a] for a in on]]
    print("     pull of the odd scalars: K per field, least", {a: round(float(x), 3) for a, x in zip(on, k.min(0), strict=True)}, "| sum K phi^2 / sum phi^2 by multiplet", {int(c): round(float((k[comp == c] @ s).min()), 3) for c in sorted(set(comp.tolist()))}, "| the strong six on", [a for a, x in zip(on, k.min(0), strict=True) if x < -.707])
    print("     shares of sum phi^2:", {a: round(float(x), 3) for a, x in zip(on, s, strict=True)}, "| largest", round(float(s.max()), 3), "| box 4 together", round(float(sum(x for a, x in zip(on, s, strict=True) if st.box[a] == 4)), 3))
    W = [a for a in on if np.abs(st.wr @ st.p[a]).max() > 1e-6]
    print("     breakers of the weak SU(3)", W, "share", round(float(sum(x for a, x in zip(on, s, strict=True) if a in W)), 3))
    # does a product of three punish two breakers that point to different rows?
    for a, c in itertools.combinations_with_replacement(W, 2):
        o = []
        for r in st.wr:
            for q in st.at.get(st.key(st.p[c] + r), ()):
                if (st.z[q] == st.z[c]).all():
                    o += [int(z) for z in st.at.get(st.key(-st.p[a] - st.p[q]), ()) if st.ok(np.vstack([st.z[a], st.z[q], st.z[z]]))]
        print("       breakers", a, c, "turned apart by the weak SU(3): products of three that cost energy", len(o))
    F = st.o.p.F
    U, D, _ = doublets(st, [])
    print("     hand of the place", st.o.p.g, "| first-order up products before anything is on", int((yukawa(st, F["Q"], F["u"], U, on, 0)[0] != 0).sum()), "of", len(st.o.p.tops()[2]))
    light(st, on, u)


def twin(*names):
    """the two halves of every five and ten: each chiral fermion field against the scalars with the same hidden charges and labels"""
    for name in names:
        st = Str(name)
        P = st.p[st.neutral]
        sv = np.linalg.svd(P, full_matrices=False)
        st.hid = sv[2][sv[1] > 1e-6]
        F, X = st.o.p.F, {}
        k = lambda p, z, hid=st.hid: (tuple((np.round(72 * hid @ p, 1) + 0.).tolist()), tuple(z.tolist()))
        for q in [*KIND, *("~" + x for x in KIND)]:
            X[q] = C(k(st.fp[i], st.fz[i]) for i in F[q] if st.chir[i])
            if len(F[q]):
                l = 2 * st.fp[F[q][0]] @ st.S.T
                X["s" + q] = C(k(st.p[a], st.z[a]) for a in np.flatnonzero(np.abs(2 * st.p @ st.S.T - l).max(1) < 1e-3))
        U, D, _ = doublets(st, [])
        X["sH_u"], X["sH_d"] = (C(k(st.p[a], st.z[a]) for a in x) for x in (U, D))
        good, line = True, []
        for a, b in (("~d", "sH_u"), ("d", "sH_d"), ("L", "sd"), ("~L", "s~d"), ("Q", "su"), ("Q", "se"), ("~Q", "s~u"), ("~Q", "s~e"), ("u", "e"), ("~u", "~e")):
            if a in X and b in X:
                good &= X[a] == X[b]
                line.append(f"{a}={b[1:] if b[0] == 's' else b} {sum((X[a] & X[b]).values())}/{sum(X[a].values())}/{sum(X[b].values())}")
        f = np.flatnonzero(~st.chir & (st.o.p.fr[:, 6:] == 6).all(1))
        lost = C(tuple(np.abs(np.round(2 * st.fp[i] @ st.S.T)).astype(int).tolist()) for i in f)
        print(name, "ALL EQUAL" if good else "NOT EQUAL", "| fermion = scalar: common / fermions / scalars", "; ".join(line), "| partners of lost forces that feel ours", sum(v for a, v in lost.items() if any(a)), flush=True)


def signs(name, *sets):
    """one-loop mass^2 at the origin (counting rule, build_onetest) of the scalars that stay light with each SET of fields on (numbers with commas): partners of the light fermions, and Higgs doublets; what may be negative with colour"""
    import pickle
    st = Str(name)
    with open(f"local/mass_{name.replace(':', '_')}.pkl", "rb") as f:
        p, m = pickle.load(f)
    at = {st.key(g * x): float(y) for x, y in zip(p, m, strict=True) for g in (1, -1)}
    F, lab = st.o.p.F, np.round(2 * st.p @ st.S.T).astype(int)
    L = {q: np.round(2 * st.fp[F[q][0]] @ st.S.T).astype(int) for q in F if len(F[q])}
    U, D, _ = doublets(st, [])
    A = {"H_u": (U, D), "H_d": (D, U)} | {q: tuple(np.flatnonzero((lab == g * L[q]).all(1)) for g in (1, -1)) for q in ("Q", "u", "e", "d", "~d")}
    for one in sets:
        on, rng, out = [int(x) for x in one.split(",")], np.random.default_rng(5), {}
        for n, (a, b) in A.items():
            M = table(st, a, b, on, 6, st.z, st.z, st.p, st.p, rng) if len(b) else np.zeros((len(a), 0))
            v = kernel(M)
            mu = np.array([at[st.key(st.p[x])] for x in a])
            out[n] = np.round(np.linalg.eigvalsh((v * mu) @ v.T), 3).tolist() if len(v) else []
        print(on, out, "| least with colour", min(min(out[q], default=0) for q in ("Q", "u", "d", "~d")), flush=True)


def eaten(name, *sets):
    """with each SET on: the doublets that the breaking of the weak SU(3) takes away, sum sqrt(u_a) (rotated breaker a), and their partners d, ~d that join the partner of the lost force; are they in the kernel of the masses?  and what is left afterwards"""
    st = Str(name)
    F = st.o.p.F
    U, D, _ = doublets(st, [])
    for one in sets:
        on, rng = [int(x) for x in one.split(",")], np.random.default_rng(5)
        M = table(st, U, D, on, 6, st.z, st.z, st.p, st.p, rng)
        rows, hit = {}, {}
        for side, X in (("u", U), ("d", D)):
            pos = {(st.key(st.p[x]), tuple(st.z[x].tolist())): k for k, x in enumerate(X)}
            rows[side] = {a: pos[q] for a in on for r in st.wr if (q := (st.key(st.p[a] + r), tuple(st.z[a].tolist()))) in pos}
            T = M if side == "u" else M.T
            hit[side] = {a: int((np.abs(T[k]) > 1e-9).sum()) for a, k in rows[side].items()}
        r = np.linalg.matrix_rank(M)
        # the Goldstone direction asks sum_b M_ab phi_b = 0: entries of its rows are then not independent; put it by hand
        u2 = np.random.default_rng(1).uniform(.5, 1, 400)
        G = {s: np.zeros(len(X)) for s, X in (("u", U), ("d", D))}
        for side in "ud":
            for a, k in rows[side].items():
                G[side][k] = u2[a]
        N = M.copy()
        for side in "ud":                                       # entries kept to zero stay zero: least change in the allowed ones
            T = N if side == "u" else N.T
            for c in range(T.shape[1]):
                w = np.where(np.abs(T[:, c]) > 1e-9, G[side], 0)
                if w @ w > 0:
                    T[:, c] -= w * (T[:, c] @ w) / (w @ w)
        r2 = np.linalg.matrix_rank(N, tol=1e-7)
        left = np.round(max(np.abs(G["u"] @ N).max(), np.abs(N @ G["d"]).max()), 6)
        d9 = int(st.chir[F["~d"]].sum())
        print(on, "| breakers that give H_u, H_d and the entries in their rows", hit, "| rank free", r, "with the eaten pair at zero", r2, "check", left, "| after the breaking: H_u", len(U) - r2 - 1, "H_d", len(D) - r2 - 1, "extra d pairs", d9 - r2 - 1, flush=True)
        g = G["u"] / np.linalg.norm(G["u"])
        V = kernel(N, 1e-9)
        V = kernel((V @ g)[:, None]) @ V                          # light H_u without the eaten one
        kQ, ku = (kernel(table(st, F[k], F["~" + k], on, 6, st.fz, st.fz, st.fp, st.fp, rng)) for k in "Qu")
        for n, y in yukawa(st, F["Q"], F["u"], U, on, 1).items():
            w = np.einsum("ia,jb,hc,abc->hij", kQ, ku, V, y)
            print("     up matrix of each light H_u with", n, "fields more: singular values", [np.round(np.linalg.svd(x)[1], 3).tolist() for x in w])
        print("     light H_u by field", [[(st.born(st.box[U[x]], st.z[U[x]]), round(float(v[x])**2, 2)) for x in np.flatnonzero(np.abs(v) > 1e-2)] for v in V], "light u", [[st.born((12 - st.o.s.out["f"][2][F["u"][x], 0]) % 12, st.fz[F["u"][x]]) for x in np.flatnonzero(np.abs(v) > .1)] for v in ku], "light Q", [[(st.born((12 - st.o.s.out["f"][2][F["Q"][x], 0]) % 12, st.fz[F["Q"][x]]), round(float(v[x])**2, 2)) for x in np.flatnonzero(np.abs(v) > .1)] for v in kQ], flush=True)


def survey(name, first="0", step="1", hold="0", clock="10"):
    """every FIRST + n STEP of the ways that give mass to all the extra Q, u, e: one direction each (at most one field more per left U(1)), one line each"""
    st = Str(name)
    K, _ = push(st, name)
    if hold != "no":
        st.hold = K + float(hold)
    cuts = [tuple(c) for c in twins(st, st.neutral) + small(st, st.neutral)]
    bad, fc = {frozenset(c) for c in cuts}, [frozenset(x) for x in cuts]
    cores = {frozenset().union(*z) for z in itertools.product(*[matchings(options(st, k, 4, bad)) for k in "Que"])}
    ok = sorted((c for c in cores if not any(b <= c for b in bad)), key=lambda c: (len(c), sorted(c)))
    F, at = st.o.p.F, {int(a): k for k, a in enumerate(st.neutral)}
    lock = np.linalg.matrix_rank(st.o.H, tol=1e-6)
    for k in range(int(first), len(ok), int(step)):
        why, b = complete(st, ok[k], fc, 5, clock=float(clock))
        if not b:
            print(k, sorted(ok[k]), why, flush=True)
            continue
        on, u = b
        r = {q: len(F["~" + q]) - rank(F[q], F["~" + q], insert(st, F[q], F["~" + q], on))[0] for q in KIND}
        U, D, m = doublets(st, on)
        h = rank(U, D, m)[0]
        x = np.array(u) / sum(u)
        left = 22 - int(np.linalg.matrix_rank(np.vstack([st.p[on], st.S]), tol=1e-6)) - lock
        print(k, sorted(ok[k]), "fields", len(on), "| U(1) left", left, "| extra pairs left", r, "| H_u, H_d left", len(U) - h, len(D) - h, "| least pull", round(float((K[:, [at[a] for a in on]] @ x).min()), 3), "| on", on, flush=True)


def grow(name, core, seconds="95", hold="0", seed="0"):
    """from the ways CORE upwards: add the fields of one product at a time that gives mass to one more extra pair of d or L, and complete again; random order, kept when the number of pairs left goes down"""
    import time
    t0, st = time.time(), Str(name)
    K, _ = push(st, name)
    if hold != "no":
        st.hold = K + float(hold)
    cuts = [tuple(c) for c in twins(st, st.neutral) + small(st, st.neutral)]
    bad, fc = {frozenset(c) for c in cuts}, [frozenset(x) for x in cuts]
    F, rng = st.o.p.F, np.random.default_rng(int(seed))
    pool = {frozenset(s) for k in "dL" for v in options(st, k, 4, bad).values() for s in v}

    def score(on):
        return {q: len(F["~" + q]) - rank(F[q], F["~" + q], insert(st, F[q], F["~" + q], on))[0] for q in KIND}
    core = {int(x) for x in core.split(",")}
    _, b = complete(st, core, fc, 5, clock=10.)
    if not b:
        return
    best, n = (score(b[0]), b), 0
    print("start", sorted(core), best[0], "products", len(pool), round(time.time() - t0), "s", flush=True)
    todo = [s for s in pool if not s <= core]
    for k in rng.permutation(len(todo)):
        if time.time() - t0 > float(seconds):
            break
        c = core | todo[k]
        if any(x <= c for x in fc):
            continue
        n += 1
        why, b = complete(st, c, fc, 5, clock=5., nodes=60)
        if b and (r := score(b[0]))["d"] + r["L"] < best[0]["d"] + best[0]["L"] and r["Q"] + r["u"] + r["e"] == 0:
            best, core = (r, b), c
            print("  +", sorted(todo[k]), r, "fields", len(b[0]), round(time.time() - t0), "s", flush=True)
    on, u = best[1]
    at = {int(a): k for k, a in enumerate(st.neutral)}
    print("additions tried", n, "| BEST", best[0], "core", sorted(core), "on", on, "least pull", round(float((K[:, [at[a] for a in on]] @ np.array(u) / sum(u)).min()), 3), flush=True)


def third(name, kind="Q", most="5"):
    """extra pairs of KIND: entries of each order with any neutral fields (no twins, no forbidden pairs inside one product)"""
    st = Str(name)
    F, N = st.o.p.F, [int(a) for a in st.neutral]
    fp, wp = np.round(72 * st.fp).astype(int), np.round(72 * st.p).astype(int)
    bad = {frozenset(c) for c in twins(st, N) + small(st, N)}
    A, B = F[kind], F["~" + kind]
    want = {tuple((-fp[i] - fp[j]).tolist()) for i in A for j in B}
    by = collections.defaultdict(list)
    h = np.random.default_rng(3).integers(-2**40, 2**40, 33)
    for n in range(1, int(most) - 1):
        s = np.array(list(itertools.combinations_with_replacement(N, n)))
        q = (wp @ h)[s].sum(1)
        for w in want:
            for k in np.flatnonzero(q == np.array(w) @ h):
                by[w].append(tuple(s[k].tolist()))
    m, tot = {}, collections.defaultdict(list)
    for i in A:
        for j in B:
            for s in by[tuple((-fp[i] - fp[j]).tolist())]:
                if st.ok(np.vstack([st.fz[i], st.fz[j], st.z[list(s)]])):
                    free = not any(frozenset(c) in bad for k in range(1, len(set(s)) + 1) for c in itertools.combinations(sorted(set(s)), k))
                    tot[int(np.flatnonzero(A == i)[0]), int(np.flatnonzero(B == j)[0]), len(s) + 2, free].append(s)
                    if free:
                        m.setdefault((int(i), int(j)), (len(s) + 2, s))
    for k, v in sorted(tot.items()):
        print("   ", kind, "row", k[0], "column", k[1], "order", k[2], "free of first-order F" if k[3] else "blocked by F or D", len(v), [[(a, st.born(st.box[a], st.z[a]), st.rep(st.p[a])) for a in s] for s in v[:2]])
    for o in range(3, int(most) + 1):
        print("   rank with products up to", o, rank(A, B, {a: b for a, b in m.items() if b[0] <= o})[0], "of", len(B))


def flat(name, many="3", seconds="50", want="A,D", most="6"):
    import time
    t0, st = time.time(), Str(name)
    F, N = st.o.p.F, st.neutral
    weak = np.abs(st.p[N] @ st.wr.T).max(1) > 1e-6
    need = {"weak": N[weak]}
    for k in "Que":
        m = st.mass(F[k], F["~" + k], N)
        for j in {b for _, b in m}:
            need[k, int(np.flatnonzero(F["~" + k] == j)[0])] = sorted({a for (_, y), v in m.items() if y == j for a in v})
    print(name, "first-order needs", {str(k): len(v) for k, v in need.items()})
    cuts, found = twins(st, N), 0
    extra = small(st, N)
    print("pairs with an off-diagonal D", len(cuts), "| sets that a product of three or four forbids", len(extra), dict(C(len(c) for c in extra)), round(time.time() - t0), "s")
    cuts += extra
    sets = [list(v) for k, v in need.items() if k == "weak" or want == "all" or k[0] in want]
    n = 0
    while found < int(many) and time.time() - t0 < float(seconds):
        status, on, u = solve(st, sets, [], cuts)
        n += 1
        if on is None:
            print("no set left, status", status, "rounds", n, "cuts", len(cuts))
            break
        bad = terms(st, on, int(most))
        if bad:
            cuts += list({tuple(sorted(set(s))) for s, _ in bad})
            continue
        found += 1
        print("SET", found, "size", len(on), "rounds", n, "cuts", len(cuts), round(time.time() - t0), "s")
        report(st, on, u)
        cuts.append(tuple(on))
    print("end: rounds", n, "cuts", len(cuts), round(time.time() - t0), "s", "least size now" , len(on) if on else None)


if __name__ == "__main__":
    {"fields": fields, "flat": flat, "whole": whole, "choices": choices, "vacuum": vacuum, "third": third, "odd": odd, "survey": survey, "grow": grow, "twin": twin, "signs": signs, "eaten": eaten}[sys.argv[1]](*sys.argv[2:])
