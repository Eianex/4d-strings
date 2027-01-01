# ruff: noqa: E501, E702, E731, E741
"""build-end8: D20 (content 10, number 0 of build_nolock) with the scalar 28 of SU(8) on, S = v J: SU(8) -> Sp(8)

needs build_nolock.py and build_nolock_hand.py (branch build-nosusytop) on PYTHONPATH and local/nolock (good10.pkl, every_10_0_0_3_0.pkl and bound_10_0_0_3_0.pkl of build_nolock.py and build_nolock_bound.py)
rule            : points of every_ whose rule of order three also allows S^4; to local/nolock/end8_rule.pkl
forces A B X    : exact masses and forces (close of build_nolock) at the points A to B of that list with bound under 1, S on and the eights at their own mass M x^n
point [FILE S]  : the best point with S as large as the rest, or the point of FILE with S of that size: D = 0, forces left, off-diagonal D, masses of the eights, the 28 and the 70, scale of Sp(8)
nus A B N HIGH  : light neutrinos at the different points of forces with miss under 1
clean FILE        : part of the scalars of FILE with every off-diagonal D zero; to local/nolock/end8_clean.pkl
dial FILE X EPS   : the same for a point of build_nolock (file of local/nolock) and S with its own size EPS, x^n v^b EPS^4k
light X MR N    : top and neutrinos at the best point, N sets of numbers of order one
"""
import itertools
import os
import pickle
import sys
from collections import Counter

import build_eight as BE
import build_nolock as B
import numpy as np
from build_nolock_hand import MS
from scipy.optimize import linprog

BEST = (0, 0, 1, 2, 0, 0, 1, 4), 44                                        # kind and number of large scalars
K0 = int(os.environ.get("D20", "10"))                                       # 9 for the twin string 9:0
M = B.Mother(K0)
_row, d, e_, three, _lk = pickle.load(open(B.D + f"good{K0}.pkl", "rb"))[0]
s = B.NoSusy(M, d, *e_).spectrum()
p = B.Place(s, B.readings(s)[three[0]])
g = B.Gate(p, 4).order()
pi = np.eye(33) - np.linalg.pinv(g.H) @ g.H
w8 = [np.linalg.pinv(g.H) @ np.eye(7)[0]]                                  # the eight weights of the 8, sum 0
for r_ in g.H:
    w8.append(w8[-1] - r_)
w8 = np.array(w8)
find = lambda P, i, sg=1: np.flatnonzero(np.abs(P - P @ pi - sg * w8[list(i)].sum(0)).max(1) < 1e-6)
Js = np.array([find(p.b, (2 * a, 2 * a + 1))[0] for a in range(4)])        # the four entries of S = v J
Old, x_now, eights = B.Orders, [.6], []


class Orders(Old):
    """scalars of the point and S together"""
    def __init__(self, q, r, most=4):
        super().__init__(np.vstack([q, p.b[Js]]), np.vstack([r, p.br[Js]]), most)
        eights[:] = B.sizes(self.table(find(p.f, [0], -1), find(p.f, [1], -1)) * 1.)

    def table(self, I, K):
        return np.array([[self.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) for j in K] for i in I])


def strong(r, push, MR, MS, b8=26.):
    """the four eights count from M down to M x^n"""
    lg = np.log(MS / MR)
    for n in eights:
        r = r - push / 4 / (2 * np.pi) * min(lg, -n * np.log(x_now[0]))
    return r


def rule():
    R = lambda x: np.round(72 * x).astype(np.int64)
    names, pts = pickle.load(open(B.D + "every_10_0_0_3_0.pkl", "rb"))
    al, _ = p.neutral()
    ne = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    A = np.vstack([R(p.b[ne]), R(p.b[Js].sum(0))[None]])
    X = BE.coords(BE.basis(A), A) % 3
    at = {int(i): X[k] for k, i in enumerate(ne)}

    def allowed(on):
        m, v, r = np.array([at[int(i)] for i in on]), X[-1].copy(), 0
        for c in range(m.shape[1]):
            k = next((i for i in range(r, len(m)) if m[i, c]), None)
            if k is None:
                continue
            m[[r, k]] = m[[k, r]]
            m[r] = m[r] * int(m[r, c]) % 3
            for j in np.flatnonzero(m[:, c]):
                if j != r:
                    m[j] = (m[j] - m[j, c] * m[r]) % 3
            v = (v - v[c] * m[r]) % 3
            r += 1
        return not v.any()
    ok = [z for z in pts if allowed(z[0])]
    print("points", len(pts), "kinds", len({z[2] for z in pts}), "| S^4 allowed by the rule", len(ok), "kinds", len({z[2] for z in ok}))
    pickle.dump((names, ok), open(B.D + "end8_rule.pkl", "wb"))


class Files:
    """close() of build_nolock reads the list of points from here"""
    def __init__(self, z):
        self.z = z

    def load(self, f):
        return ([], self.z) if "every" in f.name else pickle.load(f)

    def dump(self, z, f):
        pickle.dump(z, f)


def ordered():
    """points with bound under 1 in the order of close()"""
    bound, by = pickle.load(open(B.D + "bound_10_0_0_3_0.pkl", "rb")), {}
    for z in pickle.load(open(B.D + "end8_rule.pkl", "rb"))[1]:
        if bound[z[2]][0] < 1:
            by.setdefault(z[2], []).append(z)
    return [z for k in sorted(by, key=lambda k: bound[k][0]) for z in sorted(by[k], key=lambda z: -len(z[0]))]


def forces(a, b, x):
    x_now[0], z = float(x), ordered()[int(a):int(b)]
    B.pickle = Files(z)
    B.close(10, 0, 0, 3, 0, len(z), x, len(z), "1.0")


def best():
    z = next(z for z in pickle.load(open(B.D + "end8_rule.pkl", "rb"))[1] if (z[2], len(z[0])) == BEST)
    pickle.dump(z, open(B.D + "end8_point.pkl", "wb"))
    return np.array(z[0]), np.array(z[1])


def point(name="", eps="1", v2=1e-3):
    on, br = map(np.array, pickle.load(open(B.D + name, "rb"))[:2]) if name else best()
    n, m, v2, e2 = len(on), len(br), float(v2), float(eps)**2
    Q = np.vstack([p.b[on], p.b[br], p.b[Js].sum(0)[None]])
    r = linprog(np.r_[np.zeros(n + m + 1), -1], A_ub=np.c_[-np.eye(n), np.zeros((n, m + 1)), np.ones(n)], b_ub=np.zeros(n), A_eq=np.c_[Q.T, np.zeros(33)], b_eq=np.zeros(33), bounds=[(0, 1 if name else None)] * n + [(v2, 20 * v2)] * m + [(e2, e2), (0, 1)], method="highs")
    t = r.x[:-1]
    print("scalars", on.tolist(), "breakers", br.tolist(), "S", Js.tolist())
    print("status", r.status, "D = 0 with |S| =", eps, ": large values^2", t[:n].min().round(3), "to", t[:n].max().round(2), "breakers^2 in units of", v2, ":", (t[n:n + m] / v2).round(2).tolist(), "largest D", np.abs(Q.T @ t).max())
    ex = np.r_[on, br, Js]
    z = np.abs(s.roots @ p.b[ex[:-4]].T).max(1) < 1e-6
    J = np.kron(np.eye(4), [[0, 1], [-1, 0]])
    G = []
    for i, j in itertools.product(range(8), repeat=2):
        if (i, j) != (7, 7):
            X = np.zeros((8, 8)); X[i, j] = 1; X[7, 7] -= i == j
            G.append((X @ J + J @ X.T).ravel())
    k = np.linalg.matrix_rank(np.array(G))
    print("Cartan vectors left", 22 - np.linalg.matrix_rank(p.b[ex], tol=1e-6), "| roots kept by the rest", z.sum(), "| vectors of SU(8) moved by J", k, "left", 63 - k)
    R = {tuple(np.round(72 * x).astype(int)) for x in s.roots}
    w = np.round(72 * p.b).astype(int)
    print("pairs of scalars on that differ by a root (off-diagonal D)", sum((p.br[a] == p.br[b]).all() and tuple(w[a] - w[b]) in R for a, b in itertools.permutations(ex, 2)))
    O = Orders(p.b[on], p.br[on])
    if name:
        N = Old(p.b[on], p.br[on], 4)
        for nm, a, b in (("eights", [[0], -1], [[1], -1]), ("28 28", [[0, 2]], [[1, 3]]), ("28 70", [[0, 2]], [[1, 3, 4, 5]]), ("70 70", [[0, 2, 4, 6]], [[1, 3, 5, 7]]), ("70 70 conjugate weights", [range(4)], [range(4, 8)])):
            print("without S:", nm, Orders.table(N, find(p.f, *a), find(p.f, *b)).tolist())
    print("orders: eights", O.table(find(p.f, [0], -1), find(p.f, [1], -1)).tolist(), "powers of x", np.round(eights, 2).tolist(), "| 28 28", O.table(find(p.f, [0, 2]), find(p.f, [1, 3])).tolist(), "| 28 70", O.table(find(p.f, [0, 2]), find(p.f, [1, 3, 4, 5])).tolist(), "| 42 of the 70", O.table(find(p.f, [0, 2, 4, 6]), find(p.f, [1, 3, 5, 7])).tolist())


def clean(name, out="end8_clean.pkl", low=.02):
    """largest part of the large scalars and breakers of FILE with no two fields that differ by a root (then every off-diagonal D is zero) and D = 0 for the rest, S included; mixed integer programme, no draws"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    z = pickle.load(open(B.D + name, "rb"))
    on, br = np.array(z[0]), np.array(z[1])
    ex, n, m = np.r_[on, br, Js], len(on), len(br)
    R = {tuple(np.round(72 * x).astype(int)): k for k, x in enumerate(s.roots)}
    w, k = np.round(72 * p.b).astype(int), n + m
    bad = [(a, b) for a, b in itertools.combinations(range(k + 4), 2) if (p.br[ex[a]] == p.br[ex[b]]).all() and tuple(w[ex[a]] - w[ex[b]]) in R]
    print("pairs", len(bad), "| roots used", len({frozenset((tuple(w[ex[a]] - w[ex[b]]), tuple(w[ex[b]] - w[ex[a]]))) for a, b in bad}), "| pairs large-large, with a breaker, with S", [sum(f(b) for _a, b in bad) for f in (lambda b: b < n, lambda b: n <= b < k, lambda b: b >= k)])
    Q = np.vstack([p.b[ex[:k]], p.b[Js].sum(0)[None]])
    # t (values^2, scale free: S = its own share), y = on or off; breakers in units of 1e-4, S in units of 1e-2
    unit = np.r_[np.ones(n), np.full(m, 1e-2), 1e-2]
    A1 = np.c_[(Q * unit[:, None]).T, np.zeros((33, k))]
    A2 = np.c_[np.eye(k), np.zeros(k), -np.eye(k)]
    A3 = np.c_[np.eye(k), np.zeros(k), -low * np.eye(k)]
    A4 = np.zeros((len(bad), 2 * k + 1))
    for i, (a, b) in enumerate(bad):
        A4[i, k + 1 + a] = A4[i, k + 1 + b] = 1
    r = milp(-np.r_[np.zeros(k + 1), np.ones(k)], constraints=[LinearConstraint(A1, -1e-10, 1e-10), LinearConstraint(A2, -np.inf, 0), LinearConstraint(A3, 0, np.inf), LinearConstraint(A4, -np.inf, 1)], integrality=np.r_[np.zeros(k + 1), np.ones(k)], bounds=Bounds(np.r_[np.zeros(k), 1, np.zeros(n), np.zeros(m)], np.ones(2 * k + 1)), options={"time_limit": 50})
    if r.x is None:
        print("no solution", r.message)
        return
    y = r.x[k + 1:] > .5
    on2, br2 = on[y[:n]], br[y[n:]]
    base = np.vstack([p.S, g.H])
    rank = lambda o, b: np.linalg.matrix_rank(np.vstack([base, p.b[o], p.b[b]]), tol=1e-6)
    left = np.abs(s.roots @ p.b[np.r_[on2, br2]].T).max(1) < 1e-6
    num = [exact(o, b, False) for o, b in ((on, br), (on2, br2))]
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    I = np.flatnonzero(H8)
    q = [(i, j) for i, j in itertools.combinations_with_replacement(I, 2) if np.abs((p.f[i] + p.f[j]) @ p.S.T).max() < 1e-6][::7]
    a, b = (f(np.array([p.f[i] + p.f[j] for i, j in q]), np.array([p.fr[i] + p.fr[j] for i, j in q])) for f in num)
    print("status", r.status, "| large", len(on2), "of", n, "breakers", len(br2), "of", m, "| rank", rank(on2, br2), "roots left", left.sum(), "| values^2", r.x[:k][y].min().round(3), "to 1 | one pair in 7: same number of breakers", (a == b).mean().round(3), "of", len(q))
    pickle.dump((on2.tolist(), br2.tolist(), z[2]), open(B.D + out, "wb"))


def light(x, MR, n):
    best()
    B.light(10, 0, 0, "end8_point.pkl", x, MR, n)


def exact(on, br, with_s=True):
    """least number of breakers (0, 1, 2; 9 = more) that joins a total (left, right) when any number of large scalars may enter: left charges and right labels in the lattice of the large values, S and the picture changes"""
    J = lambda q, r: np.c_[np.round(72 * np.atleast_2d(q)), np.atleast_2d(r)].astype(np.int64)
    c = B.changes()
    b = BE.basis(np.vstack([J(p.b[on], p.br[on]), *([J(p.b[Js], p.br[Js])] if with_s else []), J(np.zeros((len(c), 33)), c)])).astype(float)
    inv = np.linalg.pinv(b)
    x = J(p.b[br], p.br[br])
    x = np.unique(np.vstack([x, -x]), axis=0)
    steps = [np.zeros((1, x.shape[1]), np.int64), x, np.unique((x[:, None] + x[None]).reshape(-1, x.shape[1]), axis=0)]

    def number(q, r):
        q, out = J(q, r), np.full(len(np.atleast_2d(q)), 9)
        for n, L in enumerate(steps):
            for y in L:
                z = (q + y).astype(float)
                k = np.round(z @ inv)
                out[(np.abs(k @ b - z).max(1) < 1e-3) & (out == 9)] = n
        return out
    return number


def neutrinos(on, br, x, MR, seeds, high=6):
    """light neutrinos by m = D (1 / N) D^T: N = all neutral fermions, D = coupling to one Higgs scalar with first-order top; sizes x^n v^b, numbers of order one. n up to 4 is computed (up to 2 with breakers); above that the exact charges say b, and n is put equal to HIGH"""
    import mpmath as mp
    mp.mp.dps = 60
    v, O, number = MR / MS, Orders(p.b[on], p.br[on]), exact(on, br)
    B1 = list({tuple(np.round(72 * c * p.b[i]).astype(int)) + tuple(c * p.br[i]): (c * p.b[i], c * p.br[i]) for i in br for c in (1, -1)}.values())
    B2 = [(a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(B1, 2)]

    def size(q, h, extra=0):
        b = int(number(q, h)[0])
        if b == 9:
            return 0.
        if b == 0:
            n = O.after(q, h, extra) if extra else O.least(q, h)
        else:
            n = min((O.after(q + a, h + c, b + extra) for a, c in (B1, B2)[b - 1]), default=9)
        return x**(n if n < 9 else high) * v**b
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
    uo, K = np.array([-1, 0, 1, 0]), B.KIND
    I = {"Q": (at(K["Q"]), at(-K["Q"])), "u": (at(uo), at(-uo)), "L": (at(K["L"]), at(-K["L"]))}
    T = {q: np.array([[size(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) for j in J] for i in A]).reshape(len(A), len(J)) for q, (A, J) in I.items()}
    N, terms = at([0, 0, 0, 0]), p.tops()[2]
    MN = np.zeros((len(N),) * 2)
    for a, b in itertools.combinations_with_replacement(range(len(N)), 2):
        MN[a, b] = MN[b, a] = size(p.f[N[a]] + p.f[N[b]], p.fr[N[a]] + p.fr[N[b]])
    from scipy.optimize import linear_sum_assignment
    c = np.array([number(p.f[N] + p.f[i], p.fr[N] + p.fr[i]) for i in N])
    i, j = linear_sum_assignment(np.where(c < 9, c, 100))
    D, out = {}, [("neutral fermions by breakers in their mass", sorted(Counter(c[i, j].tolist()).items()))]
    for seed in range(seeds):
        R = np.random.default_rng(seed)
        rnd = lambda A, R=R: A * R.uniform(.5, 1.5, A.shape) * R.choice([-1, 1], A.shape)
        U = {}
        for q, t in T.items():
            n, c = t.shape
            Q_ = mp.qr(mp.matrix(rnd(t).tolist()), mode="full")[0] if c else mp.eye(n)
            U[q] = np.array([[float(Q_[a, b]) for a in range(n)] for b in range(c, n)])
        k = rnd(MN)
        k = mp.matrix((np.triu(k) + np.triu(k, 1).T).tolist())
        inv = None
        for h in sorted({z for *_, z in terms}):
            Y = np.zeros((len(I["Q"][0]), len(I["u"][0])))
            for i, j, z in terms:
                if z == h:
                    Y[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = R.uniform(.5, 1.5)
            top = np.linalg.svd(U["Q"] @ Y @ U["u"].T)[1][0]
            if top < .3:
                continue
            if h not in D:
                D[h] = np.array([[size(p.f[i] + p.f[j] + p.b[h], p.fr[i] + p.fr[j] + p.br[h], 1) for j in N] for i in I["L"][0]])
            inv = inv or mp.inverse(k)
            m = mp.matrix((U["L"] @ rnd(D[h])).tolist())
            z = sorted(abs(e) * 174**2 / MS * 1e9 for e in mp.eigsy(m * inv * m.T, eigvals_only=True))
            out.append((int(h), round(float(top), 2), [mp.nstr(e, 2) for e in z]))
    return out


def nus(a, b, seeds=3, high=6):
    """neutrinos at the different points under 1 found by forces (local/nolock/end8_forces.txt)"""
    import re
    seen, todo = set(), []
    for y, t in zip(ordered(), [t for t in open(B.D + "end8_forces.txt") if "MISS" in t or "under 1 TeV" in t], strict=True):
        assert str(y[2]) in t and f"on {len(y[0])} " in t
        c = re.search(r"MISS (\S+) MR (\S+) .*(masses.*)", t)
        if c and float(c[1]) < 1 and (y[2], len(y[0]), c[3]) not in seen:
            seen.add((y[2], len(y[0]), c[3]))
            todo.append((float(c[1]), float(c[2]), y))
    todo.sort(key=lambda y: y[0])
    print("different points", len(todo))
    for miss, MR, y in todo[int(a):int(b)]:
        print("  kind", y[2], "on", len(y[0]), "miss", miss, f"MR {MR:.1e}", "| Higgs, top, light neutrinos in eV", neutrinos(np.array(y[0]), np.array(y[1]), .6, MR, int(seeds), float(high)), flush=True)


def dial(name, x, eps, seeds=3, extra=2, high=6):
    """S with its own size EPS (in units of M), the large scalars with size X: any mass is x^n v^b EPS^(4 |k|) M, k = powers of S^4 (S^4 is the only new neutral product). b from the exact charges for k = 0, 1, -1; n computed for k = 0, put equal to EXTRA for k = 1, -1. Forces, top and light neutrinos"""
    import mpmath as mp
    from build_nolock_hand import SM, A, above
    from scipy.optimize import linear_sum_assignment
    mp.mp.dps = 60
    z = pickle.load(open(B.D + name, "rb"))
    on, br, x = np.array(z[0]), np.array(z[1]), float(x)
    O, number = Old(p.b[on], p.br[on], 4), exact(on, br, False)
    B1 = list({tuple(np.round(72 * c * p.b[i]).astype(int)) + tuple(c * p.br[i]): (c * p.b[i], c * p.br[i]) for i in br for c in (1, -1)}.values())
    B2 = [(a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(B1, 2)]
    S4, R4 = p.b[Js].sum(0), p.br[Js].sum(0)

    def size(q, h, more=0):
        """list of (n, b, k)"""
        out, b = [], int(number(q, h)[0])
        if b < 9:
            n = (O.after(q, h, more) if more else O.least(q, h)) if b == 0 else min((O.after(q + a, h + c, b + more) for a, c in (B1, B2)[b - 1]), default=9)
            out.append((n if n < 9 else float(high), b, 0))
        if b:
            c = min(int(number(q + k * S4, h + k * R4)[0]) for k in (1, -1))
            if c < b:
                out.append((float(extra), c, 1))
        return out
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
    uo, K = np.array([-1, 0, 1, 0]), B.KIND
    I = {"d": (at(K["d"]), at(-K["d"])), "L": (at(K["L"]), at(-K["L"])), "Q": (at(K["Q"]), at(-K["Q"])), "u": (at(uo), at(-uo)), "e": (at(K["e"]), at(-K["e"]))}
    pairs = lambda I_, J_, h=None: [[size(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) if h is None else size(p.f[i] + p.f[j] + p.b[h], p.fr[i] + p.fr[j] + p.br[h], 1) for j in J_] for i in I_]
    T, N, terms = {q: pairs(*y) for q, y in I.items()}, at([0] * 4), p.tops()[2]
    low = {(a, b): size(p.f[a] + p.f[b], p.fr[a] + p.fr[b]) for a, b in itertools.combinations_with_replacement(N, 2)}
    MN = [[low[min(a, b), max(a, b)] for b in N] for a in N]
    m = g.masses(O)
    push = [((g.slopes(a) if real else g.slopes(a) + g.slopes(b))[:3], n) for (a, b), (_x, _y, o, real) in m.items() for n in o]
    E8 = sum(((g.slopes(a) if x_ > y_ else g.slopes(b))[:3] * abs(x_ - y_) for (a, b), (x_, y_, _o, real) in m.items() if any(a[5:]) and not real), np.zeros(3))
    F8 = [find(p.f, [0], -1), find(p.f, [1], -1)]
    o8 = B.sizes(Orders(p.b[on], p.br[on]).table(*F8) * 1.)                # one S and n - 1 large ones
    PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}
    print("point", name, "large", len(on), "x", x, "| orders of the eights", np.round(o8, 1).tolist(), flush=True)
    for ep in map(float, eps.split(",")):
        val = lambda t, v, ep=ep: np.array([[max((x**n * v**b * ep**(4 * k) for n, b, k in y), default=0.) for y in r] for r in t]).reshape(len(t), -1)
        me, top = MS * ep * x**(o8 - 1), (99,)
        for q in range(500, 880, 2):
            MR = 10**(q / 50)
            ms = {nm: sorted(MS * np.exp(-B.sizes(-np.log(np.maximum(val(t, MR / MS), 1e-43))))) if t and t[0] else [] for nm, t in T.items() if nm in I}
            a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
            for nm, z_ in ms.items():
                a = a - sum((2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w, 91.19)) for w in z_ if w < MR), np.zeros(3))
            lg = np.log(MS / MR)
            r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
            for y, n in push:
                r3 = r3 - y / (2 * np.pi) * (min(lg, -n * np.log(x)) if n < 9 else lg)
            for w in me:
                r3 = r3 - E8 / 4 / (2 * np.pi) * min(lg, np.log(MS / w))
            if min(w for z_ in ms.values() for w in z_) > 1e3:
                top = min(top, ((r3.max() - r3.min()) / 2, MR, r3.round(1).tolist(), {nm: [f"{w:.0e}" for w in z_] for nm, z_ in ms.items()}), key=lambda y: y[0])
        if len(top) == 1:
            print("  S", ep, "a pair under 1 TeV everywhere")
            continue
        v, al, nu = top[1] / MS, np.mean(top[2]), []
        a8 = al - 26 / (2 * np.pi) * np.log(MS / me.min())
        for seed in range(int(seeds)):
            R = np.random.default_rng(seed)
            rnd = lambda M_, R=R: M_ * R.uniform(.5, 1.5, M_.shape) * R.choice([-1, 1], M_.shape)
            U = {}
            for q in "QuL":
                t = rnd(val(T[q], v))
                n, c = t.shape
                Q_ = mp.qr(mp.matrix(t.tolist()), mode="full")[0]
                U[q] = np.array([[float(Q_[a, b]) for a in range(n)] for b in range(c, n)])
            k = rnd(val(MN, v))
            inv = None
            for h in sorted({z_ for *_, z_ in terms}):
                Y = np.zeros((len(I["Q"][0]), len(I["u"][0])))
                for i, j, z_ in terms:
                    if z_ == h:
                        Y[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = R.uniform(.5, 1.5)
                yt = np.linalg.svd(U["Q"] @ Y @ U["u"].T)[1][0]
                if yt < .3:
                    continue
                if h not in T:                                             # couplings L N H
                    T[h] = pairs(I["L"][0], N, h)
                inv = inv or mp.inverse(mp.matrix((np.triu(k) + np.triu(k, 1).T).tolist()))
                w = mp.matrix((U["L"] @ rnd(val(T[h], v))).tolist())
                nu.append((int(h), round(float(yt), 2), [mp.nstr(abs(e), 2) for e in sorted((e * 174**2 / MS * 1e9 for e in mp.eigsy(w * inv * w.T, eigvals_only=True)), key=abs)]))
        c = np.array([[min((b + 1e-3 * k_ for n, b, k_ in y), default=100.) for y in r] for r in MN])
        i, j = linear_sum_assignment(c)
        print("  S", ep, f"miss {top[0]:.2f} MR {top[1]:.1e} 1/alpha {top[2]} eights {me.min():.0e} GeV, 1/alpha of SU(8) there {a8:.1f} masses {top[3]}\n     neutral fermions by breakers", sorted(Counter(c[i, j].round().astype(int).tolist()).items()), "| Higgs, top, light neutrinos in eV", nu, flush=True)


def scale():
    """Sp(8) at one loop from the string (1/alpha = A): SU(8) with 28 + 4 antieights to v_S, b = 26; Sp(8) with 28 and eights to x^3 v_S, b = 15; with the 28 to its mass v_S^2 / (x^2 M), b = 49/3; pure below, b = 55/3"""
    x, w = .6, 2 * np.pi
    for ep, a in ((.002, 34.2), (.003, 34.6), (.005, 35.4), (.01, 36.6), (.02, 37.7)):
        v, m8, m28 = MS * ep, MS * ep * x**3, MS * ep**2 / x**2
        a8 = a - 26 / w * np.log(MS / v) - 15 / w * np.log(v / m8)
        a28 = a8 - 49 / 3 / w * np.log(m8 / m28)
        L = m28 * np.exp(-w * a28 / (55 / 3)) if a28 > 0 else m8 * np.exp(-w * a8 / (49 / 3))
        print(f"S {ep} v_S {v:.1e} eights {m8:.1e} GeV, 1/alpha there {a8:.1f}, 28 {m28:.1e}, Sp(8) strong at {L:.1e} GeV")


if __name__ == "__main__":
    print("scalar 28: entries per weight", Counter(len(find(p.b, z)) for z in itertools.combinations(range(8), 2)), "visible labels", np.round(p.b[Js[0]] @ g.all[:5].T).astype(int).tolist(), "| fermions 28, antieights, 70 per weight:", len(find(p.f, [0, 1])), len(find(p.f, [0], -1)), len(find(p.f, range(4))), flush=True)
    B.Orders, B.strong = Orders, strong
    globals()[sys.argv[1]](*sys.argv[2:])
