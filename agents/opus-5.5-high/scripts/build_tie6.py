# ruff: noqa: E501, E731, E741
"""build-tie6: which products of the scalars of D17 give mass to its sextets of SU(4), to all orders, and what that asks of the forces.
Needs only data/build_color.json.  Commands: allorders, dterm, tie, fit (point one); charge, symmetric, save (point two); every, broken, rest, tied (the protected vacuum); proton.
The control of `every`: the 23 scalars of build-color give no protected field, as `allorders` finds by another method."""
import collections
import itertools
import json
import subprocess
import sys
from pathlib import Path

import build_color as K
import build_deep as B
import build_nosusytop as N
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

C, HERE = collections.Counter, Path(__file__).resolve().parents[1] / "data"


def load(name):
    f = HERE / name
    return json.loads(f.read_text() if f.exists() else subprocess.run(["git", "show", f"HEAD:agents/opus-5.5-high/data/{name}"], capture_output=True, text=True, check=True).stdout)


def d17():
    """string, charges of our forces, SU(4) x SU(2) x SU(2)R rows, the 23 large scalars, breakers, plain singlets"""
    D = load("build_color.json")
    s = D["string D17"]
    V1, V2, d = ([np.array(v) for v in s[k]] for k in ("V1", "V2", "d"))
    st = N.NoSusy(V1, V2, s["phase"], d)
    key = {(st.b.nm[i], tuple(st.b.raw[i].reshape(-1).tolist())): i for i in range(len(st.b.nm))}
    large = np.array([key[x["class"], tuple(x["left vector x 108"])] for x in D["large scalars"]])
    al = [(n, a) for n, a in B.algebra(st.roots) if np.abs(a[:, :8]).max() > 1e-6]
    a4 = next(a for n, a in al if n == "D3")
    two = [a for n, a in al if n == "A1" and np.abs(st.b.X[large] @ a.T).max() < 1e-6]
    H = np.vstack([a for n, a in B.algebra(st.roots) if n == "A7"])
    return st, a4, two, H, large


def shortest(tx, th, X, h, cost=None, top=60):
    """least product of these scalars (and conjugates) that completes a mass term: charges tx, momentum th (sixths) of the two fermions.
    k scalars bring k - 1 units of right-moving momentum; the total must be a multiple of 3 in each plane.  Returns the powers or None if no product of any length exists"""
    n = len(X)
    tx, X = np.round(tx, 9), np.round(X, 9)
    u, sv, vt = np.linalg.svd(X, full_matrices=False)                     # the 22 charge equations, reduced
    r = (sv > 1e-7).sum()
    if np.abs(tx - (tx @ vt[:r].T) @ vt[:r]).max() > 1e-6:
        return None
    # n+ (n), n- (n), m+ (3), m- (3), p
    A1 = np.hstack([X @ vt[:r].T, ]).T
    A = np.vstack([np.hstack([A1, -A1, np.zeros((r, 7))]),
                   np.hstack([h.T / 6, -h.T / 6, 3 * np.eye(3), -3 * np.eye(3), np.zeros((3, 1))]),
                   np.r_[np.ones(2 * n), -3 * np.ones(6), -2][None]])
    b = np.r_[-tx @ vt[:r].T, -th / 6, 1]
    c = np.r_[np.tile(np.ones(n) if cost is None else cost, 2), np.zeros(7)]
    z = milp(c, constraints=LinearConstraint(A, b - 1e-6, b + 1e-6), integrality=np.ones(2 * n + 7), bounds=Bounds(0, top), options={"time_limit": 20})
    if z.x is None:
        assert z.status == 2, z.message                                  # 2: no solution within the bound; `Lattice` says it without bound
        return None
    x = np.round(z.x).astype(int)
    assert np.abs(A @ x - b).max() < 1e-5
    return x[:n] - 0, x[n:2 * n]


def steps(O):
    """orders of the masses from the least orders of the entries: least total of k entries in different rows and columns"""
    n, tot = len(O), [0.]
    big = 1e4
    M = np.where(np.isfinite(O), O, big)
    for k in range(1, n + 1):
        m = n - k                                                        # m rows and m columns are left out
        P = np.block([[M, np.zeros((n, m))], [np.zeros((m, n)), np.full((m, m), 1e6)]]) if m else M
        i, j = linear_sum_assignment(P)
        tot.append(P[i, j].sum())
    d = np.diff(tot)
    return [float(x) if x < big / 2 else float("inf") for x in d]


def sextets(st, a4, two):
    """fields with one weight of the 6 and with the opposite one, without weak charges"""
    m = next(i for i in range(3) if (np.round(a4 @ a4.T)[i] != 0).sum() == 3)
    W = np.round(st.f.X @ np.vstack([a4, *two]).T).astype(int)
    x = np.zeros(W.shape[1], int)
    x[m] = 1
    return [[i for i in range(len(W)) if (g * W[i] == x).all()] for g in (1, -1)]


def allorders():
    st, a4, two, H, large = d17()
    hf, hb = K.right(st.f, True), K.right(st.b, False)
    I, J = sextets(st, a4, two)
    print("sextets (class, copies):", [(st.f.nm[i], int(st.f.m[i])) for i in I])
    O = np.full((len(I), len(J)), np.inf)
    for a, i in enumerate(I):
        for b, j in enumerate(J):
            z = shortest(st.f.X[i] + st.f.X[j], hf[i] + hf[j], st.b.X[large], hb[large])
            if z:
                O[a, b] = sum(z[0]) + sum(z[1])
    print("least number of large scalars in each entry (inf: none of any length)")
    print(" ", [st.f.nm[j] for j in J])
    for a, i in enumerate(I):
        print("  ", st.f.nm[i], O[a])
    a, b = (np.repeat(np.arange(len(L)), st.f.m[L]) for L in (I, J))
    print("orders of the nine masses:", steps(O[np.ix_(a, b)]))


def dterm():
    """D = 0 with the one-loop term of the anomalous force: sum X |v|^2 = -+ (g M_P)^2 / (192 pi^2) tr X, X orthonormal charges with roots of length^2 2.
    The coefficient is the one of a supersymmetric string; without partners it is an estimate and its sign is open"""
    from scipy.optimize import linprog
    st, a4, two, H, large = d17()
    tr = st.f.m @ st.f.X
    roots = np.abs(st.roots @ tr).max()
    print("trace of the charges: length", round(float(np.linalg.norm(tr)), 4), "; along the unbroken roots", round(float(roots), 6), "; bosons", round(float(np.linalg.norm(st.b.m @ st.b.X)), 4))
    if np.linalg.norm(tr) < 1e-6:
        return
    X = st.b.X[large]
    for s in (1, -1):
        u, sv, vt = np.linalg.svd(np.vstack([X, tr]), full_matrices=False)
        A = X @ vt[sv > 1e-6].T
        z = linprog(np.ones(len(X)), A_eq=A.T, b_eq=-s * tr @ vt[sv > 1e-6].T, method="highs")
        g = np.sqrt(4 * np.pi / 42)
        unit = g * 2.435e18 / np.sqrt(192 * np.pi**2)
        print("  sign", s, "|", z.message[:40], "| least sum |v|^2 in units of (g M_P)^2 / 192 pi^2:", None if z.x is None else round(z.fun, 3), "| unit", f"{unit:.2e} GeV", "" if z.x is None else ("| values v in GeV " + " ".join(f"{unit * x**.5:.1e}" for x in z.x)))
        if z.x is not None:
            t = linprog(np.r_[np.zeros(len(X)), -1], A_eq=np.hstack([A.T, np.zeros((A.shape[1], 1))]), b_eq=-s * tr @ vt[sv > 1e-6].T, A_ub=np.hstack([-np.eye(len(X)), np.ones((len(X), 1))]), b_ub=np.zeros(len(X)), bounds=[(0, 1e4)] * len(X) + [(0, None)], method="highs")
            print("    largest value that all can reach at once (they may grow together along D = 0):", t.x[-1] if t.x is not None else t.message)


K.ABOVE |= {"left": K.L8, "pairs": np.array([16 / 3] * 3)}
K.BELOW |= {"left": np.array([0, 16 / 3, 0]), "pairs": np.array([80 / 9, 16 / 3, 16 / 3])}


def masses(e, M=2.9e17, heavy=True, light=(5, 5, 6, 6), under=(5, 5), coef=(1, 1, 1)):
    """every spare of D17 at M x e^(number of scalars); coef multiplies the masses of order 1, 3 and of the light sextets"""
    m = [coef[0] * M * e, coef[1] * M * e**3]
    F = [("six", 5, 5, m[1]), ("two", 3, 3, m[1]), ("big", 1, 1, m[1]), ("hid", 1, 1, m[1])]
    if heavy:
        F += [("two", 8, 8, m[0]), ("left", 1, 1, m[0]), ("pairs", 1, 1, m[0])]
    return F + [("six", 1, 0, coef[2] * M * e**k) for k in light] + [("six", 0, 1, coef[2] * M * e**k) for k in under]


def root(**k):
    g = lambda e: (lambda r: None if r is None else r[3] - r[2])(K.stair(masses(e, **k)))
    E = np.geomspace(.003, .9, 40)
    G = [g(e) for e in E]
    for a, b, x, y in zip(E, E[1:], G, G[1:], strict=False):
        if x is not None and y is not None and x * y <= 0:
            for _ in range(12):
                c = (a * b)**.5
                a, b = (c, b) if g(c) * x > 0 else (a, c)
            return a
    return None


def tie():
    print("one step e for every scalar; number written before: e = 0.17, honest range 0.06 to 0.5; meeting = off within 1")
    for e in (.01, .02, .04, .06, .1, .17, .3, .5):
        r = K.stair(masses(e))
        q = K.stair(masses(e, heavy=False))
        print(f"  e {e}: rest at {2.9e17 * e**3:.1e}, sextets at {2.9e17 * e**5:.1e} and {2.9e17 * e**6:.1e} |", K.tell(r), "| without the first-order masses:", K.tell(q))
    print("e that closes the forces:")
    for t, k in (("as computed", {}), ("the two under M_R of order 6", {"under": (6, 6)}), ("first-order masses at the string scale", {"heavy": False}), ("M five times larger", {"M": 1.45e18}), ("light sextets 10 times lighter", {"coef": (1, 1, .1)}), ("light sextets 100 times lighter", {"coef": (1, 1, .01)}), ("rest 10 times heavier, light 10 times lighter", {"coef": (1, 10, .1)})):
        e = root(**k)
        print("  ", t, "|", "none" if e is None else f"e = {e:.3f} | " + K.tell(K.stair(masses(e, **k))))


def fields(st, a4, two, H):
    """fermion fields (highest weight, one entry per copy) of every charged kind of SU(4) x SU(2) x SU(2) x SU(8): {kind: list of 22-vectors without the part along these forces}"""
    R = np.vstack([a4, *two, H])
    P = np.eye(22) - R.T @ np.linalg.solve(R @ R.T, R)
    W, out = np.round(st.f.X @ R.T).astype(int), collections.defaultdict(list)
    for i, x in enumerate(W):
        if x.any() and x.min() >= 0:
            out[tuple(x.tolist())] += [P @ st.f.X[i]] * int(st.f.m[i])
    return {k: np.array(v) for k, v in out.items()}, R


def charge(seconds="80"):
    """is there a combination c of the 13 charges outside our forces and the hidden one, free of the one-loop term, under which every spare except four sextets can pair (opposite c) and four sextets cannot?"""
    import time
    t0 = time.time()
    st, a4, two, H, large = d17()
    F, R = fields(st, a4, two, H)
    tr = st.f.m @ st.f.X
    start = null(np.vstack([R, tr]))
    print("charges outside, free of the one-loop term:", len(start))
    for k, v in F.items():
        print("  ", k, len(v))
    m = next(i for i in range(3) if (np.round(a4 @ a4.T)[i] != 0).sum() == 3)
    o = [i for i in range(3) if i != m]
    key = lambda four=0, l=0, r=0, h=None: tuple(np.r_[[1 if (four == 1 and i == o[0]) or (four == -1 and i == o[1]) or (four == 6 and i == m) else 0 for i in range(3)], [l, r], [0] * 7 if h is None else h].tolist())
    hid = [k for k in F if any(k[5:]) and (k[3] or k[4])]
    print("   hidden and charged under ours:", hid)
    jobs = []                                                            # (kind, vectors that must pair, partners or None for real kinds)
    for l, r in ((1, 0), (0, 1)):
        a, b = F.get(key(1, l, r), []), F.get(key(-1, l, r), [])
        jobs.append(("families " + "LR"[r], *((a, b) if len(a) < len(b) else (b, a))))
    for w in ((1, 0), (0, 1)):
        v = [x for k in hid if (k[3], k[4]) == w for x in F[k]]
        if v:
            jobs.append((f"hidden doublets {w}", np.array(v), None))
    jobs.append(("(2,1,2)", F[key(0, 1, 1)], None))
    S = {b"": start}
    for nm, a, b in jobs:
        S = pairings(S, a, b, t0 + float(seconds))
        print("  after", nm, f"({len(a)} to pair): different spaces of charges", len(S), "by dimension", dict(C(len(x) for x in S.values())), f"{time.time() - t0:.0f} s", flush=True)
    six, res = F[key(6)], C()
    good = []
    for x in S.values():
        q = six @ x.T
        G = np.abs(q[:, None] + q[None]).max(2) < 1e-6
        i, j = linear_sum_assignment(-G.astype(int))
        res[len(x), len(six) - int(G[i, j].sum())] += 1
        good.append((len(six) - int(G[i, j].sum()), len(x), x))
    print("  (dimension, sextets that stay without mass to all orders): number", dict(sorted(res.items())))
    return st, R, F, good, large


def null(A):
    u, sv, vt = np.linalg.svd(np.atleast_2d(A))
    return vt[(sv > 1e-8).sum():]


def cut(x, t):
    """the part of the space x orthogonal to t"""
    y = x @ t
    if np.abs(y).max() < 1e-7:
        return x
    return null(y[None]) @ x


def pairings(S, a, b, end):
    """all ways of pairing every field of a (with b, or among themselves, a field with itself included), as spaces of charges left; equal spaces are kept once, zero spaces dropped"""
    import time
    state = {(k, frozenset(range(len(a))), frozenset(range(len(b))) if b is not None else None): x for k, x in S.items()}
    out = {}
    while state:
        new = {}
        for (_, left, free), x in state.items():
            assert time.time() < end, "time"
            if not left:
                out[name(x)] = x
                continue
            # the first field left; if it is already neutral-paired nothing is cut
            i = min(left)
            for j in (free if b is not None else left):
                y = cut(x, a[i] + (b[j] if b is not None else a[j]))
                if len(y):
                    new[name(y), left - {i} - (set() if b is not None else {j}), free - {j} if b is not None else None] = y
        state = new
    return out


def name(x):
    return np.round(x.T @ x, 5).__add__(0.).tobytes()


def weights(st, R):
    """{kind: (fields with the highest weight, fields with the opposite weight)} for the kinds charged under our forces"""
    W, out = np.round(st.f.X @ R.T).astype(int), {}
    for x in sorted({tuple(v) for v in W.tolist() if min(v) >= 0 and any(v[:5])}):
        out[x] = [[i for i in range(len(W)) if (g * W[i] == x).all()] for g in (1, -1)]
    return out


def hidden28(st, R):
    """the four weights of the scalar (28) that add to zero"""
    F = np.round(st.b.X @ R.T).astype(int)
    G = np.linalg.inv(np.round(R[5:] @ R[5:].T))
    ch = [i for i in range(len(F)) if not F[i, :5].any() and F[i].any()]
    return np.array(next(c for c in itertools.combinations(ch, 4) if not sum(F[i] for i in c).any() and all(F[i, 5:] @ G @ F[j, 5:] < 0 for i, j in itertools.combinations(c, 2))))


def symmetric(seconds="85"):
    """for every charge that protects four sextets or more: the vacuum with only the scalars neutral under it"""
    import time
    st, R, F, good, large = charge()
    t0 = time.time()
    P = np.eye(22) - R.T @ np.linalg.solve(R @ R.T, R)
    four = hidden28(st, R)
    print("28 neutral:", C((n, bool(np.abs(x @ P @ st.b.X[four[0]]).max() < 1e-6)) for n, d, x in good if n >= 4))
    ne = B.neutral(st, R)
    T, hf, hb, kinds = N.Terms(st), K.right(st.f, True), K.right(st.b, False), weights(st, R)
    rows = []
    for n, d, x in sorted(good, key=lambda g: -g[0]):
        if n < 4 or np.abs(x @ P @ st.b.X[four[0]]).max() > 1e-6:
            continue
        s = np.r_[ne[(np.abs(st.b.X[ne] @ x.T) < 1e-6).all(1)], four]
        on, fi = B.point(st, st.b.X[s])
        on = s[on]
        rt, rk = B.stay(st, on)
        ok4 = set(four) <= set(on)
        print(f"  protects {n}, dimension {d}: neutral scalars {len(s)}, on with D = 0 {len(on)}, 28 on {ok4}, D term {fi:.2f}, roots {len(rt)}, rank {rk} (9 is ours and Sp(8))", end="", flush=True)
        if not ok4 or time.time() - t0 > float(seconds):
            print()
            continue
        pr = B.matrix(st, on, T)
        res = {}
        for k, (a, b) in kinds.items():
            if a and b:
                r = K.ranks(st, on, a, b, pr, hf, hb)
                if r[2] < min(r[0], int(st.f.m[b].sum())):
                    res[k] = r, int(st.f.m[b].sum())
        rows.append((n, d, x, on, res))
        print(" | not all massive by one or three scalars (fields, by one, by three), mirrors:", res)
    return st, R, rows


SIX, TWO = (1, *[0] * 11), (0, 0, 0, 1, 1, *[0] * 7)


def orders(st, L, X, h, cost=None):
    """orders of the masses of a real kind L = (fields, opposite) with these scalars, to all orders"""
    O = np.full((len(L[0]), len(L[1])), np.inf)
    hf = K.right(st.f, True)
    for a, i in enumerate(L[0]):
        for b, j in enumerate(L[1]):
            z = shortest(st.f.X[i] + st.f.X[j], hf[i] + hf[j], X, h, cost)
            if z:
                O[a, b] = (np.ones(len(X)) if cost is None else cost) @ (z[0] + z[1])
    a, b = (np.repeat(np.arange(len(v)), st.f.m[v]) for v in L)
    return steps(O[np.ix_(a, b)])


def save():
    """vacua kept by a charge in which only (6,1,1) and (2,1,2) miss a mass at three scalars and no force is left except that charge"""
    st, R, rows = symmetric("70")
    keep, seen = [], set()
    for n, _, x, on, res in rows:
        rt, rk = B.stay(st, on)
        if set(res) <= {SIX, TWO} and rk == 10 and tuple(sorted(on)) not in seen:
            seen.add(tuple(sorted(on)))
            keep.append({"protected": n, "charge": np.round(x[0], 6).tolist(), "scalars": [{"class": st.b.nm[i], "left vector x 108": st.b.raw[i].reshape(-1).tolist()} for i in on], "index": [int(i) for i in on]})
    (HERE / "build_tie6.json").write_text(json.dumps(keep, indent=0))
    print("kept", len(keep))


class Lattice:
    """exact: which mass terms can be completed by some product, of any length, of these scalars.  Integer vectors (24 left numbers x 108, 3 momenta in sixths, parity of the number of insertions)"""

    def __init__(self, raw, h):
        G = [[int(v) for v in (*x, *y, 1)] for x, y in zip(raw, h, strict=True)]
        G += [[0] * 24 + [18 * (a == b) for b in range(3)] + [1] for a in range(3)] + [[0] * 27 + [2]]
        self.B = []                                                      # echelon basis over the integers
        for c in range(28):
            piv = None
            for g in [g for g in G if g[c]]:
                if piv is None:
                    piv = g
                    continue
                while g[c]:
                    q = piv[c] // g[c]
                    piv[:], g[:] = g[:], [x - q * y for x, y in zip(piv, g, strict=True)]
            if piv is not None:
                self.B.append((c, piv))
                G = [g for g in G if g is not piv]

    def has(self, raw, h, used=0):
        """used: insertions already counted in raw and h"""
        t = [-int(v) for v in (*raw, *h)] + [1 - used]
        for c, b in self.B:
            if t[c] % b[c]:
                return False
            q = t[c] // b[c]
            t = [x - q * y for x, y in zip(t, b, strict=True)]
        return not any(t)


def rank(st, L, ok):
    a, b = (np.repeat(np.arange(len(v)), st.f.m[v]) for v in L)
    rng = np.random.default_rng(2)
    M = np.array([[ok[x, y] for y in b] for x in a]) * rng.normal(size=(len(a), len(b)))
    return int(np.linalg.matrix_rank(M))


def every():
    """each kept vacuum: masses allowed to all orders without the breaker, and with two and four breaker fields"""
    st, a4, two, H, large = d17()
    R = np.vstack([a4, *two, H])
    L, hb, hf, raw = weights(st, R), K.right(st.b, False), K.right(st.f, True), st.b.raw.reshape(len(st.b.nm), -1)
    fraw = st.f.raw.reshape(len(st.f.nm), -1)
    br, q = breakers(st, R, a4, two, H)
    W = np.round(st.b.X @ R.T).astype(int)
    pairs = {}
    for i, j in itertools.product(br, br):
        for g in (1, -1):
            if not (W[i] + g * W[j]).any() and (g > 0 or i != j):
                v = tuple(raw[i] + g * raw[j]) + tuple(hb[i] + g * hb[j])
                pairs.setdefault(v, (int(i), g * int(j)))
                pairs.setdefault(tuple(-x for x in v), (int(-i), -g * int(j)))
    print("breakers", dict(C((st.b.nm[i], tuple(W[i, 3:5].tolist())) for i in br)), "| different neutral products of two that are not trivial", len(pairs))
    sets = [("the 23 of build-color", large)] + [(f"vacuum {n}", np.array(v["index"])) for n, v in enumerate(load("build_tie6.json"))]
    for tag, on in sets:
        x = Lattice(raw[on], hb[on])
        for k, t in ((SIX, "(6,1,1)"), (TWO, "(2,1,2)")):
            I, J = L[k]
            free, with2 = (np.zeros((len(I), len(J)), bool) for _ in range(2))
            for a, i in enumerate(I):
                for b, j in enumerate(J):
                    r, h = fraw[i] + fraw[j], hf[i] + hf[j]
                    free[a, b] = with2[a, b] = x.has(r, h)
                    if not free[a, b]:
                        with2[a, b] = any(x.has(r + np.array(v[:24]), h + np.array(v[24:])) for v in pairs)
            n = int(st.f.m[I].sum())
            print(f"  {tag} | {t}: {n} fields, without mass to all orders {n - rank(st, L[k], free)}, with two breaker fields {n - rank(st, L[k], with2)}", flush=True)


def six_y(st, q):
    """charges (colour, colour, 2 T3, 6 Y) of all fermions, integers"""
    y = 6 * np.round(st.f.X @ q[3], 6)
    return np.hstack([np.round(st.f.X @ q[:3].T), np.round(y)[:, None]]).astype(int)


def broken(first="0", last="4"):
    """kept vacua with the breaker on: D = 0, forces, ups, and how many breaker fields the masses of the spare d and L need, to all orders in the large scalars"""
    st, a4, two, H, large = d17()
    R = np.vstack([a4, *two, H])
    hb, hf, raw, fraw = K.right(st.b, False), K.right(st.f, True), st.b.raw.reshape(len(st.b.nm), -1), st.f.raw.reshape(len(st.f.nm), -1)
    br, q = breakers(st, R, a4, two, H)
    T, Wq, hid = N.Terms(st), six_y(st, q), np.abs(st.f.X @ H.T).max(1) > 1e-6
    for n, v in list(enumerate(load("build_tie6.json")))[int(first):int(last)]:
        on = np.array(v["index"])
        s = np.r_[on, br]
        al, fi = B.point(st, st.b.X[s])
        s = s[al]
        rt, rk = B.stay(st, s)
        bs = np.array([i for i in s if i in set(br)])
        print(f"vacuum {n}: with the breaker {len(s)} scalars on ({len(on) - np.isin(on, s).sum()} of the large ones off), breakers {sorted(st.b.nm[i] for i in bs)} with signs {sorted(np.round(st.b.X[bs] @ two[1][0], 2).tolist())}; D term {fi:.2f}; roots {len(rt)} (8 ours, 8 of Sp(8)), rank {rk}")
        pr = B.matrix(st, s, T)
        Q = np.vstack([q[:3], q[3]])
        print("   ups by Higgs:", {k: x for k, x in B.higgs(st, Q, pr, T)["up"].items() if k[1]})
        x = Lattice(raw[on], hb[on])
        one = {tuple(g * np.r_[raw[i], hb[i]]) for i in bs for g in (1, -1)}
        prod = [{tuple([0] * 27)}]
        for _ in range(2):
            prod.append({tuple(np.add(a, b)) for a in prod[-1] for b in one})
        for nm, w in (("d", (0, 1, 0, 2)), ("L", (0, 0, 1, -3)), ("Q", (1, 0, 1, 1)), ("u", (0, 1, 0, -4))):
            I, J = ([i for i in range(len(Wq)) if tuple((g * Wq[i]).tolist()) == w and not hid[i]] for g in (1, -1))
            if not I:
                print("   no", nm)
                continue
            O = np.full((len(I), len(J)), np.inf)
            for a, i in enumerate(I):
                for b, j in enumerate(J):
                    for k in range(3):
                        # one insertion changes the parity, so an odd number of breakers is matched by adding one
                        if any(x.has((r := np.add(p, np.r_[fraw[i] + fraw[j], hf[i] + hf[j]]))[:24], r[24:], k) for p in prod[k]):
                            O[a, b] = k
                            break
            a, b = (np.repeat(np.arange(len(z)), st.f.m[z]) for z in (I, J))
            M = O[np.ix_(a, b)]
            S = [int(np.linalg.matrix_rank(np.where(M <= k, np.random.default_rng(2).normal(size=M.shape), 0))) for k in range(3)]
            print(f"   {nm}: {len(a)} against {len(b)}; pairs with mass using at most 0, 1, 2 breaker fields {S}; left {min(M.shape) - S[2]}", flush=True)


def rest():
    """vacuum 0: orders by one and three scalars of every charged spare; the spare (d, L) left by two breakers: is any number of breakers enough, and what is the least"""
    st, a4, two, H, large = d17()
    R = np.vstack([a4, *two, H])
    hb, hf, raw, fraw = K.right(st.b, False), K.right(st.f, True), st.b.raw.reshape(len(st.b.nm), -1), st.f.raw.reshape(len(st.f.nm), -1)
    v = load("build_tie6.json")[0]
    on, c = np.array(v["index"]), np.array(v["charge"])
    T = N.Terms(st)
    pr = B.matrix(st, on, T)
    for k, (a, b) in weights(st, R).items():
        if a and b:
            print("  ", k, "fields", int(st.f.m[a].sum()), "mirrors", int(st.f.m[b].sum()), "massive by one, by three:", K.ranks(st, on, a, b, pr, hf, hb)[1:])
    br, q = breakers(st, R, a4, two, H)
    W, L = np.round(st.b.X @ R.T).astype(int), weights(st, R)
    print("  breakers (class, 2 T3R, charge c / 0.108):", [(st.b.nm[i], int(np.round(st.b.X[i] @ two[1][0])), int(np.round(st.b.X[i] @ c / .10783))) for i in br], "; the 28 has", round(float(st.b.X[hidden28(st, R)[0]] @ c), 3))
    x = Lattice(raw[on], hb[on])
    y = Lattice(raw[np.r_[on, br]], hb[np.r_[on, br]])
    one = {tuple(g * np.r_[raw[i], hb[i], W[i]]) for i in br for g in (1, -1)}
    prod = [{tuple([0] * (27 + W.shape[1]))}]
    for _ in range(4):
        prod.append({tuple(np.add(a, b)) for a in prod[-1] for b in one})
    prod = [{p[:27] for p in P if not any(p[27:])} for P in prod]
    print("  neutral products of 2 and 4 breakers:", len(prod[2]), len(prod[4]))
    for t, k in (("(6,1,1)", SIX), ("(2,1,2)", TWO)):
        I, J = L[k]
        O = np.full((len(I), len(J)), np.inf)
        for a, i in enumerate(I):
            for b, j in enumerate(J):
                f = np.r_[fraw[i] + fraw[j], hf[i] + hf[j]]
                O[a, b] = next((n for n in (0, 2, 4) if any(x.has((r := np.add(p, f))[:24], r[24:], n) for p in prod[n])), 99 if y.has(f[:24], f[24:]) else np.inf)
        a, b = (np.repeat(np.arange(len(z)), st.f.m[z]) for z in (I, J))
        M = O[np.ix_(a, b)]
        print("  ", t, "fields", len(a), "; massive with at most 0, 2, 4, any breakers:", [int(np.linalg.matrix_rank(np.where(M <= n, np.random.default_rng(2).normal(size=M.shape), 0))) for n in (0, 2, 4, 99)])


def tied():
    """vacuum 0: the seven protected (6,1,1) and three (2,1,2) are light above M_R; under it one d pair at (M_R / g)^2 e^n / M and three (d, L) pairs at mL.  No mass is chosen: e is the size of v, M_R comes from the hypercharge"""
    M = 2.9e17

    def run(e, n, mL=1e4, m2=None, one=True):
        MR = 1e13
        for _ in range(12):
            m = m2 or min((MR / .55)**2 * e**n / M, MR)
            h = M * e if one else M
            F = [("six", 2, 2, M * e**3), ("big", 1, 1, M * e**3), ("two", 8, 8, h), ("left", 1, 1, h), ("hid", 1, 1, h), ("pairs", 1, 1, h), ("six", 7, 0, 1e3), ("two", 3, 0, 1e3), ("six", 0, 1, m), ("six", 0, 3, mL), ("two", 0, 3, mL)]
            r = K.stair(F)
            if r is None:
                return None, m
            MR = r[0]
        return r, m
    print("wanted, written before: |off| < 1 for e = 0.17 (0.06 to 0.5)")
    for e in (.03, .06, .1, .17, .3, .5):
        for n in (1, 3):
            r, m = run(e, n)
            print(f"  e {e} n {n}: d pair at {m:.1e} |", K.tell(r))
    print("three (d, L) pairs at 1e9 instead of 1e4:", K.tell(run(.17, 1, 1e9)[0]), "; at M_R", K.tell(run(.17, 1, 1e13)[0]))
    print("masses of one scalar at the string scale:", K.tell(run(.17, 1, one=False)[0]))
    print("the mass of the d pair that would close at e = 0.17:")
    for m in (1e3, 1e5, 1e7, 1e9, 1e11):
        print(f"   {m:.0e}", K.tell(run(.17, 1, m2=m)[0]))


def proton():
    """do the scalar triplets of (6,1,1) touch QQ and QL of the three light families at first order; and can any number of breakers lift the last (d, L) pairs"""
    st, a4, two, H, large = d17()
    R = np.vstack([a4, *two, H])
    br, q = breakers(st, R, a4, two, H)
    T, Wq, hid = N.Terms(st), six_y(st, q), np.abs(st.f.X @ H.T).max(1) > 1e-6
    By = np.hstack([np.round(st.b.X @ q[:3].T), np.round(6 * np.round(st.b.X @ q[3], 6))[:, None]]).astype(int)
    hb, hf, raw, fraw = K.right(st.b, False), K.right(st.f, True), st.b.raw.reshape(len(st.b.nm), -1), st.f.raw.reshape(len(st.f.nm), -1)
    print("scalar sextets (class, copies):", [(st.b.nm[i], int(st.b.m[i])) for i in np.flatnonzero((np.round(st.b.X @ R.T).astype(int) == np.array(SIX)).all(1))])
    sg = 1 if st.f.m[(Wq == (1, 0, 1, 1)).all(1)].sum() > st.f.m[(Wq == (-1, 0, -1, -1)).all(1)].sum() else -1
    for tag, on in (("23 scalars of build-color", large), ("vacuum 0", np.array(load("build_tie6.json")[0]["index"]))):
        pr, rng = B.matrix(st, np.r_[on, br], T), np.random.default_rng(6)
        for nm, x, y in (("Q Q", (1, 0, 1, 1), (-1, 1, -1, 1)), ("Q L", (1, 0, 1, 1), (0, 0, -1, -3)), ("u d", (0, 1, 0, -4), (1, -1, 0, 2)), ("u e", (0, 1, 0, -4), (0, 0, 0, 6))):
            W = sg * Wq
            (A, oa, Na), (D, ob, Nb), r = B.null(st, pr, W, x), B.null(st, pr, W, y), C()
            g = -np.add(x, y)
            for h in np.flatnonzero((np.abs(By) == np.abs(g)).all(1)):
                M = np.zeros((oa[-1], ob[-1]))
                for a, i in enumerate(A):
                    for c, j in enumerate(D):
                        if h in T.mass(i, j):
                            M[oa[a]:oa[a + 1], ob[c]:ob[c + 1]] = rng.normal(size=(st.f.m[i], st.f.m[j]))
                r[st.b.nm[h], int(np.linalg.matrix_rank(Na.T @ M @ Nb, tol=1e-7)) if M.any() else 0] += int(st.b.m[h])
            print("  ", tag, "|", nm, "T: (class of the triplet, rank among light families): how many", dict(r))
        z = Lattice(raw[np.r_[on, br]], hb[np.r_[on, br]])
        for nm, w in (("d", (0, 1, 0, 2)), ("L", (0, 0, 1, -3))):
            I, J = ([i for i in range(len(Wq)) if tuple((g * Wq[i]).tolist()) == w and not hid[i]] for g in (1, -1))
            ok = np.array([[z.has(fraw[i] + fraw[j], hf[i] + hf[j]) for j in J] for i in I])
            print("  ", tag, "|", nm, "pairs without mass with any number of breakers:", int(min(st.f.m[I].sum(), st.f.m[J].sum())) - rank(st, (I, J), ok))


def fit():
    """the fit of build-color again with the masses of one scalar at v instead of the string scale: mass of the four sextets that closes"""
    for e in (.17, .3, .5, 1.):
        for m6 in (2e3, 1e5, 1e7, 1e9):
            F = [f for f in masses(e, light=(), under=())] + [("six", 4, 2, m6)]
            print(f"  e {e}: four sextets at {m6:.0e} |", K.tell(K.stair(F)))


def breakers(st, R, a4, two, H):
    """scalars without SU(8) charge that are neutral members of (4,1,2) or its mirror under the right-handed SU(2): the one under which the net families are (4b,1,2)"""
    W = np.round(st.b.X @ R.T).astype(int)
    q = quarks(st, a4, two)
    s = [i for i in range(len(W)) if not W[i, 5:].any() and W[i, :5].any() and np.abs(st.b.X[i] @ q.T).max() < 1e-6]
    return np.array(s), q


def quarks(st, a4, two):
    """colour, weak and hypercharge directions inside SU(4) x SU(2) x SU(2)R for the first right-handed choice"""
    m = next(i for i in range(3) if (np.round(a4 @ a4.T)[i] != 0).sum() == 3)
    o = [i for i in range(3) if i != m]
    col = a4[[o[0], m]]
    bl = null(np.vstack([col, null(a4)]))                                # inside SU(4), orthogonal to colour
    f = bl[0] / np.abs(st.f.X[weights(st, np.vstack([a4, *two, np.zeros((0, 22))])).get(SIX[:5])[0][0]] @ bl[0]) * 2 / 3      # B - L of the triplets in the 6: 2/3
    out = []
    for right, left in ((two[1], two[0]), (two[0], two[1])):
        for g in (1, -1):
            out.append(np.vstack([col, left, g * f / 2 + right[0] / 2]))
    return out[0]


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
