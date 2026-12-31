# ruff: noqa: E501, E741, B023
"""build-btau-mix: does the string give the factor 3/4 missing in bottom/tau?  (report build-btau-mix.md; points A and B of build_btau.py, string 17)

flat LIST FILE.json      : F = 0 at a point: every term with at most one field that is off, three, four and six fields, exact rule and right function
repair LIST FILE.json OUT.json SECONDS [N [A,B,C]] : nearest point (most fields in common) with D = 0 and F = 0 up to six fields, by cuts; same demands as `same ... alone` of build_btau.py; A,B,C: largest shared values in M_P
norm LIST FILE.json : left and right products of Q, d, L, e with every value that is on, the curvature r(l, w), and the factor it gives to bottom/tau
band LIST FILE.json [OUT.json] : solutions of D = 0 with the right bottom size (bottom over top 0.0105): smallest values, free directions, and the band of the normalisation factor
pairs LIST SIZED.json KMAX : mass matrices of Q, u, d, L, e with the values that are on (up to KMAX of them): masses of the extra pairs, and the part of the good d, L, e, Q that stays light
mixers LIST SIZED.json : every new value that marries the good d, L or e to a mirror that is already married: does it act on one of them only, does F = 0 stand it, and which factor D = 0 allows with the right bottom size
deep LIST SIZED.json N SECONDS [KINDS] : least order of the mass terms between the d, L, e and the mirrors that stay massless with six values
heavy LIST SIZED.json OUT.json : estimated mass of every extra pair, any number of values (largest term of each entry, integer program); and the right-handed neutrino of the tau
run MASSES.json : bottom over tau needed at the string with those pairs in the running, from the measured masses upwards
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_btau_mix.py <command>
"""

import collections
import itertools
import json
import sys
import time

import numpy as np
from build_btau import engine, exact, neutral  # noqa: F401
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here

C = collections.Counter


class Point:
    """a stored point with the exact rule at hand"""

    def __init__(self, F, p):
        self.F, self.s, self.m, self.p = F, F.str, F.m, p
        self.on = [int(a) for a in p["on_field"]]
        k = np.random.default_rng(5).integers(-(2**40), 2**40, 24)
        self.k = k
        self.X = np.c_[self.s.s.raw, self.s.s.sec]
        self.set = {}

    def key(self, r):
        r = np.array(r)
        r[..., 22:] %= 3
        return r @ self.k

    def sets(self, n):
        """all products of n values that are on: sorted keys and the products"""
        if n not in self.set:
            A = np.array(list(itertools.combinations_with_replacement(self.on, n)), int).reshape(-1, n)
            K = self.key(self.X[A].sum(1))
            o = np.argsort(K)
            self.set[n] = K[o], A[o]
        return self.set[n]

    def close(self, f, n):
        """products of n values that make an allowed term with the fields f"""
        K, A = self.sets(n)
        k = int(self.key(-self.X[list(f)].sum(0)))
        out = []
        for c in A[np.searchsorted(K, k, "left"):np.searchsorted(K, k, "right")].tolist():
            if any(self.m.right(z) for z in itertools.product(*(self.F.cp[y] for y in (*f, *c)))):
                out.append(tuple(c))
        return out


def violate(P, orders=(2, 3, 5)):
    out = []
    for n in orders:
        for a in neutral(P.s):
            out += [(int(a), c) for c in P.close((int(a),), n)]
    return out


def flat(path, js):
    pts, F = json.load(open(js)), engine(path, 17)
    for n, p in enumerate(pts):
        t0, P = time.time(), Point(F, p)
        V = violate(P)
        print("point", "AB"[n] if len(pts) == 2 else n, "; terms with at most one field off, by number of fields:", dict(C(len(c) + 1 for _, c in V)), "; with that field also on", dict(C(len(c) + 1 for a, c in V if a in P.on)), "; fields pushed", len({a for a, _ in V}), "; seconds", round(time.time() - t0), flush=True)
        for a, c in V[:12]:
            print("    ", P.s.tag(a), a, c)


def demands(F, p):
    """what build_btau.same asks for with `alone`: (want, ban, dead cells, sets)"""
    import build_btau as bb
    import build_tau as T
    s, m, cp = F.str, F.m, F.cp
    neg = {k: tuple(-x for x in v) for k, v in T.KIND.items()}
    hu, q, u, h = p["hu_field"], p["q"], p["u"], p["hd_field"]
    d, le = T.cell3(s, h)
    g = bb.give
    ban = g(s, hu, [T.HD]) | g(s, q, [neg["Q"]]) | g(s, u, [neg["u"]]) | g(s, h, [T.HDc])
    S = bb.shared(s, T, m, cp, q, h, ban)
    me = p["d"], p["L"], p["e"]
    spare = [y[1:3] for y in S if y[0] == me[0] and y[1:3] != me[1:3] and y[3] and not {*y[1:3]} & {*me[1:3]}]
    want = [sorted({c for a in s.sel(T.KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel(neg[k])]
    pure = g(s, me[0], [tuple(-z for z in T.DN[1])]), g(s, me[1], [(0, 0, 1, 3)]) | g(s, me[2], [neg["e"]])
    sets = next(x[3] for x in S if x[:3] == me)
    return want, ban, pure, d + le + spare, sets


def repair(path, js, out, seconds, which=None, size=None):
    import build_tau as T
    pts, F, new = json.load(open(js)), engine(path, 17), []
    for n, p in enumerate(pts):
        if which is not None and n != int(which):
            continue
        t0, cuts = time.time(), set()
        want, ban, pure, dead, sets = demands(F, p)
        caps = {}
        if size:
            sets = [tuple(p["sets_on"][0])]
            caps = {a: float(z) ** 2 / UNIT for a, z in zip(sets[0], size.split(","), strict=True)}
        for step in range(400):
            left = float(seconds) - (time.time() - t0)
            r, msg = T.solve(F.str, want, ban | pure[0] | pure[1], dead, max(left, .1), (sets,), sorted(cuts), p["on_field"], caps, .005 if size else .03) if left > 0 else (None, "out of time")
            if r is None:
                print("point", "AB"[n], ":", msg, "after", step, "rounds,", len(cuts), "cuts; seconds", round(time.time() - t0))
                break
            q = {**p, "on_field": r[0].tolist(), "size": r[1].tolist(), "D": r[2], "on": [[F.str.s.nm[c], F.str.s.raw[c].tolist()] for c in r[0]]}
            V = violate(Point(F, q))
            if not V:
                up, tab = T.report(F.str, r[0], p["hu_field"])
                o = set(q["on_field"])
                q["sets_on"] = [list(map(int, c)) for c in sets if set(c) <= o]
                q["first order"] = [up, *map(int, tab.get(p["hd_field"], (-1, -1)))]
                q["light parts"] = [round(T.parts(F.str, z, r[0])[p[y]], 3) for z, y in ((T.DN[1], "d"), (T.LE[0], "L"), (T.LE[1], "e"))]
                print("point", "AB"[n], ": F = 0 up to six fields after", step, "rounds,", len(cuts), "cuts; fields on", len(o), "of which old", len(o & set(p["on_field"])), "; D", f"{r[2]:.0e}", "; first order", q["first order"], "; light parts", q["light parts"], "; sets", q["sets_on"], "; seconds", round(time.time() - t0), flush=True)
                new.append(q)
                break
            cuts |= {tuple(sorted(set(c))) for _, c in V}
    json.dump(new, open(out, "w"))


def curv(le, w):
    """Z = 1 + r |S|^2 / M_P^2 from the four-field amplitude, r relative to the graviton exchange:
    A = pi a G(1+l+a) G(b-1) G(1-w+c) / (G(1-w-a) G(1-b) G(l-c)), c = -a-b;  A = pi x (a c / b + r a) + gauge exchange.  None: a cubic coupling or a broken root in the channel"""
    from scipy.special import digamma
    if abs(le) < 1e-9:
        return 0. if abs(w) < 1e-9 else 1. if abs(w - 1) < 1e-9 else None
    if (abs(le - round(le)) < 1e-9 and le < 0) or (abs(w - round(w)) < 1e-9 and w > .5):
        return None
    return float(1 - le * (1 - 2 * np.euler_gamma) + le * (digamma(le) + digamma(1 - w)))


def check_curv():
    """r against the closed amplitude at small momenta"""
    import mpmath as mp
    mp.mp.dps = 40
    for le, w in ((mp.mpf(1) / 3, mp.mpf(1) / 3), (-mp.mpf(2) / 3, mp.mpf(1) / 3), (-mp.mpf(1) / 3, mp.mpf(2) / 3), (mp.mpf(0), mp.mpf(0)), (mp.mpf(0), mp.mpf(1))):
        def amp(a, b, le=le, w=w):
            c = -a - b
            return a * mp.gamma(1 + le + a) * mp.gamma(b - 1) * mp.gamma(1 - w + c) * mp.rgamma(1 - w - a) * mp.rgamma(1 - b) * mp.rgamma(le - c)
        e = mp.mpf(10) ** -9
        # A = g l a/b + s (a c / b + r a): two directions fix r; the sign s is that of the graviton exchange
        v = []
        for a, b in ((e, e * mp.mpf("1.7")), (2 * e, e), (-e, e * mp.mpf("2.3"))):
            c = -a - b
            v.append((amp(a, b), a / b, a * c / b, a))
        M = mp.matrix([[x[1], x[2], x[3]] for x in v])
        s = mp.lu_solve(M, mp.matrix([x[0] for x in v]))
        print("l", mp.nstr(le, 4), "w", mp.nstr(w, 4), "gauge", mp.nstr(s[0], 6), "graviton", mp.nstr(s[1], 6), "r from the amplitude", mp.nstr(s[2] / s[1], 8), "formula", curv(float(le), float(w)))


LAM3 = 2**.5 * 3.16113576**3                                             # coefficient of the shared six-field terms
UNIT = 2 * 4 * np.pi / 25 / (192 * np.pi**2)                             # |S|^2 in M_P^2 per unit of x in x.P = -tr, 1/alpha = 25


def weights(F, p):
    """c_b with (bottom/tau factor) = 1 + sum c_b |S_b|^2 / 2 ; and the r of Q, d, L, e"""
    import build_tau as T
    st, out = F.s, []
    f = [T.lower(F.str, p["q"]), p["d"], p["L"], p["e"]]
    for b in p["on_field"]:
        r = []
        for a in f:
            x = F.cp[a][0]
            v = [curv(round(float(st.P[x] @ st.P[y]), 6), round(float(st.q[x] @ st.q[y] + st.H[x] @ st.H[y]), 6)) for y in F.cp[b]]
            assert None not in v
            r.append(float(np.mean(v)))
        out.append(r)
    R = np.array(out)
    return R @ np.array([-1, -1, 1, 1]), R


def band(path, js, out=None):
    from scipy.optimize import linprog
    pts, F = json.load(open(js)), engine(path, 17)
    tr = F.str.s.m @ F.str.s.X
    for n, p in enumerate(pts):
        on = p["on_field"]
        A = F.str.s.X[on].T
        c, R = weights(F, p)
        k = [on.index(i) for i in p["sets_on"][0]]
        print("point", "AB"[n], "fields on", len(on), "rank", np.linalg.matrix_rank(A), "-> free sizes", len(on) - np.linalg.matrix_rank(A), "; weight c of the shared three", c[k].round(9), "; of the others from", c.min().round(3), "to", c.max().round(3))
        aim, best = (0.0105 / LAM3) ** 2, None
        for floor in (.01, .02, .03):
            rows = []
            for u in np.geomspace(.05, .8, 40):                          # value of the first of the three, then how the other two share
                for t in np.geomspace(.1, 10, 21):
                    y = aim / u**2
                    x3 = np.array([u**2, np.sqrt(y) * t, np.sqrt(y) / t]) / UNIT
                    bd = [(floor**2 / UNIT, None)] * len(on)
                    if (x3 < floor**2 / UNIT).any():
                        continue
                    for i, z in zip(k, x3, strict=True):
                        bd[i] = (z, z)
                    r = linprog(np.ones(len(on)), A_eq=A, b_eq=-tr, bounds=bd)
                    if r.status == 0:
                        rows.append((r.fun * UNIT, u, r.x, bd))
            if not rows:
                print("   every value above", floor, ": no solution with the right bottom size")
                continue
            tot, u, x, bd = min(rows, key=lambda z: z[0])
            S2 = x * UNIT
            print("   every value above", floor, ": least sum of |S|^2", round(tot, 3), "; the three", np.sqrt(S2[k]).round(3), "; five largest", np.sort(np.sqrt(S2))[::-1][:5].round(3), "; Z of Q, d, L, e at first order", (1 + S2 @ R).round(3), "; factor", round(float(np.sqrt((1 + S2 @ R[:, 2]) * (1 + S2 @ R[:, 3]) / (1 + S2 @ R[:, 0]) / (1 + S2 @ R[:, 1]))), 3))
            for more in (1.02, 1.2, 1.5):
                lo, hi = [min((linprog(sg * c, A_eq=A, b_eq=-tr, A_ub=np.ones((1, len(on))), b_ub=[more * tot / UNIT], bounds=z[3]).fun or np.inf) for z in rows if z[0] <= more * tot) * UNIT for sg in (1, -1)]
                print(f"      sum up to {more:.2f} times the least: factor 1 + c.S^2/2 from {1 + lo / 2:.3f} to {1 - hi / 2:.3f}", flush=True)
            if best is None:
                best = S2
        if best is not None:
            p["S2"] = best.tolist()
    if out:
        json.dump(pts, open(out, "w"))


def norm(path, js):
    pts, F = json.load(open(js)), engine(path, 17)
    st = F.s
    import build_tau as T
    for n, p in enumerate(pts):
        f = {"Q": T.lower(F.str, p["q"]), "d": p["d"], "L": p["L"], "e": p["e"]}
        print("point", "AB"[n])
        tab = {}
        for k, a in f.items():
            x = F.cp[a][0]
            for b in p["on_field"]:
                v = [(round(float(st.P[x] @ st.P[y]), 6), round(float(st.q[x] @ st.q[y] + st.H[x] @ st.H[y]), 6)) for y in F.cp[b]]
                tab[k, b] = v
        for b in p["on_field"]:
            r = {k: [curv(*v) for v in tab[k, b]] for k in f}
            print("  ", F.str.tag(b), b, "S" if b in sum(p["sets_on"], []) else " ", {k: tab[k, b][:3] for k in f}, "r", {k: [None if z is None else round(z, 3) for z in v[:3]] for k, v in r.items()})


def matrix(P, z, kmax):
    """entries [[(k, product of the values, set)]] between the fields of weights z and their mirrors, copies counted one by one"""
    s = P.s
    A, B = [a for a in s.sel(z) for _ in P.F.cp[a]], [b for b in s.sel(tuple(-x for x in z)) for _ in P.F.cp[b]]
    S = dict(zip(P.on, np.sqrt(P.p["S2"]), strict=True))
    memo, out = {}, {}
    for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
        if (a, b) not in memo:
            memo[a, b] = [(k, float(np.prod([S[x] for x in c])), c) for k in range(1, kmax + 1) for c in P.close((a, b), k)]
        out[i, j] = memo[a, b]
    return A, B, out


def coefficient(k):
    """pattern found in build-btau: sqrt2 lambda^(n-3) for n = 4 and 6 fields, 1 for three; in units g_st / M_P^(k-1)"""
    return 1. if k == 1 else 2**.5 * 3.16113576 ** (k - 1)


def spectrum(P, z, kmax, me, seeds=40):
    """singular values (in g_st M_P) and the light part of the field `me`, for random phases of the entries"""
    A, B, E = matrix(P, z, kmax)
    sv, part = [], []
    rng = np.random.default_rng(1)
    for _ in range(seeds):
        M = np.zeros((len(A), len(B)), complex)
        for (i, j), v in E.items():
            M[i, j] = sum(coefficient(k) * x * np.exp(2j * np.pi * rng.random()) for k, x, _ in v)
        if not len(B):
            return A, B, E, np.zeros((1, 0)), np.ones(1)
        u, q, _ = np.linalg.svd(M)
        sv.append(np.r_[q, np.zeros(len(B) - len(q))])
        n = [i for i, a in enumerate(A) if a == me]
        rank = int((q > 1e-14).sum())                                    # everything still massless counts as light
        part.append(np.linalg.norm(u[n][:, rank:]))
    return A, B, E, np.array(sv), np.array(part)


def pairs(path, js, kmax=5):
    import build_tau as T
    pts, F = json.load(open(js)), engine(path, 17)
    for n, p in enumerate(pts):
        P, t0, s0 = Point(F, p), time.time(), F.str
        print("point", "AB"[n])
        for name, z, me in (("Q", T.DN[0], T.lower(F.str, p["q"])), ("u", T.UP[1], p["u"]), ("d", T.DN[1], p["d"]), ("L", T.LE[0], p["L"]), ("e", T.LE[1], p["e"])):
            A, B, E, sv, part = spectrum(P, z, int(kmax), me)
            own = sorted({(v[0][0], round(max(coefficient(k) * x for k, x, _ in v), 5), B[j]) for (i, j), v in E.items() if v and A[i] == me})
            print(f"  {name}: {len(A)} fields, {len(B)} mirrors; pair masses in g_st M_P (middle of 40 choices of phases):", " ".join(f"{x:.1e}" for x in np.median(sv, 0)), "; massless pairs", int((np.median(sv, 0) < 1e-14).sum()))
            for b in sorted({o[2] for o in own}):
                j = B.index(b)
                print("     mirror", b, s0.tag(b), "marries", sorted([(A[i], s0.tag(A[i]), v[0][0], f"{max(coefficient(k) * x for k, x, _ in v):.1e}", len(v)) for (i, jj), v in E.items() if jj == j and v], key=lambda t: -float(t[3])))
            print(f"     light part of the good one ({me}): {np.median(part):.4f} (from {part.min():.4f} to {part.max():.4f}); its own mass terms (order, size, mirror): {own}; seconds {time.time() - t0:.0f}", flush=True)


def mixers(path, js):
    import build_tau as T
    from scipy.optimize import linprog
    pts, F = json.load(open(js)), engine(path, 17)
    s, tr = F.str, F.str.s.m @ F.str.s.X
    root = {tuple(r) for r in np.round(s.s.roots, 4).tolist()}
    twin = lambda a, b: tuple((np.round(s.s.X[a] - s.s.X[b], 4) + 0.).tolist()) in root  # noqa: E731
    neu = set(neutral(s).tolist())
    for n, p in enumerate(pts):
        print("point", "AB"[n])
        act = collections.defaultdict(list)
        for name, z in (("d", T.DN[1]), ("L", T.LE[0]), ("e", T.LE[1])):
            for b in s.sel(tuple(-x for x in z)):
                for c in s.third(p[name], b):
                    if c in neu and c not in p["on_field"]:
                        act[c].append((name, b, [(a, q) for a in s.sel(z) if a != p[name] for q in s.third(a, b) if q in p["on_field"]]))
        for c, v in sorted(act.items()):
            on = p["on_field"] + [c]
            V = violate(Point(F, {**p, "on_field": on}))
            print(f"   {c} {s.tag(c)} acts on", "".join(x[0] for x in v), "; terms that break F = 0 with it on", dict(C(len(t) + 1 for _, t in V)))
            for name, b, tw in v:
                print(f"      {name}: mirror {b}, already married to", [(a, "value", q, "twin of the good one by a gauge root" if twin(a, p[name]) else "", "values are twins" if twin(c, q) else "") for a, q in tw])
                if name != "d" or not tw:
                    continue
                A = s.s.X[on].T
                k, qs, aim, R = [on.index(i) for i in p["sets_on"][0]], [on.index(q) for _, q in tw], (0.0105 / LAM3) ** 2, []
                for u in np.geomspace(.1, .5, 12):
                    for t in np.geomspace(.2, 5, 9):
                        x3 = np.array([u**2, aim**.5 / u * t, aim**.5 / u / t]) / UNIT
                        bd = [(1e-4 / UNIT, .25 / UNIT)] * len(on)       # values between 0.01 and 0.5
                        for i, y in zip(k, x3, strict=True):
                            bd[i] = (y, y)
                        for f in (.1, 1 / 3, .5, .7, .85, 1., 3., 10.):               # is |new|^2 = f |old|^2 allowed?
                            e = np.zeros(len(on))
                            e[-1], e[qs] = 1, -f
                            r = linprog(np.zeros(len(on)), A_eq=np.vstack([A, e]), b_eq=np.r_[-tr, 0], bounds=bd)
                            if r.status == 0:
                                R.append(f)
                print("         light part of d = 1 / sqrt(1 + new^2/old^2); allowed by D = 0 with the right bottom size, |new|^2/|old|^2:", {round(f, 2): f"{(1 + f)**-.5:.2f}" for f in sorted(set(R))}, flush=True)


def deep(path, js, n, seconds, kinds="dLe"):
    import build_17 as B
    import build_tau as T
    p, F, t0 = json.load(open(js))[int(n)], engine(path, 17), time.time()
    s, P = F.str, Point(F, p)
    v = type("V", (), {})()
    v.m, v.lib = F.m, B.coords(B.lattice_basis(s.s.raw), F.m.raw)
    O = [x for a in P.on for x in F.cp[a]]
    print("point", "AB"[int(n)], "; all charges under our forces, fields:", {k: c for k, c in sorted(C(map(tuple, s.w[np.repeat(np.arange(len(s.w)), s.s.m)].tolist())).items()) if min(k[:3]) >= 0})
    for name, z in (("d", T.DN[1]), ("L", T.LE[0]), ("e", T.LE[1])):
        if name not in kinds:
            continue
        A, Bm, E = matrix(P, z, 6)
        M = np.array([[min((k for k, _, _ in E[i, j]), default=99) for j in range(len(Bm))] for i in range(len(A))])
        # spend the fields and the mirrors that are already heavy: a maximal matching, lowest orders first
        a, b = list(range(len(A))), list(range(len(Bm)))
        for k in range(1, 7):
            from scipy.optimize import linear_sum_assignment
            sub = (M[np.ix_(a, b)] <= k).astype(int)
            i, j = linear_sum_assignment(-sub)
            u = [(a[x], b[y]) for x, y in zip(i, j, strict=True) if sub[x, y]]
            a, b = [x for x in a if x not in {q[0] for q in u}], [y for y in b if y not in {q[1] for q in u}]
        print(f"  {name}: left light {len(a)}, mirrors {len(b)}", [(Bm[j], s.tag(Bm[j])) for j in b], flush=True)
        for j in b:
            row = []
            for i in range(len(A)):                                      # every field: a heavy one is replaced by its light part
                if time.time() - t0 > float(seconds):
                    row.append("?")
                    continue
                k, _ = B.least(v, O, (F.cp[A[i]][0], F.cp[Bm[j]][0]), tl=2)
                row.append(k)
            print("     mirror", Bm[j], "orders with the light ones", {A[i]: row[i] for i in a if row[i] != "none"}, "; with the others", {A[i]: row[i] for i in range(len(A)) if i not in a and row[i] != "none"}, "; seconds", round(time.time() - t0), flush=True)


def largest(X, D, N, cost, fixed, x0, tl=4):
    """term (any order) with the fields `fixed` whose product of values is largest: (cost, order) or None.  x0: charges of the fixed fields"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    k = X.shape[1]
    A, b = [np.hstack([X, np.zeros((len(X), 9))])], [-x0]
    for i in range(3):
        for f in range(3):
            r = np.zeros(k + 9)
            r[:k] = D[:k, i, f] + N[:k, i]
            r[k + 3 * i + f] = -3
            A.append(r[None])
            b.append(np.array([1 - fixed[1][i] - fixed[0][i, f]]))
    b = np.concatenate(b).astype(float)
    r = milp(np.r_[cost, np.zeros(9)], integrality=np.ones(k + 9), bounds=Bounds(np.zeros(k + 9), np.full(k + 9, 40)), constraints=LinearConstraint(np.vstack(A), b, b), options={"time_limit": tl})
    if r.x is None:
        assert r.status == 2, "time"
        return None
    x = np.round(r.x[:k])
    return float(cost @ x), int(x.sum())


def heavy(path, js, out, only=""):
    import build_17 as B
    import build_tau as T
    from scipy.optimize import linear_sum_assignment
    pts, F, res = json.load(open(js)), engine(path, 17), []
    s, m = F.str, F.m
    lib = B.coords(B.lattice_basis(s.s.raw), m.raw)
    for n, p in enumerate(pts):
        P, S = Point(F, p), dict(zip(p["on_field"], np.sqrt(p["S2"]), strict=True))
        O = np.array([x for a in P.on for x in F.cp[a]])
        cost = np.maximum(-np.log(3.16113576 * np.array([S[a] for a in P.on for _ in F.cp[a]])), .01)
        X = lib[O].T
        print("point", "AB"[n], "; 3.16 times the values:", np.sort(3.16113576 * np.array(list(S.values()))).round(2))
        r = {}
        for name, z in (("Q", T.DN[0]), ("u", T.UP[1]), ("d", T.DN[1]), ("L", T.LE[0]), ("e", T.LE[1])):
            if only == "nu":
                continue
            A, Bm = [a for a in s.sel(z) for _ in F.cp[a]], [b for b in s.sel(tuple(-x for x in z)) for _ in F.cp[b]]
            G, K = np.full((len(A), len(Bm)), 1e3), np.zeros((len(A), len(Bm)), int)
            for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(Bm)):
                f = [F.cp[a][0], F.cp[b][0]]
                q = largest(X, m.D[O], m.N[O], cost, (m.D[f].sum(0), m.N[f].sum(0)), lib[f].sum(0))
                if q:
                    G[i, j], K[i, j] = q
            i, j = linear_sum_assignment(G)                              # the largest determinant: its entries are the masses, up to factors of order one
            v = sorted((float(2**.5 / 3.16113576 * np.exp(-G[a, b])) if G[a, b] < 999 else 0., int(K[a, b]), Bm[b]) for a, b in zip(i, j, strict=True))[::-1]
            r[name] = [x[0] for x in v]
            print(f"  {name}: {len(A)} fields, {len(Bm)} mirrors; masses in g_st M_P (order, mirror):", " ".join(f"{x:.0e}({k},{b})" for x, k, b in v), flush=True)
        L, hu = p["L"], p["hu_field"]
        w0 = s.w[L] * np.array([1, 1, -1, 1])                             # the neutrino: the other weak component of the same L
        r0 = [s.s.raw[L] + k * 54 * np.r_[T.SM[2], np.zeros(14, int)] for k in (-1, 1)]
        print("  weights of L", s.w[L], "and Hu", s.w[hu])
        up = next(a for a in range(len(s.w)) if (s.w[a] == w0).all() and any((s.s.raw[a] == r).all() for r in r0) and s.s.nm[a] == s.s.nm[L])
        nu = sorted(set(s.third(up, hu)) & set(neutral(s).tolist()))
        print("  right-handed neutrinos of the good L at first order:", [(x, s.tag(x), "on" if x in P.on else "", "own mass term, values:", next((k for k in range(1, 7) if P.close((x, x), k)), "more than 6"), "with another neutral:", next(((k, y) for k in range(1, 5) for y in neutral(s).tolist() if P.close((x, y), k)), "none up to 4")) for x in nu], flush=True)
        res.append(r)
    if not only:
        json.dump(res, open(out, "w"))


SU = {"Q": (1 / 5, 3, 2), "u": (8 / 5, 0, 1), "d": (2 / 5, 0, 1), "L": (3 / 5, 1, 0), "e": (6 / 5, 0, 0)}      # what one pair adds to b1 b2 b3
CAS = {"Q": (1 / 60, 3 / 4, 4 / 3), "u": (4 / 15, 0, 4 / 3), "d": (1 / 15, 0, 4 / 3), "L": (3 / 20, 3 / 4, 0), "e": (3 / 5, 0, 0)}


def climb(z, t0, t1, on, nu=None):
    """MSSM two loops from t0 to t1 (ln GeV) with the pairs `on` {name: number}: their gauge part at two loops.  nu: coupling of the right-handed neutrino (one loop)"""
    import build_topbottom as tb
    from scipy.integrate import solve_ivp
    b = sum((n * np.array(SU[k]) for k, n in on.items()), np.zeros(3))
    B = sum((4 * n * np.outer(SU[k], CAS[k]) for k, n in on.items()), np.zeros((3, 3))) + np.diag(b) * np.array([0, 4, 6])
    c = np.array([[13 / 15, 3, 16 / 3], [7 / 15, 3, 16 / 3], [9 / 5, 3, 0]])

    def f(t, y):
        g = y[:3] ** 2
        d = tb.mssm(t, y[:6])
        d[:3] += tb.L * y[:3] * g * (b + tb.L * (B @ g))
        d[3:] += tb.L**2 * y[3:6] * (c @ (b * g * g))
        if len(y) > 6:                                                   # Hu and L feel it
            v, u, e = y[6] ** 2, y[3] ** 2, y[5] ** 2
            d[3] += tb.L * y[3] * v
            d[5] += tb.L * y[5] * v
            return np.r_[d, tb.L * y[6] * (4 * v + 3 * u + e - 3 * g[1] - 3 / 5 * g[0])]
        return d
    big = lambda t, y: max(y[:3]) - 3.5  # noqa: E731
    big.terminal = True
    z = z if nu is None else np.r_[z[:6], nu]
    r = solve_ivp(f, (t0, t1), z, rtol=1e-8, atol=1e-12, events=big)
    return r.y[:, -1], r.t[-1]


def run(path):
    """from the measured masses up.  A pair lighter than m_S enters at m_S; one heavier than the string scale never does"""
    import build_topbottom as tb
    pts, MP = json.load(open(path)), 2.435e18
    for ms in (1e6, 1e8):
        tb.LAST.clear()
        tan, _ = tb.share_from_higgs(2**.5, ms)
        be = np.arctan(tan)
        z0 = tb.match(tb.MT, ms, tb.A3, tb.MB)
        z0 = np.r_[z0[:3], z0[3] / np.sin(be), z0[4:6] / np.cos(be)]
        MS = 5.27e17 * 2**.5 * .7

        def up(pairs, z0=z0, ms=ms, nu=None, MS=MS):
            """pairs: [(mass in GeV, name)]"""
            z, t = z0, np.log(ms)
            v = sorted((max(m, ms), k) for m, k in pairs if m < MS)
            on, stops = C(), [(np.log(m), k) for m, k in v]
            if nu:
                stops = sorted([*stops, (np.log(nu[1]), "nu")])
            stops.append((np.log(MS), None))
            for t1, k in stops:
                if t1 > t:
                    z, t2 = climb(z, t, t1, on)
                    if t2 < t1 - 1e-9:
                        return z, np.exp(t2)
                    t = t1
                if k == "nu":
                    z = np.r_[z, nu[0]]
                elif k:
                    on[k] += 1
            return z, MS

        def say(name, r):
            z, M = r
            g = np.sqrt(np.mean(z[1:3] ** 2))
            print(f"m_S {ms:.0e} {name:62s} reaches {M:.1e} GeV{'' if M > .99 * MS else ' BLOWS UP'} | 1/alpha 1,2,3: {np.round(4 * np.pi / z[:3]**2, 1)} | y_t {z[3]:.3f} (sqrt2 g {2**.5 * g:.3f}) y_b {z[4]:.5f} y_tau {z[5]:.5f} | needed y_b/y_tau {z[4] / z[5]:.3f}", flush=True)
            return z[4] / z[5]
        r0 = say(f"tan b {tan:.2f}, no extra pairs", up([]))
        one = {}
        for k in SU:
            z, M = up([(1e14, k)])
            one[k] = round(float(z[4] / z[5] / r0 - 1), 4)
        print("     one pair at 1e14 GeV changes the needed ratio by", one)
        for y in (1., 2**.5):
            z, M = up([], nu=(y * .7, (y * .7 * 174) ** 2 / 5e-11))
            print(f"     right-handed neutrino of the tau, coupling {y:.2f} g, at {(y * .7 * 174)**2 / 5e-11:.0e} GeV (0.05 eV): needed ratio {z[4] / z[5]:.3f}, change {z[4] / z[5] / r0 - 1:+.3f}")
        for n, p in enumerate(pts):
            allp = [(x * MP, k) for k, v in p.items() for x in v]
            say(f"point {'AB'[n]}, estimated masses, {sum(m < MS for m, _ in allp)} pairs below the string", up(allp))
            for f in (.1, 1., 10., 100.):                                 # by hand, one loop: where does hypercharge blow up?
                x, t, b1 = 4 * np.pi / z0[0] ** 2, np.log(ms), 33 / 5
                for t1, k in [*sorted((np.log(max(f * m, ms)), k) for m, k in allp), (np.log(1e25), None)]:
                    if x - b1 * (t1 - t) / 2 / np.pi < 0:
                        break
                    x, t = x - b1 * (t1 - t) / 2 / np.pi, t1
                    b1 += SU[k][0] if k else 0
                print(f"     one loop, all masses times {f:g}: hypercharge blows up at {np.exp(t + 2 * np.pi * x / b1):.1e} GeV (string {MS:.1e})")
            say(f"point {'AB'[n]}, only the coloured ones", up([q for q in allp if q[1] in "Qud"]))
            say(f"point {'AB'[n]}, only L and e", up([q for q in allp if q[1] in "Le"]))
            for cut in (1e9, 1e12, 1e14, 1e15, 1e16):
                say(f"point {'AB'[n]}, none lighter than {cut:.0e}", up([(max(m, cut), k) for m, k in allp]))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
