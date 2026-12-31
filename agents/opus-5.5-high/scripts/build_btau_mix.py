# ruff: noqa: E501
"""build-btau-mix: does the string give the factor 3/4 missing in bottom/tau?  (report build-btau-mix.md; points A and B of build_btau.py, string 17)

flat LIST FILE.json      : F = 0 at a point: every term with at most one field that is off, three, four and six fields, exact rule and right function
repair LIST FILE.json OUT.json SECONDS [N [A,B,C]] : nearest point (most fields in common) with D = 0 and F = 0 up to six fields, by cuts; same demands as `same ... alone` of build_btau.py; A,B,C: largest shared values in M_P
norm LIST FILE.json : left and right products of Q, d, L, e with every value that is on, the curvature r(l, w), and the factor it gives to bottom/tau
band LIST FILE.json [OUT.json] : solutions of D = 0 with the right bottom size (bottom over top 0.0105): smallest values, free directions, and the band of the normalisation factor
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


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
