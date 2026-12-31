#!/usr/bin/env python3
# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-count74: strict count of the forces for the strings of build-turn123: turn (1,2,3)/6 on the right alone, left E8 + E8 + D4 + A2, one line of order three (report build-count74.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess; PURE: folder with build_pureworld.py (the brake).
Least number of neutral fields in a coupling, with three exact rules of the right side in the shift form of the turn:
   charges zero (and sectors); H whole and at least one in each plane; n + 3 fields need m_i = H_i - 1 changes of picture in plane i, and each adds to the right momentum k one root of phase s_i:
   plane 1: a simple root or minus the highest of D4 (5), plane 2: the same of A2 (3), plane 3: a root of D4 of height 3 or -3 (6).  The total must be zero.
check  I,J,M,E,Q        : ten couplings written out, and the same least numbers over gauge multiplets
strict I,J,M,E,Q [EVEN] : EVEN = file with one comma list of even neutral fields per line (parity); pairs by n, protected pairs, least miss by x
relax I,J,M,E,Q [W SECS] : fields that give coloured or weak pairs a mass with W fields or fewer go off one by one (the one in most masses first; one that D = 0 needs stays), U(1) may stay whole; strict count at each step
cure I,J,M,E,Q ... : what if some of the loose pairs were not there, or weighed with one field
proton I,J,M,E,Q [EVEN] : couplings that break the proton
"""
import collections
import itertools
import math
import os
import pathlib
import sys

import numpy as np

sys.path[:0] = [os.environ.get("C74", "."), str(pathlib.Path(__file__).resolve().parent), os.environ.get("PURE", ".")]
import build_turn123 as TT

TT.patch(); os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, TT.index(*map(int, os.environ.get("MADRE", "9,5,0,3").split(","))))))
import build_line3 as L
from build_onesize import INV, kinds, slope
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching as match

C = collections.Counter
XS = (.03, .05, .07, .1, .13, .16, .2, .3)


def steps():
    """vectors that one change of picture adds to k, by plane"""
    out = []
    for t, n, planes in (("D4", 0, (0, 2)), ("A2", 4, (1,))):
        r, w = TT.comp(t)[:2]; h = np.round(r @ w.sum(0)).astype(int); z = np.zeros((len(r), 8)); z[:, n:n + r.shape[1]] = r; N = 6 if t == "D4" else 3
        for p in planes: out.append((p, z[h % N == (3 if p == 2 else 1)]))
    return [z for _, z in sorted(out, key=lambda q: q[0])]


STEP = steps(); assert [len(s) for s in STEP] == [5, 3, 6]
_reach = {}
kk = lambda v: tuple(np.round(6 * np.asarray(v)).astype(int).tolist())


def reach(m):
    """set of the sums of k that m = (m1, m2, m3) changes of picture can bring"""
    if m not in _reach:
        z = {kk(np.zeros(8))}
        for p in range(3):
            for _ in range(m[p]): z = {tuple(a + b for a, b in zip(v, kk(s), strict=True)) for v in z for s in STEP[p]}
        _reach[m] = z
    return _reach[m]


class String:
    def __init__(s, o):
        s.o = tuple(map(int, o.split(","))); why, x = L.look(s.o, L.classes()); assert why == "PASS", why
        s.X, s.x, sm = x["X"], x, x["sm"]; X = s.X; g = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
        s.y = np.round(g * 6 * X @ sm[3], 2) + 0.; s.c = np.round(g * X @ sm[:2].T).astype(int); s.w = np.round(g * X @ sm[2]).astype(int)
        s.sec = np.array([z[:2] for z in x["lab"]]); s.H = np.round(6 * np.array([z[2] for z in x["lab"]])).astype(int); s.K = np.round(6 * np.array([z[3] for z in x["lab"]])).astype(int)
        s.A = np.flatnonzero(x["N"]); s.t = X.sum(0); s.root = x["root"]; s.force = x["force"]
        Q = np.round(X * 72).astype(np.int64); assert abs(X * 72 - Q).max() < 1e-3
        s.h = (Q * np.random.default_rng(5).integers(1, 2**40, X.shape[1])).sum(1)            # wraps, linear: equal charges give equal numbers
        s.set(s.A)

    def set(s, fields):
        """neutral fields among FIELDS that D = 0 allows, all on"""
        s.N = np.array(fields)[L.flat(s.X[fields], s.t)]; h = s.h[s.N]; i, j = np.triu_indices(len(h)); z = h[i] + h[j]; r = np.argsort(z, kind="stable")
        s.p2, s.i2, s.j2 = z[r], s.N[i[r]], s.N[j[r]]; r = np.argsort(h, kind="stable"); s.p1, s.i1 = h[r], s.N[r]; s.memo = {}
        b = np.linalg.svd(s.X[s.N], full_matrices=False); s.B = b[2][b[1] > 1e-6]

    def good(s, f):
        f = list(f); H, k, a = s.H[f].sum(0), s.K[f].sum(0), s.sec[f].sum(0)
        return not (H % 6).any() and (H >= 6).all() and not a[0] % 6 and not a[1] % 3 and tuple((-k).tolist()) in reach(tuple((H // 6 - 1).tolist()))

    def find(s, *f, most=4):
        """(n, one product) with the least n, or (99, None)"""
        f = list(map(int, f)); need = -s.h[f].sum(); key = (need, tuple(s.H[f].sum(0)), tuple(s.K[f].sum(0)), tuple(s.sec[f].sum(0) % (6, 3)))
        if key not in s.memo: s.memo[key] = s._find(f, need, most)
        return s.memo[key]

    def _find(s, f, need, most):
        if len(f) >= 3 and not need and s.good(f): return 0, ()
        def two(v):
            lo, hi = np.searchsorted(s.p2, v, "left"), np.searchsorted(s.p2, v, "right"); q = np.flatnonzero(hi > lo)
            for u in q: yield from ((int(u), int(s.i2[r]), int(s.j2[r])) for r in range(lo[u], hi[u]))
        for r in range(*np.searchsorted(s.p1, [need, need + 1])):
            if s.good([*f, s.i1[r]]): return 1, (int(s.i1[r]),)
        for _, a, b in two(np.array([need])):
            if s.good([*f, a, b]): return 2, (a, b)
        if most > 2:
            for u, a, b in two(need - s.p1):
                if s.good([*f, s.i1[u], a, b]): return 3, (int(s.i1[u]), a, b)
        if most > 3:
            for u, a, b in two(need - s.p2):
                if s.good([*f, s.i2[u], s.j2[u], a, b]): return 4, (int(s.i2[u]), int(s.j2[u]), a, b)
        return 99, None

    def paid(s, i, j):
        z = s.X[i] + s.X[j]; return abs(z - z @ s.B.T @ s.B).max() < 1e-4


def content(s, most=4):
    """{kind: {n: pairs}} (5 = more than MOST but the charge can be paid), forbidden pairs, exponent of the brake"""
    tab, fam = {}, C(); size = lambda M: int((match(csr_matrix(M), "column") >= 0).sum())
    for k, (I, J) in kinds(s.c, s.w, s.y).items():
        ok = np.array([[s.paid(i, j) for j in J] for i in I]); n = np.array([[s.find(i, j, most=most)[0] if ok[a, b] else 99 for b, j in enumerate(J)] for a, i in enumerate(I)]); f = .5 if k == ("2", 0.) else 1.
        z = [0, *[size(n <= q) for q in range(1, most + 1)], size(ok)]; tab[k] = {q: (z[q] - z[q - 1]) * f for q in range(1, most + 2) if z[q] > z[q - 1]}
        if min(ok.shape) > z[-1]: fam[k] = (min(ok.shape) - z[-1]) * f
    hid = np.flatnonzero((abs(s.X @ s.root.T) > 1e-6).any(1)); M = np.array([[min(s.find(i, j, most=most)[0], 5) if s.paid(i, j) else 60 for j in hid] for i in hid]); a, b = linear_sum_assignment(M); e = M[a, b].sum() / 8
    return tab, fam, e, C((M[a, b]).tolist())


def score(tab, fam, e, cox=6., show=True):
    import build_pureworld as B
    B.SIZE_OF_FORCE[0] = cox; w = 1 / np.array([5 / 3, 1, 1]); fam, tab = C(fam), {k: dict(v) for k, v in tab.items()}; k = "2", 3.
    if fam[k]: fam[k] -= 1
    else: tab[k][max(q for q, v in tab[k].items() if v)] -= 1                       # the light Higgs pair, the one that waits longest
    S = sum(slope(k) * v * n for k, z in tab.items() for n, v in z.items()) * w; res = {}
    for x in XS:
        l = -math.log(x); best = (99,)
        for y in np.arange(9, 27, .05):
            for f in (.2, 1., 5.):
                m = B.brake(y, f) * x**(e / cox)
                if m < 1e3: continue
                T = math.log(B.string(y) / m); v = (INV(m) + B.BS * T / B.PI2 - sum(slope(k) * u * min(T, n * l) for k, z in tab.items() for n, u in z.items()) / B.PI2 - sum(slope(k) * u * T for k, u in fam.items()) / B.PI2) * w - y
                best = min(best, (float(abs(v).max()), float(y), float(m), np.round(v, 1).tolist()))
        res[x] = best
    x = min(res, key=lambda q: res[q][0])
    if show: print("   weight x fields (Y / k, weak, colour):", S.round(1).tolist(), "| least miss by x:", {q: round(b[0], 2) for q, b in res.items()}, "| best x", x, "1/alpha", round(res[x][1], 1), "m", f"{res[x][2]:.0e}", "(Y, weak, colour)", res[x][3], flush=True)
    return res[x][0], x


def tell(tab, fam, e, how):
    f = lambda k: f"{k[0]}({k[1]:g}/6)"; lo = C(); [lo.update(z) for k, z in tab.items() if k[0] == "1"]
    print("   loose by number of fields", dict(sorted(lo.items())), "| each kind", {f(k): dict(v) for k, v in tab.items()}, "| never by charges", {f(k): v for k, v in fam.items() if v}, "| hidden components by n", dict(how), "exponent", e)


def free(tab, fam, e, cox=6.):
    """bound for every rule that protects light pairs: loose pairs at their least n, coloured and weak pairs with any mass between m and theirs (never better than this with any U(1) kept, which only takes fields away)"""
    import build_pureworld as B
    from scipy.optimize import linprog
    B.SIZE_OF_FORCE[0] = cox; w = 1 / np.array([5 / 3, 1, 1]); res = {}
    O = [(slope(k) * w * v, n) for k, z in tab.items() if k[0] != "1" for n, v in z.items()]; fam = {k: v for k, v in fam.items() if v}; J = np.array([a for a, _ in O]).T / B.PI2
    for x in XS:
        l = -math.log(x); best = (99,)
        for y in np.arange(9, 27, .5):
            for f in (.2, 1., 5.):
                m = B.brake(y, f) * x**(e / cox)
                if m < 1e3: continue
                T = math.log(B.string(y) / m); v = (INV(m) + B.BS * T / B.PI2 - sum(slope(k) * u * min(T, n * l) for k, z in tab.items() if k[0] == "1" for n, u in z.items()) / B.PI2 - sum(slope(k) * u * T for k, u in fam.items()) / B.PI2) * w - y
                h = linprog(np.r_[np.zeros(len(O)), 1], A_ub=np.vstack([np.c_[-J, -np.ones(3)], np.c_[J, -np.ones(3)]]), b_ub=np.r_[-v, v], bounds=[(min(T, n * l), T) for _, n in O] + [(0, None)], method="highs")
                if h.fun is not None: best = min(best, (round(float(h.fun), 2), float(y), f"{m:.0e}", round(float(sum(a[1:].sum() * z / l for (a, _), z in zip(O, h.x, strict=False)) / max(sum(a[1:].sum() for a, _ in O), 1e-9)), 1)))
        res[x] = best
    print("   coloured and weak masses free (miss, 1/alpha, m, mean number of fields they must wait):", res, flush=True)


def strict(o, even=None):
    s = String(o); sets = [None] if not even else [[int(v) for v in l.split(",")] for l in open(even).read().split()]
    for E in sets:
        if E: s.set(np.array(E))
        print("string", s.o, s.force, "| neutral", len(s.A), "even" if E else "", len(E) if E else "", "on", len(s.N), "rank", len(s.B)); r = content(s); tell(*r); score(*r[:3]); free(*r[:3])


def check(o):
    s = String(o); at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]; Q, u, h = at((1, 0), 1, 1), at((-1, 0), 0, -4), at((0, 0), -1, 3)
    print("roots per change of picture", [len(z) for z in STEP], "| fields", len(s.X), "neutral on", len(s.N)); top = [(q, a, b) for q in Q for a in u for b in h if s.h[[q, a, b]].sum() == 0 and s.good([q, a, b])]
    print("first-order Q u H", top); shown = [(t, ()) for t in top[:3]]
    for I, J in kinds(s.c, s.w, s.y).values():
        for n in (1, 2, 3):
            z = next(((i, j) for i in I for j in J if s.paid(i, j) and s.find(i, j)[0] == n), None)
            if z and sum(len(q[1]) == n for q in shown) < 3: shown.append((z, s.find(*z)[1]))
    for f, r in shown[:12]:
        a = [int(q) for q in (*f, *r)]; H = s.H[a].sum(0) // 6; k = s.K[a].sum(0); print("  ", a, "sectors", s.sec[a].tolist(), "6H", s.H[a].tolist(), "sum H", H.tolist(), "| sum k", np.round(k / 6, 2).tolist(), "paid by", (H - 1).tolist())
    # phase of the turn: whenever charges and H fit, the heights of k must fit the changes of picture, with no choice; how many of these the full rule keeps
    r4, r2 = TT.comp("D4")[1].sum(0), TT.comp("A2")[1].sum(0); tot = kept = 0
    for I, J in kinds(s.c, s.w, s.y).values():
        for i, j in itertools.product(I[:6], J[:6]):
            need = -s.h[[i, j]].sum()
            for q in range(*np.searchsorted(s.p2, [need, need + 1])):
                f = [i, j, s.i2[q], s.j2[q]]; H, k = s.H[f].sum(0), s.K[f].sum(0) / 6
                if (H % 6).any() or (H < 6).any() or s.sec[f].sum(0)[0] % 6 or s.sec[f].sum(0)[1] % 3: continue
                m = H // 6 - 1; tot += 1; kept += s.good(f); assert abs((k[:4] @ r4 / 6 + k[4:7] @ r2 / 3 + m[0] / 6 + m[1] / 3 + m[2] / 2 + 1e-9) % 1) < 1e-6
    print("masses with two fields that charges and H allow:", tot, "; kept by the rule of k", kept, "; phase of the turn whole in all")
    # members of one gauge multiplet must need the same number of fields
    g = s.x["g"]; r = [v for v in g if (abs(s.X[s.N] @ v) < 1e-6).all()]; key = {tuple(np.round(72 * v).astype(int)) + tuple(l): i for i, (v, l) in enumerate(zip(s.X, np.c_[s.sec, s.H, s.K].tolist(), strict=True))}; n = bad = 0
    for v in r:
        for I, J in kinds(s.c, s.w, s.y).values():
            for i, j in itertools.product(I[:4], J[:4]):
                a, b = (key.get(tuple(np.round(72 * (s.X[q] + e * v)).astype(int)) + tuple(np.r_[s.sec[q], s.H[q], s.K[q]].tolist())) for q, e in ((i, 1), (j, -1)))
                if a is not None and b is not None: n += 1; bad += s.find(i, j)[0] != s.find(a, b)[0]
    print("rotations of forces that stay whole:", len(r), "pairs compared", n, "different", bad)


def relax(o, W="2", secs="55", even=None):
    import time
    s, W, t0, best, kept, step = String(o), int(W), time.time(), (99,), set(), 0
    if even: s.set(np.array([int(v) for v in open(even).read().split()[0].split(",")]))
    print("string", s.o, "relaxation with W", W)
    while True:
        r = content(s, 3); m = score(*r[:3], show=False); step += 1
        if m[0] < best[0]: best = (m[0], m[1], len(s.N), len(s.B), r, s.N.tolist())
        hit = C()
        for k, (I, J) in kinds(s.c, s.w, s.y).items():
            if k[0] == "1": continue
            for i, j in itertools.product(I, J):
                n, z = s.find(i, j, most=3)
                if n <= W: hit.update({v: 3 - n for v in set(z)})
        z = [v for v, _ in sorted(hit.items(), key=lambda q: (-q[1], q[0])) if v not in kept]; old = s.N
        if not z or time.time() - t0 > float(secs): print("   stopped:", "clock" if z else "nothing more to switch off", "after", step, "steps, on", len(s.N)); break
        for v in z:
            rest = np.array([q for q in old if q != v])
            if L.flat(s.X[rest], s.t) is not None: s.set(rest); break
            kept.add(v)
        else: print("   D = 0 needs all the rest; steps", step); break
    print("   best: miss", round(best[0], 2), "x", best[1], "on", best[2], "rank", best[3]); s.set(np.array(best[5])); r = content(s); tell(*r); score(*r[:3])


def cure(*places):
    for o in places:
        s = String(o); tab, fam, e, _ = content(s); print("string", s.o); n1 = lambda z: {1: sum(z.values())}
        for nm, a in (("as it is", 1.), ("loose pairs all with one field", None), ("half of the loose pairs, with one field", .5), ("a fifth, with one field", .2), ("no loose pair", 0.)):
            new = {k: (z if k[0] != "1" or a == 1. else {1: sum(z.values()) * (1 if a is None else a)}) for k, z in tab.items()}; print("  ", nm, "| miss, x:", [round(float(v), 2) for v in score(new, fam, e, show=False)])
        new = {k: (n1(z) if k[0] == "1" else {q + 2: v for q, v in z.items()}) for k, z in tab.items()}; print("   loose with one field and the rest waiting two more | miss, x:", [round(float(v), 2) for v in score(new, fam, e, show=False)], flush=True)


def proton(o, even):
    """signs of a matter parity whose even neutral fields are the given ones; first-order couplings that break the proton and their signs; least number of even fields in Q Q Q L and u u d e of odd (light) matter"""
    from build_fewloose import solve
    s = String(o); E = {int(v) for v in open(even).read().split()[0].split(",")}; Z = L.integers(s.X); at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]
    W = [(1, 0), (-1, 1), (0, -1)]; ng = lambda z: (-z[0], -z[1]); F = dict(Q=(W, (1, -1), 1), u=([ng(z) for z in W], (0,), -4), d=([ng(z) for z in W], (0,), 2), D=(W, (0,), -2), L=([(0, 0)], (1, -1), -3), e=([(0, 0)], (0,), 6), H=([(0, 0)], (1, -1), 3))
    f = lambda n, z=0, w=None: at(F[n][0][z], F[n][1][0] if w is None else w, F[n][2]); un = [i for w in (1, -1) for i in f("H", 0, w) if s.sec[i][0] == 0]
    eq = [(Z[i], 1) for i in [j for z in range(3) for j in f("Q", z, 1) + f("Q", z, -1) + f("u", z)]]          # every component: the rule does not see our forces
    eq += [(Z[i], 0) for i in un] + [(Z[i], int(i not in E)) for i in s.A]
    x, k = solve(*zip(*eq, strict=True), 2); net = lambda P, a, b: sum(P[i] for i in a) - sum(P[i] for i in b); ok = []
    for z in itertools.product((0, 1), repeat=len(k)):
        P = Z @ ((x + (np.array(z, int) @ k if len(k) else 0)) % 2) % 2
        if net(P, f("d"), at((1, 0), 0, -2)) == net(P, f("L"), at((0, 0), -1, 3)) == net(P, f("e"), at((0, 0), 0, -6)) == 3: ok.append(P)
    print("signs with that even set", 2**len(k), "with three odd d, L, e", len(ok))
    P = ok[0]; s.set(np.array(sorted(E))); light = lambda *a: [i for i in f(*a) if P[i]]; print("odd: ", {n: [(i, int(s.sec[i][0])) for i in light(n)] for n in "QudLe"}, "| triplets D odd", [i for i in f("D") if P[i]], "even", [i for i in f("D") if not P[i]])
    for nm, a in (("u d d", (("u", 0), ("d", 1), ("d", 2))), ("Q L d", (("Q", 0, 1), ("L", 0, -1), ("d", 0))), ("L L e", (("L", 0, 1), ("L", 0, -1), ("e",))), ("Q Q D", (("Q", 0, 1), ("Q", 1, -1), ("D", 2))), ("u e D", (("u", 0), ("e",), ("D", 0)))):
        G = [f(*q) for q in a]; first = [z for z in itertools.product(*G) if not s.h[list(z)].sum() and s.good(z)]; odd = lambda z: "".join("+-"[P[i]] for i in z)
        l = [light(*q) for q in a] if nm[-1] != "D" else [light(*a[0]), light(*a[1]), f(*a[2])]; n = C(s.find(*z)[0] for z in itertools.product(*l)); print(f"   {nm}: first order", [(z, odd(z)) for z in first], "| light matter (D: all), least number of even fields: products", dict(sorted(n.items())))
    for nm, a in (("Q Q Q L", (("Q", 0, 1), ("Q", 1, -1), ("Q", 2, 1), ("L", 0, -1))), ("u u d e", (("u", 0), ("u", 1), ("d", 2), ("e",)))): print("  ", nm, "first order", [z for z in itertools.product(*[light(*q) for q in a]) if s.find(*z, most=3)[0] == 0]); print(f"   {nm}: least number of even fields: products", dict(sorted(C(s.find(*z, most=3)[0] for z in itertools.product(*[light(*q) for q in a])).items())), "(99: none up to three)")


if __name__ == "__main__": {"cure": cure, "proton": proton, "relax": relax, "strict": strict, "check": check}[sys.argv[1]](*sys.argv[2:])
