# ruff: noqa: E501
"""build-btau: bottom against tau, both born with three values in the one-top-rule class  (report build-btau.md)

need      : the ratio y_b / y_tau wanted at the string scale (only the top large), before any coefficient is computed
share LIST N...  : by charges and classes: bottom (Q of the top) and tau of one Hd; do they ask for the same values, or for all but one the same?
same LIST N SECONDS [OUT [PLANE OF Hu [alone]]] : string 17, exact rule: shared sets of three values for the Q of the top, and points (D = 0, no cubic F term) with one of them on
every LIST N... : the same question for terms of any order: a monomial shared by bottom and tau needs equal left charges, class AND right phases (nine numbers mod 3)
checks LIST N : vertices of the class with its own two turns (1,1,1)/3 and (0,1,2)/3 of the right side: mutual locality, and four and five fields in many orders
pure LIST N,N,... [SECONDS [POINTS]] : every (bottom, tau) pair with an exact shared set of three values: their two coefficients; equal exponent tables mean ratio exactly 1, the others are sampled
rule LIST N... : right states by mutual locality, against build_17.M64, on the three-field terms
place LIST FILE.json : at the points of `same`: every three-value term of the bottom and of any lepton with the fields that are on; the size of the product of the shared set that D = 0 allows; bottom over top
mass      : bottom mass if y_b = r y_tau at the string scale, r = 1, 1/2, 1/3
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_btau.py <command>
"""

import collections
import itertools
import sys
import time

import numpy as np
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here

C = collections.Counter

def need():
    import build_topbottom as tb
    c = 2**0.5
    for ms in (1e6, 1e8):
        t0, off = tb.share_from_higgs(c, ms)
        ref = None
        for name, kw, share in (("central", {}, t0), ("m_b + 0.006", {"mb": 4.192}, t0), ("alpha_s + 0.0009", {"a3": .1189}, t0), ("alpha_s - 0.0009", {"a3": .1171}, t0),
                                ("tan b = 1.5 fixed", {}, 1.5), ("tan b = 3 fixed", {}, 3.), ("tan b = 10 fixed", {}, 10.),
                                ("string scale / 3", {"M": 5.27e17 * .7 / 3}, t0)):
            tb.LAST.clear()                                              # `fall` may stop before y_b settles when it starts from an old solution
            for _ in range(3):
                r = tb.fall(c, ms, share, **kw)
            assert abs(r["bottom"] / kw.get("mb", tb.MB) - 1) < 1e-4 and abs(r["tau"] / tb.MTAU - 1) < 1e-4
            t, b, e = r["y at string"]
            ref = ref or b / e
            print(f"m_S {ms:.0e} {name:20s} tan b {share:6.3f} Higgs off {off:+.1f} top {r['top']:6.1f} M {r['M']:.2e} | y_t {t:.4f} y_b {b:.5f} y_tau {e:.5f} | y_b/y_tau {b / e:.4f} ({b / e / ref - 1:+.1%})  y_t/y_b {t / b:.0f} y_t/y_tau {t / e:.0f} y_b/g {b / r['g']:.5f} y_tau/g {e / r['g']:.5f}", flush=True)
        gl, hi = tb.eps_unit(r)
        print(f"   superpartner threshold of the bottom, all masses equal: {gl + hi:.4f} tan b = {(gl + hi) * t0:.3f} of y_b at most")


def mass():
    import build_topbottom as tb
    from scipy.optimize import brentq
    for ms in (3e3, 1e6, 1e8):
        tb.LAST.clear()
        t, off = tb.share_from_higgs(2**0.5, ms)

        def ratio(mb, t=t, ms=ms):
            tb.LAST.clear()
            for _ in range(3):
                r = tb.fall(2**0.5, ms, t, mb=mb)
            return r["y at string"][1] / r["y at string"][2]
        print(f"m_S {ms:.0e} tan b {t:.2f}: needed ratio {ratio(tb.MB):.3f};", "; ".join(f"ratio {n} -> m_b(m_b) = {brentq(lambda m, q=q: ratio(m) - q, 1.6, 7.5, xtol=1e-3):.2f} GeV" for n, q in (("1", 1.), ("1/2", .5), ("1/3", 1 / 3))), f"(measured {tb.MB})", flush=True)


def neutral(s):
    return np.nonzero((s.w == 0).all(1))[0]


def pairs_of(s, T, hd, q=None):
    """bottom pairs (Q of a top, d) and tau pairs (L, e) for one Hd"""
    qs = {T.lower(s, c[0][0]) for _, c in T.ups(s)} if q is None else {q}
    return list(itertools.product(sorted(qs), s.sel(T.DN[1]))), [(a, e) for a in s.sel(T.LE[0]) for e in s.sel(T.LE[1]) if a != hd]


def share(path, *which):
    import build_tau as T
    for i in map(int, which):
        s, t0 = T.load(path, "two")[i], time.time()
        k = np.random.default_rng(1).integers(-(2**40), 2**40, 24)
        F = np.c_[s.s.raw, s.s.sec]

        def key(v, k=k):
            v = np.asarray(v).copy()
            v[..., 22:] %= 3
            return v @ k
        N = neutral(s)
        A = np.array(list(itertools.combinations_with_replacement(N, 3)))
        cnt = C(key(F[A].sum(1)).tolist())
        one = C(key(F[N][:, None] - F[N][None]).ravel().tolist())
        res, same = C(), C()
        for hd in s.sel(T.HD):
            b, t = pairs_of(s, T, hd)
            nb, nt = [-F[[*x, hd]].sum(0) for x in b], [-F[[*x, hd]].sum(0) for x in t]
            kb, kt = key(nb).tolist(), key(nt).tolist()
            for (x, y, z), (x2, y2, z2) in itertools.product(zip(b, nb, kb, strict=True), zip(t, nt, kt, strict=True)):
                if not cnt[z] or not cnt[z2]:
                    continue
                res["pairs of masses, both with three-value terms"] += 1
                if z == z2:
                    res["same values (0 free sizes)"] += 1
                    same["Hd " + s.tag(hd) + " Q " + s.tag(x[0]) + " d " + s.tag(x[1]) + " | L " + s.tag(x2[0]) + " e " + s.tag(x2[1])] += cnt[z]
                elif one[int(key(y - y2))]:
                    res["two values shared at best (1 free size)"] += 1
                else:
                    res["at most one shared (2 or 3 free sizes)"] += 1
        print("string", i, dict(res), "; seconds", round(time.time() - t0), flush=True)
        for a, n in same.most_common(12):
            print("     ", a, "; terms with three values", n)


W3 = np.array([[np.cos(a), np.sin(a)] for a in 2 * np.pi / 3 * np.arange(3)]) * 2**.5 / 3        # v_f.v_g = (delta - 1/3)/3; a turned plane has right momentum +-v_f


class Local:
    """right states of every field of any string of the class, found by asking that all vertices are mutually local (same use as build_17.M64, which is right for string 17 only)"""

    def __init__(self, s):
        X, mult, n = s.s.X, s.s.m, len(s.s.X)
        G, H, cd = X @ X.T, np.zeros((n, 3)), []
        e = lambda f: np.eye(3, dtype=int)[f % 3]  # noqa: E731
        for a in range(n):
            tw = [int(-(s.s.sec[a][0] + s.s.sec[a][1] * p)) % 3 for p in range(3)]
            if s.U[a]:
                H[a, int(s.s.ph[a, 1]) * int(s.s.ph[a, 0]) % 3] = 1
                cd.append([np.zeros((3, 3), int)])
                continue
            H[a] = np.array(tw) / 3
            if 0 not in tw:
                g = 1 if tw[0] == 1 else -1
                cd.append([np.array([g * e(y - k * i) for i in range(3)]) for k in range(3) for y in range(3)])
            else:
                j = tw.index(0)
                cd.append([np.array([0 * e(0) if i == j else e(-k * (i - j)) if tw[i] == 1 else -e(k * (i - j)) for i in range(3)]) for k in range(3)])
        Q, HH = [np.array([(D @ W3).ravel() for D in c]) for c in cd], H @ H.T

        def fit(a, x, b):
            v = G[a, b] - HH[a, b] + 1 - Q[b] @ Q[a][x]
            return np.abs(v - np.round(v)) < 1e-6

        def go(al, depth=0):
            if any(al[b].sum() < mult[b] for b in range(n)):
                return None
            amb = [b for b in range(n) if al[b].sum() > mult[b]]
            if not amb:
                return al
            b = max(amb, key=lambda b: (mult[b] == 1, -al[b].sum()))
            for x in np.flatnonzero(al[b]):
                new = [al[c] & fit(b, x, c) for c in range(n)]
                if mult[b] == 1:
                    new[b] = np.arange(len(cd[b])) == x
                r = go(new, depth + 1) if depth < 12 else None
                if r is not None:
                    return r
            return None
        al = [np.ones(len(c), bool) for c in cd]
        for a in np.nonzero(s.U)[0]:
            al = [al[b] & fit(a, 0, b) for b in range(n)]
        al = go(al)
        assert al is not None, "no local assignment"
        self.copy = [(a, x) for a in range(n) for x in np.flatnonzero(al[a])]
        self.fa = np.array([a for a, _ in self.copy])
        self.D = np.array([cd[a][x] for a, x in self.copy])
        self.N = np.array([(H[a] * (1 if s.U[a] else 0) + (cd[a][x] < 0).sum(1)).round().astype(int) for a, x in self.copy])
        self.raw = s.s.raw[self.fa]

    def right(self, mon):
        r = self.D[list(mon)].sum(0) - (1 - self.N[list(mon)].sum(0))[:, None]
        return bool((r % 3 == 0).all() and (r >= 0).all())


def rule(path, *which):
    """is the new assignment the same rule as build_17.M64 on the three-field terms, and how many does it remove"""
    import build_17 as B
    import build_tau as T
    for i in map(int, which):
        s, t0 = T.load(path, "two")[i], time.time()
        m = Local(s)
        try:
            old = B.M64(s)
        except AssertionError:
            old = None
        cp = [collections.defaultdict(list), collections.defaultdict(list)]
        for z, mm in zip(cp, (m, old), strict=True):
            for x, a in enumerate(mm.fa.tolist() if mm else []):
                z[a].append(x)
        n = C()
        for a in range(len(s.w)):
            for b in range(a, len(s.w)):
                for c in s.third(a, b):
                    if c >= b:
                        k = [any(mm.right(z) for z in itertools.product(cc[a], cc[b], cc[c])) if mm else None for cc, mm in zip(cp, (m, old), strict=True)]
                        n["new keeps" if k[0] else "new removes", {None: "old rule fails", True: "old keeps", False: "old removes"}[k[1]], "ttt" if {s.s.nm[y] for y in (a, b, c)} == {"t"} else "other"] += 1
        print("string", i, "states", len(m.copy), dict(n), "; seconds", round(time.time() - t0), flush=True)


def exact(s, m, cp):
    """three-field terms with the exact rule for right-only turns (it takes away 12 t t t terms of string 17)"""
    old, memo = s.third, {}

    def third(a, b):
        k = (a, b) if a <= b else (b, a)
        if k not in memo:
            memo[k] = [c for c in old(*k) if any(m.right(z) for z in itertools.product(cp[k[0]], cp[k[1]], cp[c]))]
        return memo[k]
    s.third = third


def give(s, a, zs):
    return {c for z in zs for b in s.sel(z) for c in s.third(a, b)}


def tops(s, T):
    """(Hu, Q, u) where every mirror of Q and u has some mass term"""
    neg = {k: tuple(-x for x in v) for k, v in T.KIND.items()}
    return [(hu, *cu[0]) for hu, cu in T.ups(s) if all(any(s.third(a, b) for a in s.sel(T.KIND[k])) for k in "Qu" for b in s.sel(neg[k]))]


def shared(s, T, m, cp, q, hd, ban):
    """[(d, L, e, sets of three values allowed for both by the exact rule, no two of them in a cubic term)]"""
    F = np.c_[s.s.raw, s.s.sec]
    N = np.array([a for a in neutral(s) if a not in ban and not s.third(a, a)])
    k = np.random.default_rng(1).integers(-(2**40), 2**40, 22)
    H = s.s.raw @ k
    A = np.array(list(itertools.combinations_with_replacement(N, 3)))
    K = H[A].sum(1)
    o = np.argsort(K)
    A, K = A[o], K[o]
    b, t = pairs_of(s, T, hd, T.lower(s, q))
    by = collections.defaultdict(list)
    for x in t:
        by[(tuple(F[list(x)].sum(0)[:22].tolist()), tuple((F[list(x)].sum(0)[22:] % 3).tolist()))].append(x)
    out = []
    for x in b:
        g = by.get((tuple(F[list(x)].sum(0)[:22].tolist()), tuple((F[list(x)].sum(0)[22:] % 3).tolist())), [])
        if not g:
            continue
        r = -H[[*x, hd]].sum()
        W = [tuple(c) for c in A[np.searchsorted(K, r, "left"):np.searchsorted(K, r, "right")].tolist() if not any(s.third(c[i], c[j]) for i, j in ((0, 1), (0, 2), (1, 2)))]
        ok = lambda f, c: any(m.right(z) for z in itertools.product(*(cp[y] for y in (*f, hd, *c))))  # noqa: E731
        W1 = [c for c in W if ok(x, c)]
        for le in g:
            W2 = [c for c in W1 if ok(le, c)]
            out.append((x[1], *le, W2, len(W), len(W1), bool((F[[*x, hd]].sum(0)[:22] == 0).all())))
    return out


def same(path, i, seconds, out=None, plane=None, alone=None):
    import json

    import build_tau as T
    s, t0, n, best = T.load(path, "two")[int(i)], time.time(), C(), []
    m, cp = Local(s), collections.defaultdict(list)
    for x, a in enumerate(m.fa.tolist()):
        cp[a].append(x)
    exact(s, m, cp)
    neg = {k: tuple(-x for x in v) for k, v in T.KIND.items()}
    for (hu, q, u), h in itertools.product(tops(s, T), s.sel(T.HD)):
        if s.s.m[h] > 1 or plane is not None and s.s.ph[hu, 1] != int(plane):
            continue
        d, le = T.cell3(s, h)
        ban = give(s, hu, [T.HD]) | give(s, q, [neg["Q"]]) | give(s, u, [neg["u"]]) | give(s, h, [T.HDc])
        S = shared(s, T, m, cp, q, h, ban)
        good = [x for x in S if x[3] and not x[6]]                       # x[6]: both have their first-order mass
        if good:
            print("Hu", s.tag(hu), "Hd", s.tag(h), "field", h, "; (d; L, e) with the same need", len(S), "; with a shared exact set of three", len(good), "; seconds", round(time.time() - t0), flush=True)
        for x in good:
            print("    d", s.tag(x[0]), x[0], "| L", s.tag(x[1]), x[1], "e", s.tag(x[2]), x[2], "; sets by charges, exact for the bottom, exact for both:", x[4], x[5], len(x[3]), "; fields neutral by themselves" if x[6] else "")
        want = [sorted({c for a in s.sel(T.KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel(neg[k])]
        for x in good:
            if time.time() - t0 > float(seconds):
                n["not tried"] += 1
                continue
            spare = [y[1:3] for y in S if y[0] == x[0] and y[1:3] != x[1:3] and y[3] and not {*y[1:3]} & {*x[1:3]}] if alone else []   # other lepton pairs with the same sets: one member must marry at first order
            r, msg = T.solve(s, want, ban | give(s, x[0], [tuple(-z for z in T.DN[1])]) | give(s, x[1], [(0, 0, 1, 3)]) | give(s, x[2], [neg["e"]]), d + le + spare, 8, (x[3],))
            n[msg] += 1
            if r is None:
                print("     ", x[:3], msg, flush=True)
                continue
            up, tab = T.report(s, r[0], hu)
            o = set(r[0].tolist())
            on = [c for c in x[3] if set(c) <= o]
            p = [round(T.parts(s, z, r[0])[y], 2) for z, y in ((T.DN[1], x[0]), (T.LE[0], x[1]), (T.LE[1], x[2]))]
            print("      POINT", x[:3], "(up, down, lepton) at first order", (up, *tab.get(h, ("Hd not light",))), "; fields on", len(o), "; D", f"{r[2]:.0e}", "; light parts of d, L, e", p, "; sets on", on, flush=True)
            best.append({"string": int(i), "hu_field": int(hu), "hd_field": int(h), "q": int(q), "u": int(u), "d": int(x[0]), "L": int(x[1]), "e": int(x[2]), "sets_on": [[int(z) for z in c] for c in on], "on_field": r[0].tolist(), "size": np.round(r[1], 6).tolist(),
                         "on": [[s.s.nm[c], s.s.raw[c].tolist()] for c in r[0]], "D": r[2], "first order": [up, *map(int, tab.get(h, (-1, -1)))], "light parts": p})
    print("outcomes", dict(n))
    if out:
        json.dump(best, open(out, "w"))


def phases(m):
    """nine numbers mod 3 per copy; a term with any number of fields needs their sum to be 1 (this is the congruence in M64.right)"""
    return (m.D + m.N[:, :, None]).reshape(len(m.N), 9) % 3


def every(path, *which):
    import build_tau as T
    for i in map(int, which):
        s, t0, n = T.load(path, "two")[i], time.time(), C()
        m, cp = Local(s), collections.defaultdict(list)
        for x, a in enumerate(m.fa.tolist()):
            cp[a].append(x)
        V, F = phases(m), np.c_[s.s.raw, s.s.sec]
        N = neutral(s)
        need = {tuple([*(-F[[q, d, hd]].sum(0))[:22].tolist(), *((-F[[q, d, hd]].sum(0))[22:] % 3).tolist()]) for hd in s.sel(T.HD) for q, d in pairs_of(s, T, hd)[0]}
        A = np.array(list(itertools.combinations_with_replacement(N, 3)))
        G = F[A].sum(1)
        G[:, 22:] %= 3
        kk = np.random.default_rng(1).integers(-(2**40), 2**40, 24)
        sel = np.isin(G @ kk, [int(np.array(z) @ kk) for z in need])
        trip = collections.defaultdict(list)
        for c, g in zip(A[sel].tolist(), G[sel].tolist(), strict=True):
            trip[tuple(g)].append(c)
        full = lambda f, V=V, cp=cp: {tuple((V[list(z)].sum(0) % 3).tolist()) for z in itertools.product(*(cp[y] for y in f))}  # noqa: E731
        for hd in s.sel(T.HD):
            b, t = pairs_of(s, T, hd)
            by = collections.defaultdict(list)
            for x in t:
                r = F[list(x)].sum(0)
                by[(*r[:22].tolist(), *(r[22:] % 3).tolist())].append(x)
            for x in b:
                r = F[list(x)].sum(0)
                z3 = -(r + F[hd])
                mons = trip.get((*z3[:22].tolist(), *(z3[22:] % 3).tolist()), []) if r[:22].any() else []
                for y in by.get((*r[:22].tolist(), *(r[22:] % 3).tolist()), []):
                    cell = [any(m.right(z) for z in itertools.product(*(cp[k] for k in (*f, hd)))) and not (F[[*f, hd]].sum(0)[:22]).any() for f in (x, y)]
                    n["left charges and class equal"] += 1
                    if full(x) & full(y) and not any(cell):
                        ok = [[any(m.right(z) for z in itertools.product(*(cp[k] for k in (*f, hd, *c)))) for f in (x, y)] for c in mons]
                        w = [k for c, k in zip(mons, ok, strict=True) if not any(s.third(c[g], c[j]) for g, j in ((0, 1), (0, 2), (1, 2)))]
                        n["    of those that can agree and are not first order: sets of three by charges", "some" if mons else "none", "; exact for bottom, tau, both", any(k[0] for k in ok), any(k[1] for k in ok), any(all(k) for k in ok),
                          "; both, without cubic terms inside the set", any(all(k) for k in w), "; same planes and turns", s.tag(x[0])[0] + s.tag(x[1])[0] + " " + s.tag(y[0])[0] + s.tag(y[1])[0], "Hd", s.tag(hd)[0]] += 1
                    n["right phases", "can agree" if full(x) & full(y) else "never agree", "| first-order mass: bottom, tau", *cell] += 1
        print("string", i, "; seconds", round(time.time() - t0))
        for k, v in sorted(n.items(), key=str):
            print("    ", k if isinstance(k, str) else " ".join(map(str, k)), ":", v)


# ---------------------------------------------------------------- vertices of the class
def engine(path, i):
    """the class of build_ladder (exponentials on both sides) for right-only turns.  Plane by plane the turn is a shift by v_f, and dZ = sum over f of exp(-3i v_f.X) / sqrt 3"""
    import build_ladder as bl
    import build_tau as T
    from m30_values import integer_basis

    s = T.load(path, "two")[int(i)]
    m = Local(s)

    class St:
        pass
    st = St()
    a = m.fa
    st.P = s.s.X[a]
    st.q = np.einsum("xif,fk->xik", m.D, W3).reshape(len(a), 6)
    n1, n2 = (m.D > 0).sum(2), (m.D < 0).sum(2)
    st.H = (n1 + 2 * n2) / 3 + np.array([[float(s.U[f]) * (j == m.N[x].argmax()) for j in range(3)] for x, f in enumerate(a)])
    assert np.abs(st.H.sum(1) - 1).max() < 1e-9 and np.abs((st.q**2 + 0).sum(1) + (st.H**2).sum(1) - 1).max() < 1e-9 and np.abs((st.P**2).sum(1) - 2).max() < 1e-9
    st.gauge = s.s.roots

    class Lock(bl.Five):
        def __init__(self):
            self.s, self.np = st, 22
            z = np.zeros

            def row(P=None, q=None, sp=(0, 0), h=(0, 0, 0), g=0.0):
                return np.r_[z(22) if P is None else P, z(6) if q is None else q, sp, h, g]
            self.R = np.zeros((9, 6))
            for y, f in itertools.product(range(3), repeat=2):
                self.R[3 * y + f, 2 * y:2 * y + 2] = -3 * W3[f]
            n = range(len(st.P))
            self.fp = np.array([row(st.P[x], st.q[x], (.5, .5), st.H[x] - .5, -.5) for x in n])
            self.fm = np.array([row(st.P[x], st.q[x], (-.5, -.5), st.H[x] - .5, -.5) for x in n])
            self.b1 = np.array([row(st.P[x], st.q[x], h=st.H[x], g=-1) for x in n])
            self.d = np.r_[np.ones(22), -np.ones(11), 1.0]
            self.pc = [(r // 3, r, row(q=self.R[r], h=-np.eye(3)[r // 3], g=1)) for r in range(9)]
            _, b = integer_basis(np.vstack([self.fp, self.fm, self.b1, np.array([x[2] for x in self.pc]), np.array([row(P=x) for x in st.gauge])]))
            G = (b * self.d) @ b.T
            self.off = float(np.abs(G - G.round()).max())
            assert self.off < 1e-5, ("vertices not mutually local", self.off)
            G = G.round().astype(np.int64)
            o = np.diag(G)
            self.B = np.tril(G + np.outer(o, o), -1) % 2 + np.diag((o * (o + 1) // 2) % 2)
            self.pinv = np.linalg.pinv(b)
            self.C = {(y, r): 3**-.5 for y, r, _ in self.pc}
    F = Lock().prepare()
    F.str, F.m, F.cp = s, m, collections.defaultdict(list)
    for x, y in enumerate(a.tolist()):
        F.cp[y].append(x)
    exact(s, m, F.cp)
    return F


def checks(path, i, seconds=40):
    """four and five fields: the size must not depend on which are the fermions, on the pictures nor on the fixed points; and the exact rule must be necessary"""
    F, rng = engine(path, i), np.random.default_rng(2)
    print("string", i, "states", len(F.s.P), "; vertices mutually local, error", f"{F.off:.0e}")
    k = rng.integers(-(2**40), 2**40, 22)
    H = F.str.s.raw[F.m.fa] @ k
    n = len(H)
    x, y = np.triu_indices(n)
    two = H[x] + H[y]
    o = np.argsort(two)
    srt = two[o]
    sizes, worst, cnt = C(), 0., C()
    for want in (4, 5):
        t1 = time.time()
        while time.time() - t1 < float(seconds) / 2:
            f = rng.integers(n, size=want - 2)
            c = o[np.searchsorted(srt, -H[f].sum(), "left"):np.searchsorted(srt, -H[f].sum(), "right")]
            if not len(c):
                continue
            c = c[rng.integers(len(c))]
            g = [*map(int, f), int(x[c]), int(y[c])]
            if len(set(g)) < want:
                continue
            r = F.m.right(g)
            if not r and rng.random() > .03:
                continue
            pms = [p for p in itertools.permutations(range(want)) if want == 4 or p[0] < p[1]]
            v = [(F.lam4 if want == 4 else F.lam5)(*(g[q] for q in pms[j])) for j in rng.permutation(len(pms))[:6 if want == 4 else 4]]
            if any(p for _, p in v):
                cnt[want, "massless exchange"] += 1
                continue
            z = [abs(q) / np.pi ** (want - 3) for q, _ in v]
            cnt[want, "rule allows" if r else "rule forbids", "not zero" if max(z) > 1e-6 else "zero"] += 1
            if max(z) > 1e-6:
                worst = max(worst, (max(z) - min(z)) / max(z))
                sizes[want, round(max(z), 4)] += 1
    print("terms", dict(cnt))
    print("largest relative difference between orders", f"{worst:.1e}", "; sizes N", sorted(sizes.items()))


def table6(F, f, slot=None):
    """for six fields: best convergent orders [(margin, number of terms, order, terms)]"""
    import build_tower as W
    g = slot or next(z for z in itertools.product(*(F.cp[y] for y in f)) if F.m.right(z))
    out = []
    for pm in itertools.permutations(range(6)):
        if pm[0] > pm[1] or pm[3] > pm[4] or pm[4] > pm[5]:
            continue
        T = [t for t in W.terms(F, [g[a] for a in pm]) if abs(t[0]) > 1e-9]
        if T:
            out.append((round(min(W.margin(t[1] + t[2]) for t in T), 3), len(T), pm, T))
    return sorted(out, key=lambda b: (-b[0], b[1]))


def form(le, ri):
    """name of a one-term integrand that does not depend on the order of the points"""
    A = np.round(3 * le).astype(int) * 100 + np.round(3 * ri).astype(int)
    np.fill_diagonal(A, 0)
    return min(tuple(A[np.ix_(q, q)][np.triu_indices(6, 1)].tolist()) for q in map(list, itertools.permutations(range(6))))


VAL = {}                                                                 # integrals already done, by the name of the integrand


def pure(path, which, seconds=45, points=150000):
    for i in which.split(","):
        pure1(path, i, seconds, points)


def pure1(path, i, seconds, points):
    import build_tau as T
    import build_tower as W
    F, t0 = engine(path, i), time.time()
    s, m, cp = F.str, F.m, F.cp
    X, V = np.c_[s.s.raw, s.s.sec], phases(m)
    kk = np.random.default_rng(1).integers(-(2**40), 2**40, 24)
    A = np.array(list(itertools.combinations_with_replacement(neutral(s), 3)))
    G = X[A].sum(1)
    G[:, 22:] %= 3
    K = G @ kk
    o = np.argsort(K)
    A, K = A[o], K[o]
    ok = lambda f: any(m.right(z) for z in itertools.product(*(cp[y] for y in f)))  # noqa: E731
    full = lambda f: {tuple((V[list(z)].sum(0) % 3).tolist()) for z in itertools.product(*(cp[y] for y in f))}  # noqa: E731
    top = {T.lower(s, c[0][0]): s.tag(hu) for hu, c in T.ups(s)}
    val, rows, name = VAL, [], {}
    for hd in s.sel(T.HD):
        b, t = pairs_of(s, T, hd)
        by = collections.defaultdict(list)
        for x in t:
            r = X[list(x)].sum(0)
            by[(*r[:22].tolist(), *(r[22:] % 3).tolist())].append(x)
        for x in b:
            r = X[list(x)].sum(0)
            z = -(r + X[hd])
            if not z[:22].any():
                continue
            z[22:] %= 3
            S = None
            for y in by.get((*r[:22].tolist(), *(r[22:] % 3).tolist()), []):
                if not full(x) & full(y):
                    continue
                if S is None:
                    k = int(z @ kk)
                    S = [c for c in A[np.searchsorted(K, k, "left"):np.searchsorted(K, k, "right")].tolist() if ok((*x, hd, *c))]
                for c in S:
                    if ok((*y, hd, *c)):
                        rows.append((x, y, hd, tuple(c), any(s.third(c[i], c[j]) for i, j in ((0, 1), (0, 2), (1, 2)))))
    print("string", i, "; shared exact sets of three, counted with their pair", len(rows), "; with a cubic term inside", sum(r[4] for r in rows), "; seconds", round(time.time() - t0), flush=True)
    out, tot = collections.defaultdict(C), C()
    seen = C()
    for x, y, hd, c, f in rows:
        seen[x, y, hd] += not f
        if f or seen[x, y, hd] > 2:                                      # two sets of values per pair are enough: their integrands repeat
            continue
        n = []
        for pr in (x, y):
            g = (*pr, hd, *c)
            if g not in name:
                name[g] = "zero"
                val["zero"] = ("zero", 0., 0.)
                for slot in itertools.product(*(cp[y] for y in g)):      # copies of the same field
                    if m.right(slot) and W.nonzero(F, slot):
                        best = table6(F, g, slot)
                        name[g] = form(*best[0][3][0][1:]) if best[0][1] == 1 else ("several terms", g)
                        break
                if name[g] not in val:
                    if time.time() - t0 > float(seconds):
                        n.append(None)
                        continue
                    v, e = W.plane_mc(best[0][3], int(points), 8, seed=1)
                    val[name[g]] = (len(val), round(abs(v) / np.pi**3, 2), round(e / np.pi**3, 2))
                    print("   integrand", val[name[g]][0], ": N3 =", *val[name[g]][1:], "(value, error); margin", best[0][0], "terms", best[0][1], "; seconds", round(time.time() - t0), flush=True)
            n.append(val.get(name[g]))
        how = "not sampled" if None in n else f"zero for {'both' if n[0] == n[1] else 'the bottom' if n[0][0] == 'zero' else 'tau'}" if "zero" in (n[0][0], n[1][0]) else "ratio 1, same integrand" if n[0][0] == n[1][0] else f"ratio {n[0][1] / n[1][1]:.2f}"
        tot[how] += 1
        out[f"top Higgs {top[x[0]]}, Hd {s.tag(hd)}, tau {s.tag(y[0])} {s.tag(y[1])}, d {s.tag(x[1])}"][how] += 1
    print("  string", i, "all together:", dict(tot), "; seconds", round(time.time() - t0), flush=True)
    for k, v in out.items():
        print("      ", k, dict(v))


def place(path, js):
    import json

    import build_tau as T
    import build_tower as W
    from scipy.optimize import linprog
    P = json.load(open(js))
    F = engine(path, P[0]["string"])
    s, m, cp = F.str, F.m, F.cp
    X = np.c_[s.s.raw, s.s.sec]
    lam = 3.16113576
    c = 2 * 4 * np.pi / 25 / (192 * np.pi**2)                            # g_st^2 = 2 g^2, 1/alpha = 25: |S|^2 = c x / xi in units of M_P^2
    for n, p in enumerate(P):
        on, hd = p["on_field"], p["hd_field"]
        ql = T.lower(s, p["q"])
        S = [tuple(z) for z in itertools.combinations_with_replacement(on, 3)]
        need = collections.defaultdict(list)
        for z in S:
            r = X[list(z)].sum(0)
            need[(*(-r[:22]).tolist(), *(-r[22:] % 3).tolist())].append(z)
        print(f"point {n}: d {s.tag(p['d'])} {p['d']}, L {s.tag(p['L'])} {p['L']}, e {s.tag(p['e'])} {p['e']}, Hd {s.tag(hd)} {hd}; fields on {len(on)}, D {p['D']:.0e}, first order (up, down, lepton) {p['first order']}, light parts {p['light parts']}")
        for name, As, Bs in (("bottom", {ql: 1.}, T.parts(s, T.DN[1], np.array(on))), ("lepton", T.parts(s, T.LE[0], np.array(on)), T.parts(s, T.LE[1], np.array(on)))):
            hit = []
            for a, b in itertools.product(As, Bs):
                if As[a] < .02 or Bs[b] < .02 or hd in (a, b):
                    continue
                r = X[[a, b, hd]].sum(0)
                for z in need.get((*r[:22].tolist(), *(r[22:] % 3).tolist()), []):
                    f = (a, b, hd, *z)
                    slot = [t for t in itertools.product(*(cp[y] for y in f)) if m.right(t) and W.nonzero(F, t)]
                    if slot:
                        hit.append((a, b, tuple(map(int, z)), round(As[a], 2), round(Bs[b], 2)))
            print("    three-value terms of the", name, "(fields, set, light parts):", hit)
        A, tr = s.s.X[on], s.s.m @ s.s.X
        x = np.array(p["size"])
        xi = -((x @ A) @ tr) / (tr @ tr)
        for z in p["sets_on"]:
            k = [on.index(i) for i in z]
            v = np.sqrt(x[k] * c / xi)
            def lp(q, A=A, tr=tr, on=on, **kw):
                r = linprog(q, A_eq=np.c_[A.T, np.zeros((22, len(q) - len(on)))], b_eq=-tr, bounds=(0, None), **kw)   # in units of c
                assert r.status in (0, 3), r.message
                return r
            lo, hi = [], []
            for j in k:
                e = np.eye(len(on))[j]
                lo.append(np.sqrt(max(lp(e).fun, 0) * c))
                r = lp(-e)
                hi.append(np.sqrt(-r.fun * c) if r.status == 0 else np.inf)
            low = np.sqrt(lp(np.r_[np.zeros(len(on)), 1], A_ub=np.array([[float(i == j) for i in range(len(on))] + [-1.] for j in k]), b_ub=np.zeros(3)).x[-1] * c)
            f = lambda w: 2**.5 * lam**3 * float(np.prod(w))  # noqa: E731
            print("    shared set", z, ": S / M_P as found", v.round(3), "; each alone goes from", np.round(lo, 3), "to", np.round(hi, 3), "; the three can be below", round(low, 3), "at once")
            print(f"       bottom over top as found {f(v):.4f}; needed 0.0100 to 0.0110, that is S = {(0.0100 / 2**.5 / lam**3)**(1 / 3):.4f} to {(0.0110 / 2**.5 / lam**3)**(1 / 3):.4f} for three equal values", flush=True)
            rng = np.random.default_rng(0)
            for floor in (.05, .03, .01):                                # smallest product with every field on above the floor; the allowed set is convex, so every larger product exists too
                best = None
                for _ in range(20):
                    g = np.zeros(len(on))
                    g[k] = rng.random(3)
                    for _ in range(12):
                        r = linprog(g, A_eq=A.T, b_eq=-tr, bounds=(floor**2 / c, None))
                        if r.status:
                            break
                        w = np.sqrt(r.x[k] * c)
                        if best is None or w.prod() < best[0]:
                            best = w.prod(), w, np.sqrt(r.x.max() * c)
                        g[k] = 1 / r.x[k]
                print(f"       every value above {floor}:", "no solution" if best is None else f"smallest bottom over top {f(best[1]):.4f} with the three at {best[1].round(3)}, largest value of all {best[2]:.3f}", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
