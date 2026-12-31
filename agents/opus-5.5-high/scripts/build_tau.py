# ruff: noqa: E501, E741
r"""build-tau: who is heavy at first order, for up, down and lepton at once (report build-tau.md)

Same strings as build_planefam.py (one copy) and build_onetop.py (two copies).  No new strings.

table                    : every choice of the shifts of Q, u, d and what they force on L, e, Hu, Hd; then the two Higgses and the spent plane
cells LIST KIND          : first-order partners of every plane Higgs in all the strings (KIND one or two)
good LIST KIND N SECONDS : string N: D = 0 for the whole group, no cubic F, only our forces, one heavy up, and an Hd that gives no down and no lepton mass at first order
own LIST KIND N SECONDS   : the same, for each plane Hd of the copy of the top
stored JSON LIST         : the stored points of build_planefam.json, all light Hd
orders LIST N ...        : by charges, how many bottom and tau terms exist with 0, 1, 2, 3 values; and whether every term has 3, 6, 9... fields
later LIST N FILE.json   : at that point, how many values the bottom and the tau need (needs build_17.py of branch build-planefam in the path)
ladder LIST N SECONDS plane|turned OUT : one point for every Hd of string N, with those orders
both LIST N SECONDS FILE.json : a point with the good table and three values for the bottom and for the tau
sizes LIST FILE.json A,B,C D,E,F : sizes of the values, and of the two masses with them
LIST is the file OUT.pkl.list written by 'simple' of build_planefam.py or by 'show' of build_onetop.py
"""
import collections
import itertools
import json
import pickle
import sys
import time

import numpy as np
from build_onetop import GEN1, Two, light
from build_planefam import BASE, KIND, SM, Y0, String

C = collections.Counter
HD, HDc = (0, 0, 1, -3), (0, 0, -1, 3)                                # components of the down and of the up Higgs that enter the masses


# ---------------------------------------------------------------- the rule by itself
def masses(x, y, h):
    """cells (plane of the first, plane of the second) for a Higgs in plane h, offsets x, y, z with x + y + z = 0: planes all different and labels all different"""
    z = -x - y
    return [(p, q) for p, q in itertools.product(range(3), repeat=2) if len({p, q, h}) == 3 and len({(p - x) % 3, (q - y) % 3, (h - z) % 3}) == 3]


def table():
    rows = C()
    for Q, u, d in itertools.product(range(3), repeat=3):
        Hu, Hd, Dc = -(Q + u) % 3, -(Q + d) % 3, -(u + d) % 3          # u d Dc is a term of the 27^3
        e = -(Q + u) % 3                                                # u e D with D = -2 Q
        L = -(e + Hd) % 3
        assert L == -(Q + Dc) % 3 and (Q + u + e) % 3 == 0              # Q L Dc; R17090
        n = [{len(masses(*k, h)) for h in range(3)} for k in ((Q, u), (Q, d), (L, e))]
        assert all(len(i) == 1 for i in n)
        n = tuple(i.pop() for i in n)
        assert n == (2 - (Q != u), 2 - (Q != d), 2 - (u != d))
        su5 = [k for k, v in (("usual (u)", u), ("flipped (d)", d), ("third (D*)", Dc)) if v == Q]
        rows[n, tuple(su5)] += 1
        print("Q u d", (Q, u, d), "-> D*", Dc, "L", L, "e", e, "Hu", Hu, "Hd", Hd, "| masses up, down, lepton", n, "| SU(5) that keeps colour and weak together:", su5 or "none")
    for k, v in sorted(rows.items(), key=str):
        print(v, "choices: up, down, lepton", k[0], "; colour and weak still together in", k[1] or "no SU(5)")
    print("Hu in the spent plane 0; shifts Q = 2, u = d = 1, L = e = 0")
    for h, dead in itertools.product(range(3), ((), ("L",), ("e",), ("L", "e"))):
        up = [c for c in masses(2, 1, 0) if 0 not in c]
        dn = [c for c in masses(2, 1, h) if c[0] != 0]                  # Q of plane 0 is heavy
        le = [c for c in masses(0, 0, h) if not ("L" in dead and c[0] == 0 or "e" in dead and c[1] == 0)]
        print("  Hd in plane", h, "; also spent in plane 0:", dead or "nothing", "; up", up, "down", dn, "lepton (L, e)", le, "->", (len(up), len(dn), len(le)))


# ---------------------------------------------------------------- strings
class One(Two):
    """a string with one copy of our forces and a hidden piece in Y"""

    def __init__(self, r):
        self.lab, self.V1, V2, self.t, h = r[:5]
        s = self.s = String(self.V1, V2, self.t)
        self.G2, self.six = np.zeros((4, 22)), None
        self.D = np.vstack([BASE, 6 * (Y0 + h)])
        self.w = self.w1 = np.round(s.X @ self.D.T).astype(int)
        self.U = np.array([x == "U" for x in s.nm])
        self.key = collections.defaultdict(list)
        for a, x in enumerate(s.raw.tolist()):
            self.key[tuple(x)].append(a)
        self.links = []


def load(path, kind):
    L = pickle.load(open(path, "rb"))
    return [One(r) for r in L] if kind == "one" else [x[0] for x in L]


def own(s, a):
    """plane field of copy 1"""
    return s.U[a] and (s.w[a, :3] == np.round(s.s.X[a] @ GEN1.T).astype(int)[:3]).all()


def cells(s, z, x, y):
    return [(a, b) for a in s.sel(x) for b in s.third(a, z) if tuple(s.w[b]) == y]


UP, DN, LE = ((1, 0, 1, 1), (-1, 0, 0, -4)), ((1, 0, -1, 1), (-1, 0, 0, 2)), ((0, 0, -1, -3), (0, 0, 0, 6))


def cell3(s, hd):
    """for the component (0,0,1,-3) of a down Higgs: down cells (Q, d) and lepton cells (L, e) as fields"""
    return cells(s, hd, *DN), cells(s, hd, *LE)


def scan_cells(path, kind):
    for i, s in enumerate(load(path, kind)):
        nu, nd = C(), C()
        for h in s.sel(HDc):
            nu["plane" if s.U[h] else "turned", sum(int(s.U[a] and s.U[b]) for a, b in cells(s, h, *UP)), len(cells(s, h, *UP))] += 1
        for h in s.sel(HD):
            d, e = cell3(s, h)
            nd["plane" if s.U[h] else "turned", len(d), sum(int(s.U[a] and s.U[b]) for a, b in e), len(e)] += 1
        print(i, "Hu (class, up masses from planes, all):", dict(nu), "; Hd (class, down, lepton from planes, lepton all):", dict(sorted(nd.items())))


def solve(s, want, ban, dead, tl, three=(), cuts=(), near=None, caps=None, floor=.03):
    """as solve of build_onetop, plus: for every cell (a, b) of dead, a or b gets a mass with a mirror that no other field on can touch; three: lists of sets of fields, one whole set of each list on; cuts: sets of fields never all on; near: fields to keep on if possible; caps: largest x / xi of some fields; floor: smallest over largest x"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix
    X, m = s.s.X, s.s.m
    N = np.array([a for a in np.nonzero((s.w == 0).all(1))[0] if a not in ban and not s.third(a, a)])
    P, k, pos = X[N], len(N), {a: x for x, a in enumerate(N)}
    whole, drop = [], set()
    if s.links:
        for lo, hi in ((0, 2), (2, 3)):
            g = collections.defaultdict(list)
            for x, a in enumerate(N):
                if s.w1[a, lo:hi].any():
                    q = np.linalg.qr(np.vstack([GEN1[lo:hi], s.G2[lo:hi]]).T)[0]
                    g[s.s.nm[a], tuple((np.round(X[a] - X[a] @ q @ q.T, 3) + 0.).tolist())].append(x)
            for v in g.values():
                if len(v) == (2, 3)[lo == 0]:
                    whole.append(v)
                else:
                    drop |= set(v)
    rk = {tuple(r) for r in np.round(s.s.roots, 4).tolist()}
    E2 = [(x, y) for x in range(k) for y in range(x + 1, k) if s.third(N[x], N[y]) or (s.s.nm[N[x]] == s.s.nm[N[y]] and min(m[N[x]], m[N[y]]) < 2 and tuple(np.round(P[x] - P[y], 4).tolist()) in rk)]
    W = [[pos[a] for a in q if a in pos] for q in want]
    if not all(W):
        return None, "a mirror of Q or u has no field"
    z, need, off = {}, [], []                                           # z[a, b]: a marries the mirror b and nobody else does
    for cell in dead:
        opts = []
        for a in cell:
            if m[a] > 1:
                continue
            for b in s.sel(tuple(-s.w[a])):
                f = [pos[c] for c in s.third(a, b) if c in pos]
                if f and (a, b) not in z:
                    z[a, b] = len(z)
                    need.append((z[a, b], f))
                    off += [(z[a, b], pos[c]) for a2 in s.sel(tuple(s.w[a])) if a2 != a for c in s.third(a2, b) if c in pos]
                if f:
                    opts.append(z[a, b])
        if not opts:
            return None, "a cell cannot be emptied"
        W.append([-1 - o for o in opts])
    for q in three:
        opts = []
        for c in q:
            if all(a in pos for a in c):
                j = len(z)
                z[j] = j
                need += [(j, [pos[a]]) for a in c]
                opts.append(j)
        if not opts:
            return None, "no set of three"
        W.append([-1 - o for o in opts])
    nz, tr, cons = len(z), m @ X, []
    an, n = np.linalg.norm(tr) > 1e-6, 2 * k + 1 + nz

    def lc(rows, lo, hi):
        if rows:
            A = lil_matrix((len(rows), n))
            for i, r in enumerate(rows):
                for j, c in r:
                    A[i, j] += c
            cons.append(LinearConstraint(A.tocsr(), lo, hi))

    def col(x):
        return k + x if x >= 0 else 2 * k - x                           # -1 - o -> 2k + 1 + o
    lc([[(k + x, 1), (k + y, 1)] for x, y in E2], -np.inf, 1)
    lc([[(x, 1), (k + x, -1)] for x in range(k)], -np.inf, 0)
    lc([[(x, 1), (k + x, -floor)] for x in range(k)], 0, np.inf)
    lc([[(pos[a], 1), (2 * k, -c)] for a, c in (caps or {}).items() if a in pos], -np.inf, 0)
    lc([[(o + g[0], 1), (o + y, -1)] for g in whole for y in g[1:] for o in (0, k)] + [[(k + x, 1)] for x in drop], 0, 0)
    lc([[(x, P[x, i]) for x in range(k) if abs(P[x, i]) > 1e-9] + [(2 * k, tr[i])] for i in range(22)], 0, 0)
    lc([[(col(x), 1) for x in q] for q in W], 1, np.inf)
    ours = np.linalg.qr(s.D.T)[0]
    lc([[(k + x, 1) for x in range(k) if abs(P[x] @ r) > 1e-7] for r in s.s.roots if s.links or np.linalg.norm(r - ours @ (ours.T @ r)) > 1e-6], 1, np.inf)
    lc([[(2 * k + 1 + j, 1)] + [(k + x, -1) for x in f] for j, f in need], -np.inf, 0)
    lc([[(2 * k + 1 + j, 1), (k + x, 1)] for j, x in off], -np.inf, 1)
    lc([[(k + pos[a], 1) for a in c] for c in cuts if all(a in pos for a in c)], -np.inf, np.array([len(c) - 1 for c in cuts if all(a in pos for a in c)]))
    t0, rng = time.time(), np.random.default_rng(7)
    goal = None if near is None else np.where(np.isin(N, list(near)), -1., 1.)
    while time.time() - t0 < tl:
        r = milp(np.r_[np.zeros(k), rng.random(k) - .35 if near is None else goal, 0, np.zeros(nz)], integrality=np.r_[np.zeros(k), np.ones(k), 0, np.ones(nz)], constraints=cons, options={"time_limit": max(1, tl - time.time() + t0), "mip_rel_gap": .9 if near is None else .3},
                 bounds=Bounds(np.r_[np.zeros(2 * k), 1e-3 * an, np.zeros(nz)], np.r_[np.ones(2 * k), 1. * an, np.ones(nz)]))
        if r.x is None:
            return None, "impossible" if r.status == 2 else "time"
        on = np.nonzero(r.x[k:2 * k] > .5)[0]
        null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7):]
        if len(null) == 4:
            v = r.x[on]
            return (N[on], v, float(abs(v @ P[on] + r.x[2 * k] * tr).max())), "found"
        extra = np.linalg.svd(null - null @ ours @ ours.T)[2][0]
        lc([[(k + x, 1) for x in range(k) if abs(P[x] @ extra) > 1e-7]], 1, np.inf)
    return None, "time"


def ranks(s, on, hz, x, y):
    """number of first-order masses among the light fields for each Higgs field of hz, with its light part"""
    (A, _, _, NA), (B, _, _, NB) = (light(s, z, on, np.random.default_rng(3)) for z in (x, y))
    out = {}
    for c in hz:
        T = np.zeros((len(A), len(B)))
        for i, a in enumerate(A):
            t = s.third(a, c)
            for j, b in enumerate(B):
                T[i, j] = b in t
        q = np.linalg.svd(NA.T @ T @ NB)[1] if T.any() else np.zeros(1)
        out[c] = int((q > .005).sum())
    return out


def parts(s, z, on):
    A, _, _, N = light(s, z, on, np.random.default_rng(3))
    p = C()
    for a, x in zip(A, (N**2).sum(1), strict=True):
        p[a] += float(x)
    return p


def report(s, on, hu):
    """(up, down, lepton) for the top Higgs hu and every whole light Hd"""
    up = ranks(s, on, [hu], *UP)[hu]
    p = parts(s, HD, on)
    hd = [a for a in s.sel(HD) if p[a] > s.s.m[a] - .01]
    d, l = ranks(s, on, hd, *DN), ranks(s, on, hd, *LE)
    return up, {a: (d[a], l[a]) for a in hd}


def ups(s):
    """plane Higgses of the top with their only (Q, u) cell"""
    out = []
    for h in s.sel(HDc):
        c = cells(s, h, *UP)
        if own(s, h) and c:
            out.append((h, [q for q in c if s.U[q[0]] and s.U[q[1]]]))
    return out


def good(path, kind, i, tl, save=None, each=False):
    s, t0, tl = load(path, kind)[int(i)], time.time(), float(tl)
    neg = {k: tuple(-x for x in v) for k, v in KIND.items()}

    def give(a, zs):
        return {c for z in zs for b in s.sel(z) for c in s.third(a, b)}
    best = {}
    for hu, cu in ups(s):
        assert len(cu) == 1
        q, u = cu[0]
        ban = give(hu, [(0, 0, 1, -3)]) | give(q, [(-1, 0, -1, -1)]) | give(u, [(1, 0, 0, 4)])
        want = [sorted({c for a in s.sel(KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel(neg[k])]
        tries = []
        for h in s.sel(HD):
            if s.s.m[h] > 1:
                continue
            d, l = cell3(s, h)
            tries.append((not s.U[h], len(d) + len(l), h, d + l))
        if each:                                                        # own-copy plane Hd, one by one: the prediction of the table
            for _, _, h, dead in sorted(tries, key=lambda t: int(s.s.ph[t[2], 1])):
                if own(s, h):
                    r, msg = solve(s, want, ban | give(h, [(0, 0, -1, 3)]), dead, tl)
                    if r is not None:
                        up, tab = report(s, r[0], hu)
                        msg += f" -> {up, *tab.get(h, ('Hd not light',))}"
                    print("   string", i, "Hu", s.tag(hu), "top (Q, u) planes", [int(s.s.ph[x, 1]) for x in cu[0]], "; Hd plane", int(s.s.ph[h, 1]), "; cells with Q or u already spent or not", [(s.tag(a), s.tag(b)) for a, b in dead], ":", msg)
            continue
        for turned in (False, True):
            T, res = sorted(t[1:] for t in tries if t[0] == turned), C()
            for _, h, dead in T:
                if time.time() - t0 > 55 or ("turned" if turned else "plane") in best:
                    break
                r, msg = solve(s, want, ban | give(h, [(0, 0, -1, 3)]), dead, tl)
                res[msg] += 1
                if r is None:
                    continue
                on, v, err = r
                up, tab = report(s, on, hu)
                left = {k: (x[3].shape[1], x[1] - x[2]) for k, x in ((k, light(s, KIND[k], on, np.random.default_rng(3))) for k in KIND)}
                res["checked", up, tab.get(h)] += 1
                if up == 1 and tab.get(h) == (0, 0):
                    best["turned" if turned else "plane"] = 1
                    print("string", i, "top Higgs", s.tag(hu), "; Hd", s.tag(h), "; cells emptied", [(s.tag(a), s.tag(b)) for a, b in dead], "; fields on", len(on), "; D", f"{err:.0e}", "; cubic terms with two on", sum(len(s.third(a, b)) for a in on for b in on if a <= b),
                          "; rank left", 22 - np.linalg.matrix_rank(s.s.X[on]), "; (light, mirrors) at first order", left, "; whole light Hd by (down, lepton):", dict(sorted(C(tab.values()).items())))
                    if save:
                        json.dump({"string": int(i), "kind": kind, "class": "turned" if turned else "plane", "hu": s.s.raw[hu].tolist(), "hd": s.s.raw[h].tolist(), "hu_field": int(hu), "hd_field": int(h), "on_field": on.tolist(),
                                   "size": np.round(v, 6).tolist()}, open(f"{save}.{'t' if turned else 'p'}.json", "w"))
            print("   string", i, "Hu", s.tag(hu), "; Hd", "turned" if turned else "plane", "; candidates", len(T), "; tried", dict(res), "; seconds", round(time.time() - t0), flush=True)


def stored(js, path):
    D, L = json.load(open(js)), pickle.load(open(path, "rb"))
    for n, d in enumerate(D):
        for i, r in enumerate(L):
            if list(r[0]) != d["label"]:
                continue
            s = One(r)
            if {str(a): b for a, b in r[6].items()} != d["content"]:
                continue
            on = []
            for nm, raw, _ in d["on"]:
                x = [a for a in s.key.get(tuple(raw), []) if s.s.nm[a] == nm and not s.w[a].any()]
                on += x[:1]
            if len(on) != len(d["on"]):
                continue
            on = np.array(on)
            p = parts(s, HDc, on)
            for hu, _ in ups(s):
                if p[hu] > .99:
                    up, tab = report(s, on, hu)
                    pl = C(v for a, v in tab.items() if s.U[a])
                    print("point", n, "string", i, "top Higgs", s.tag(hu), "up", up, "; whole light Hd by (down, lepton): plane", dict(sorted(pl.items())), "turned", dict(sorted(C(v for a, v in tab.items() if not s.U[a]).items())))
            break


def lower(s, q):
    """the other weak component of the Q of the top (copy 1)"""
    r = s.s.raw[q] - 54 * np.r_[SM[2], np.zeros(14, int)]
    b = [a for a in s.sel(DN[0]) if (s.s.raw[a] == r).all() and s.s.nm[a] == s.s.nm[q]]
    assert len(b) == 1
    return b[0]


def grade(A):
    """is there a charge of three values, linear in the left charges and the class, that is 1 on every field?  then every term has 3, 6, 9... fields"""
    M, r = np.c_[A, np.ones(len(A), int)] % 3, 0
    for c in range(A.shape[1]):
        p = np.nonzero(M[r:, c])[0]
        if len(p):
            M[[r, r + p[0]]] = M[[r + p[0], r]]
            M[r] = M[r] * M[r, c] % 3
            o = np.nonzero(M[:, c])[0]
            o = o[o != r]
            M[o] = (M[o] - M[o, c][:, None] * M[r]) % 3
            r += 1
    return not M[r:, -1].any()


def orders(path, *which):
    """by charges and classes only (so a zero is a zero): number of bottom terms (Q of the top) and of tau terms with 0, 1, 2 values on, and with 3 for the bottom"""
    from build_17 import coords, lattice_basis
    for i in map(int, which):
        s = load(path, "two")[i]
        X = np.c_[coords(lattice_basis(s.s.raw), s.s.raw), s.s.sec]
        rng = np.random.default_rng(1)
        k = rng.integers(-(2**40), 2**40, 22)
        N = np.nonzero((s.w == 0).all(1))[0]
        h, sec = X[:, :22] @ k, s.s.sec
        a, b = np.triu_indices(len(N))
        two = {}
        for q, c in zip((h[N[a]] + h[N[b]]).tolist(), map(tuple, ((sec[N[a]] + sec[N[b]]) % 3).tolist()), strict=True):
            two[q, c] = two.get((q, c), 0) + 1
        one = C(zip(h[N].tolist(), map(tuple, sec[N].tolist()), strict=True))

        def count(f, h=h, sec=sec, one=one, two=two, N=N):
            q, c = -int(h[list(f)].sum()), -sec[list(f)].sum(0) % 3
            t = tuple(c.tolist())
            return np.array([q == 0 and t == (0, 0), one[q, t], two.get((q, t), 0), sum(two.get((q - int(h[n]), tuple(((c - sec[n]) % 3).tolist())), 0) for n in N) if q else 0], int)
        tops = {lower(s, c[0][0]) for _, c in ups(s)}
        res = {"bottom": np.zeros(4, int), "tau": np.zeros(4, int)}
        for hd in s.sel(HD):
            for q, d in itertools.product(tops, s.sel(DN[1])):
                res["bottom"] += count((q, d, hd))
            for l, e in itertools.product(s.sel(LE[0]), s.sel(LE[1])):
                if l != hd:
                    res["tau"][:3] += count((l, e, hd))[:3]
        print("string", i, "; every term has 3, 6, 9... fields:", grade(X), "; terms with 0, 1, 2, 3 values, all Hd: bottom", res["bottom"].tolist(), "; tau with 0, 1, 2", res["tau"][:3].tolist(), flush=True)


def ladder(path, i, tl, part, out):
    """one point for every light Hd of the string with the good table, and the orders of bottom and tau there; part = plane or turned"""
    s, k = load(path, "two")[int(i)], 0
    neg = {k: tuple(-x for x in v) for k, v in KIND.items()}

    def give(a, zs):
        return {c for z in zs for b in s.sel(z) for c in s.third(a, b)}
    for hu, cu in ups(s):
        q, u = cu[0]
        ban = give(hu, [HD]) | give(q, [neg["Q"]]) | give(u, [neg["u"]])
        want = [sorted({c for a in s.sel(KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel(neg[k])]
        for h in s.sel(HD):
            if s.s.m[h] > 1 or s.U[h] != (part == "plane"):
                continue
            d, l = cell3(s, h)
            r, msg = solve(s, want, ban | give(h, [HDc]), d + l, float(tl))
            if r is None:
                if msg == "time":
                    print("   no answer in time: Hu", s.tag(hu), "Hd", s.tag(h))
                continue
            up, tab = report(s, r[0], hu)
            k += 1
            f = f"{out}.{k}.json"
            json.dump({"string": int(i), "class": part, "hu_field": int(hu), "hd_field": int(h), "on_field": r[0].tolist(), "size": np.round(r[1], 6).tolist(), "on": [[s.s.nm[a], s.s.raw[a].tolist()] for a in r[0]], "hu": s.s.raw[hu].tolist(), "hd": s.s.raw[h].tolist(), "D": r[2]}, open(f, "w"))
            print("Hu", s.tag(hu), "; cells emptied", len(d + l), "; (up, down, lepton)", (up, *tab.get(h, ("Hd not light",))), "; file", k)
            later(path, i, f)


def both(path, i, seconds, out):
    """string i (17): a point with the good table where the bottom (Q of the top) and the tau have a term with three values, exact rule"""
    import build_17 as B
    s, t0 = load(path, "two")[int(i)], time.time()
    m, neg, cp = B.M64(s), {k: tuple(-x for x in v) for k, v in KIND.items()}, collections.defaultdict(list)
    for x, a in enumerate(m.fa.tolist()):
        cp[a].append(x)

    def give(a, zs):
        return {c for z in zs for b in s.sel(z) for c in s.third(a, b)}
    hv = np.random.default_rng(1).integers(-(2**40), 2**40, 24)
    H = s.s.raw @ hv[:22]
    ok = [(hu, *cu[0]) for hu, cu in ups(s) if all(any(any(1 for _ in s.third(a, b)) for a in s.sel(KIND[k])) for k in "Qu" for b in s.sel(neg[k]))]
    n = C()
    for (hu, q, u), h in itertools.product(ok, s.sel(HD)):
        if s.s.m[h] > 1 or not s.U[h]:
            continue
        d, l = cell3(s, h)
        ban = give(hu, [HD]) | give(q, [neg["Q"]]) | give(u, [neg["u"]]) | give(h, [HDc])
        want = [sorted({c for a in s.sel(KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel(neg[k])]
        r = solve(s, want, ban, d + l, 4)[0] if all(want) else None
        if r is None or report(s, r[0], hu)[0] != 1:
            continue
        N = np.array([a for a in np.nonzero((s.w == 0).all(1))[0] if a not in ban and not s.third(a, a)])
        T = np.array(list(itertools.combinations_with_replacement(N, 3)))
        K = H[T].sum(1)
        o = np.argsort(K)
        K, T = K[o], T[o]

        def terms(f, T=T, K=K):
            r = -H[list(f)].sum()
            T = T[np.searchsorted(K, r, "left"):np.searchsorted(K, r, "right")].tolist()
            return [tuple(sorted(set(c))) for c in T if any(m.right(t) for t in itertools.product(*(cp[x] for x in (*f, *c))))]
        bot = [(x, t) for x in s.sel(DN[1]) for t in [terms((lower(s, q), x, h))] if t]
        tau = [((a, e), t) for a in s.sel(LE[0]) for e in s.sel(LE[1]) if a != h for t in [terms((a, e, h))] if t]
        print("Hu", s.tag(hu), "Hd", s.tag(h), "field", h, "; d with a bottom term of three values", len(bot), "; (L, e) pairs with one", len(tau), "; seconds", round(time.time() - t0), flush=True)
        for (x, tb), ((a, e), tt) in itertools.product(bot, tau):
            if time.time() - t0 > float(seconds):
                n["not tried"] += 1
                continue
            r, msg = solve(s, want, ban | give(x, [neg["d"]]) | give(a, [(0, 0, 1, 3)]) | give(e, [neg["e"]]), d + l, 3, (tb, tt))
            n[msg] += 1
            if r is None:
                continue
            up, tab = report(s, r[0], hu)
            print("   found: (up, down, lepton) at first order", (up, *tab.get(h, ("Hd not light",))), "; bottom d", s.tag(x), "; tau (L, e)", s.tag(a), s.tag(e), "; fields on", len(r[0]), "; D", f"{r[2]:.0e}", "; cubic terms with two on", sum(len(s.third(a_, b_)) for a_ in r[0] for b_ in r[0] if a_ <= b_))
            p = parts(s, DN[1], r[0]), parts(s, LE[0], r[0]), parts(s, LE[1], r[0])
            print("   light parts of d, L, e:", [round(y[z], 2) for y, z in zip(p, (x, a, e), strict=True)], "; sets on", [c for c in tb if set(c) <= set(r[0].tolist())], [c for c in tt if set(c) <= set(r[0].tolist())])
            v = r[1]
            json.dump({"string": int(i), "class": "plane", "hu_field": int(hu), "hd_field": int(h), "on_field": r[0].tolist(), "size": np.round(v, 6).tolist(), "on": [[s.s.nm[c], s.s.raw[c].tolist()] for c in r[0]], "hu": s.s.raw[hu].tolist(), "hd": s.s.raw[h].tolist(), "D": r[2]}, open(out, "w"))
            later(path, i, out)
            return
    print("no point:", dict(n))


def sizes(path, js, *sets):
    """values in units of M_P at 1/alpha = 25 (g_st^2 = 2 g^2) for the fields of a point: as found, and resized on the same fields so that the six values of the two sets are as small as D = 0 allows, none below 0.05"""
    from scipy.optimize import linprog
    d, t = json.load(open(js)), [tuple(map(int, x.split(","))) for x in sets]
    s, on, c = load(path, "two")[d["string"]], d["on_field"], 2 * 4 * np.pi / 25 / (192 * np.pi**2)
    P, tr = s.s.X[on], s.s.m @ s.s.X
    x = np.array(d["size"])
    xi = -((x @ P) @ tr) / (tr @ tr)
    six = [on.index(i) for y in t for i in y]
    r = linprog(np.r_[1e-3 * np.ones(len(on)), 1], A_eq=np.c_[P.T, np.zeros(22)], b_eq=-c * tr, A_ub=np.array([[float(i == k) for i in range(len(on))] + [-1.] for k in six]), b_ub=np.zeros(len(six)), bounds=[(.05**2, None)] * len(on) + [(0, None)])
    for name, S in (("as found", np.sqrt(x * c / xi)), ("smallest", np.sqrt(r.x[:-1]) if r.status == 0 else None)):
        if S is None:
            print(name, r.message)
            continue
        print(name, ": values / M_P from", round(S.min(), 3), "to", round(S.max(), 3), ";", [([round(float(S[on.index(i)]), 3) for i in y], "mass / top with 63.2 to 109.4 per three values", [round(float(n * np.prod([S[on.index(i)] for i in y]) / 2**.5), 4) for n in (63.18, 109.43)]) for y in t])


def later(path, i, js):
    """at a point of good: least number of values for a bottom mass with the Q of the top and for any lepton mass, and the exact right-momentum rule on the first-order terms used"""
    import build_17 as B  # branch build-planefam; exact rule for right-only turns
    s, d = load(path, "two")[int(i)], json.load(open(js))
    v = type("V", (), {})()
    v.m = m = B.M64(s)
    v.lib = B.coords(B.lattice_basis(s.s.raw), m.raw)
    cp = collections.defaultdict(list)
    for x, a in enumerate(m.fa.tolist()):
        cp[a].append(x)
    on = np.array(d["on_field"])
    O = [x for a in on for x in cp[a]]
    hu, hd = d["hu_field"], d["hd_field"]
    q, u = next(c for h, c in ups(s) if h == hu)[0]
    assert any(m.right([a, b, c]) for a in cp[q] for b in cp[u] for c in cp[hu])
    lost = tot = 0
    for z in KIND.values():
        for a in s.sel(z):
            for b in s.sel(tuple(-x for x in z)):
                for c in set(s.third(a, b)) & set(on.tolist()):
                    tot += 1
                    lost += not any(m.right(t) for t in itertools.product(cp[a], cp[b], cp[c]))
    out = {}
    for name, x, y in (("bottom", None, DN[1]), ("tau", *LE)):
        A = [lower(s, q)] if x is None else [a for a, p in parts(s, x, on).items() if p > .3]
        Bs = [b for b, p in parts(s, y, on).items() if p > .3]
        n = C()
        for a, b in itertools.product(A, Bs):
            if hd in (a, b):
                continue
            k = min((B.least(v, O, (e, f, cp[hd][0]), tl=2)[0] for e in cp[a][:1] for f in cp[b][:1]), key=lambda t: t if isinstance(t, int) else 99)
            n[k] += 1
        out[name] = sorted(n.items(), key=str)[:6] if all(isinstance(k, str) for k in n) else sorted((k, c) for k, c in n.items() if isinstance(k, int))[:5]
    print("string", i, d["class"], "Hd", s.tag(hd), "; first-order mass terms of the point that the exact rule removes", lost, "of", tot, "; least number of values (order, how many pairs):", out, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "own":
        good(*a[1:5], each=True)
        sys.exit()
    {"table": table, "cells": scan_cells, "good": good, "stored": stored, "later": later, "ladder": ladder, "both": both, "sizes": sizes, "orders": orders}[a[0]](*a[1:])
