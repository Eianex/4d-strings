# ruff: noqa: E501, E741
r"""CORE-43: can a string that obeys 'nothing turned starts below zero on the left' have our hypercharge?  (report core-hyper.md, R11540 to R11559)

Strings: M50 with one or two lines of order 3, every fixed point at zero or above on the left (complete lists of core_m50.py, /tmp/core-m50/{one,two_out}.json).

  run      k_Y the couplings ask for at one loop, with and without extra matter
  bind     hidden forces of each class: largest shortest weight, and the k_Y left when every fractional charge of the string is bound
  prep     massless fermions and scalars of the 404 + 36 classes (cache /tmp/core-hyper/st.pkl)
  scan B [hid]    level 1: every Y in the span of the U(1)s (hid: also along the Cartan directions of the hidden forces) with exactly three net families and k_Y <= B
  two B [hid]     colour and weak force as diagonal copies (levels 2, 2): the same with k_Y / 2 <= B
  look F | best F   spectrum, fractional charges, mass terms, coupling window of a stored scan; look3, look2: scalars that the hidden or the diagonal readings need
  bind2 | eight     levels 2, 2 with every fractional charge bound; the k_Y = 8/3 readings
The scan is a complete search on linear conditions, not a sample: see `solve`.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_hyper.py <command>
"""
import itertools
import json
import math
import os
import pickle
import sys
import time
from collections import Counter, defaultdict

import core_m50 as M
import numpy as np
from origin22_half import factors

TOL = 1e-6
W = "/tmp/core-hyper/"
os.makedirs(W, exist_ok=True)


# ---------------------------------------------------------------- strings
def prep():
    orb, _ = M.lines()
    L = []
    for r in json.load(open("/tmp/core-m50/one.json")):
        if r["floor"] > -TOL:
            L.append(("one", [np.array([orb[r["i"]][0], orb[r["j"]][0]]) / 3]))
    L += [("two", [np.array(a) / 3 for a in r["A"]]) for r in json.load(open("/tmp/core-m50/two_out.json"))]
    out, t = [], time.time()
    for n, (f, As) in enumerate(L):
        assert min(M.floors(M.shifts_of(As)).values()) > -TOL
        st = M.spectrum(As)
        vec, fer, sca = M.split(st)
        sca0 = [(k, r, p, m) for k, b, r, p, m, o in st if b and abs(r[0]) < TOL and not o]
        assert M.anomaly(fer)[0] < TOL
        out.append(dict(kind=f, As=As, vec=vec, fer=fer, sca=sca, sca0=sca0))
        if n % 50 == 0:
            print(n, round(time.time() - t), flush=True)
    pickle.dump(out, open(W + "st.pkl", "wb"))
    print(len(out), Counter(s["kind"] for s in out))


def groups(s):
    """factors of the gauge group, simple roots ordered along the chain"""
    out = []
    for f, S in factors(np.c_[s["vec"], np.zeros((len(s["vec"]), 8))]):
        out.append((f, S[:, :16]))
    return out


# ---------------------------------------------------------------- the search
class Space:
    """Y = y0 + N z, y0 orthogonal to N (rows orthonormal): y0 is the shortest solution"""
    def __init__(self, y0, N):
        self.y0, self.N = y0, N

    def cut(self, w, d, n):
        """add w.z = d, n = w.w"""
        y0 = self.y0 + (d / n) * (w @ self.N)
        u = w / math.sqrt(n)
        k = int(np.abs(u).argmax())                                             # orthonormal basis of what is orthogonal to u
        h = u.copy()
        h[k] += np.sign(u[k])
        h /= np.linalg.norm(h)
        N = self.N - 2 * np.outer(h, h @ self.N)
        return Space(y0, np.delete(N, k, 0))

    def key(self):
        return tuple(np.round(self.y0, 4) + 0.), tuple(np.round((self.N.T @ self.N).ravel(), 3) + 0.)


def open_vector(sp, lists, bound):
    """False if hopeless, None if every net number is right whatever z is, else the smaller spaces to try: all ways to put right one vector whose net number is wrong (the vector with fewest ways)"""
    best, room = None, bound - sp.y0 @ sp.y0 + 1e-6
    for V, n, target, real in lists:
        if not len(V):
            if target:
                return False
            continue
        off, dr = V @ sp.y0, V @ sp.N.T
        nn = (dr * dr).sum(1)
        fixed = nn < 1e-9
        res, true = Counter(), {}                                               # what is missing at known values
        for y, m in target.items():
            res[round(y, 4)] += m
            true[round(y, 4)] = y
        for e, m in zip(off[fixed], n[fixed], strict=True):
            e, m = float(e), int(m)
            if real:
                if abs(e) < 1e-4:
                    continue
                if round(-e, 4) in true or (round(e, 4) not in true and e > 0):
                    e, m = -e, -m
            o = round(e, 4)
            true.setdefault(o, e)
            res[o] -= m
        F = np.flatnonzero(~fixed)
        if len(F):
            K = np.c_[np.round(dr[F], 4), np.round(off[F], 4)] + 0.
            sg = np.ones(len(F))
            if real:
                big = np.abs(K) > 5e-4
                sg = np.sign(K[np.arange(len(F)), big.argmax(1)])
                K = K * sg[:, None] + 0.
            _, first, inv = np.unique(np.round(K, 3) + 0., axis=0, return_index=True, return_inverse=True)
            net = np.bincount(inv.ravel(), weights=sg * n[F]).round().astype(int)
            keep = net != 0
            idx, net = F[first[keep]], net[keep]
            D, O = dr[idx] * sg[first[keep]][:, None], off[idx] * sg[first[keep]]
        else:
            net = np.zeros(0, int)
        if not len(net):
            if any(res.values()):
                return False
            continue
        vals = np.array([*true.values(), *([-y for y in true.values()] + [0.] if real else [])])
        k, sq = len(net), (D * D).sum(1)
        G = D @ D.T
        opp = np.sign(net)[:, None] != np.sign(net)[None]
        q = np.where(opp | (not real), sq[:, None] + sq[None] - 2 * G, sq[:, None] + sq[None] + 2 * G)
        d = np.where(opp, O[None] - O[:, None], -O[None] - O[:, None])
        ok = (opp | real) & ~np.eye(k, dtype=bool) & (d * d <= room * q) & (q > 1e-7)
        dv = vals[None] - O[:, None]
        ov = dv * dv <= room * sq[:, None]
        ways = ok.sum(1) + ov.sum(1)
        i = int(ways.argmin())
        if not ways[i]:
            return False
        if best is None or ways[i] < len(best):
            sg = np.where(opp[i], -1., 1.)[:, None]
            best = [(D[i], dv[i, j], sq[i]) for j in np.flatnonzero(ov[i])] + [(D[i] + sg[j] * D[j], d[i, j], q[i, j]) for j in np.flatnonzero(ok[i])]
    return best


def solve(sp, lists, bound, cap=400000, seen=None):
    """all Y (as affine spaces) with exactly the wanted net numbers and |Y|^2 <= bound"""
    seen = set() if seen is None else seen
    out, stack, n = [], [sp], 0
    while stack:
        s = stack.pop()
        if s.y0 @ s.y0 > bound + 1e-6:
            continue
        if s.y0 @ s.y0 > bound - 1e-6:                                          # no length left: only the point y0
            s = Space(s.y0, s.N[:0])
        k = s.key()
        if k in seen:
            continue
        seen.add(k)
        n += 1
        if n > cap:
            return out, n, False
        b = open_vector(s, lists, bound)
        if b is False:
            continue
        if b is None:
            out.append(s)
            continue
        stack += [s.cut(*x) for x in b]
    return out, n, True


def member(spaces, V, net, y, g, real, bound):
    """each space cut by 'one vector of the right sign sits at the value y', which any solution must obey (net g there)"""
    out = {}
    for z in spaces:
        w, o = V @ z.N.T, V @ z.y0
        for i in range(len(V)):
            if not real and net[i] * g < 0:
                continue
            q, d = w[i] @ w[i], (y if net[i] * g > 0 else -y) - o[i]
            if q < 1e-9:
                if abs(d) < 1e-5:
                    out[z.key()] = z
            elif z.y0 @ z.y0 + d * d / q < bound + 1e-6:
                c = z.cut(w[i], d, q)
                out[c.key()] = c
    return list(out.values())


def staged(sp, L, bound, cap=300000):
    """the same complete search, starting from the fields that cost most length: Q, e, u, d, L must all exist"""
    (Q, U, _, E), S = L[:4], [sp]
    for (V, n, t, real), y in ((Q, 1 / 6), (E, 1.), (U, -2 / 3), (U, 1 / 3)):
        S = member(S, V, n, y, t[y], real, bound)
    out, seen, n, ok = {}, set(), 0, True
    for z in S:
        sol, m, g = solve(z, L, bound, cap, seen)
        n, ok = n + m, ok and g
        out.update({x.key(): x for x in sol})
    return list(out.values()), n, ok


def start(rows, T):
    """unit: all Y orthogonal to these rows"""
    A = np.array([*rows, T]) if np.abs(T).max() > TOL else np.array(rows)
    _, sv, vt = np.linalg.svd(A)
    r = int((sv > 1e-6).sum())
    return Space(np.zeros(16), vt[r:])


def gather(items):
    """[(vector, net)] -> distinct vectors"""
    c, v = Counter(), {}
    for p, m in items:
        k = tuple(np.round(p, 4) + 0.)
        c[k] += m
        v[k] = p
    k = [x for x in c if c[x]]
    return np.array([v[x] for x in k]), np.array([c[x] for x in k])


def level1(s, three, t):
    c1, c2 = three
    P = np.array([p for _, _, p, _ in s["fer"]])
    m = np.array([m for *_, m in s["fer"]])
    lab = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    lam = np.linalg.pinv(np.array([c1, c2, t]))
    perp = P - (P @ np.array([c1, c2, t]).T) @ lam.T
    pick = lambda a: [(perp[i], int(m[i])) for i in np.flatnonzero((lab == a).all(1))]  # noqa: E731
    neg = lambda L: [(-p, -k) for p, k in L]  # noqa: E731
    Q = gather(pick((0, 1, 1)) + neg(pick((1, 0, 1))))
    net = int(Q[1].sum()) if len(Q[1]) else 0
    if abs(net) != 3:
        return net, None
    g = net
    U = gather(pick((1, 0, 0)) + neg(pick((0, 1, 0))))
    D, E = gather(pick((0, 0, 1))), gather(pick((0, 0, 0)))
    for a in ((1, 1, 0), (0, 0, 2)):
        assert all(np.abs(p).max() < TOL for p, _ in pick(a))
    assert int(U[1].sum()) == 2 * g
    return net, [(*Q, {1 / 6: g}, False), (*U, {-2 / 3: g, 1 / 3: g}, False), (*D, {-1 / 2: g}, True), (*E, {1.: g}, True)]


W3 = [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]          # rho - w(rho) of SU(3), sign


def level2(s, C1, C2, flip, t1, t2):
    """colour and weak force as diagonal copies: irreducible pieces of the diagonal groups by the vector orthogonal to all four"""
    P = np.array([p for _, _, p, _ in s["fer"]])
    m = np.array([m for *_, m in s["fer"]])
    sm = np.array([*C1, *C2, t1, t2])
    perp = P - (P @ sm.T) @ np.linalg.pinv(sm).T
    b1, b2 = (C2[1], C2[0]) if flip else (C2[0], C2[1])
    lab = np.round(np.c_[P @ (C1[0] + b1), P @ (C1[1] + b2), P @ (t1 + t2)]).astype(int)
    c, vec = Counter(), {}
    for v, a, k in zip(perp, lab, m, strict=True):
        q = tuple(np.round(v, 4) + 0.)
        c[(*map(int, a), q)] += int(k)
        vec[q] = v
    irr = defaultdict(list)
    for a, b, d, q in list(c):
        if min(a, b, d) < 0:
            continue
        n = sum(z * (c[a + x, b + y, d, q] - c[a + x, b + y, d + 2, q]) for (x, y), z in W3)
        assert n >= 0
        if n:
            irr[a, b, d].append((vec[q], n))
    lists = {}
    for (a, b, d), L in irr.items():
        x = (a, b, d) if a >= b or (a, b, d) == (0, 1, 1) else (b, a, d)
        if (a, b, d) == (1, 0, 1):
            x = (0, 1, 1)
        sg = 1 if (a, b, d) == x else -1
        lists.setdefault(x, []).extend((sg * v, sg * n) for v, n in L)
    lists = {x: gather(L) for x, L in lists.items()}
    Q = lists.get((0, 1, 1), (None, np.zeros(0)))
    net = int(Q[1].sum())
    if abs(net) != 3:
        return net, None
    goal = {(0, 1, 1): {1 / 6: net}, (1, 0, 0): {-2 / 3: net, 1 / 3: net}, (0, 0, 1): {-1 / 2: net}, (0, 0, 0): {1.: net}}
    if any(x not in lists or not len(lists[x][1]) for x in goal):
        return net, None
    rest = [(*L, {}, x[0] == x[1]) for x, L in lists.items() if x not in goal and len(L[1]) and max(np.abs(L[0]).max(), 0) > TOL]
    return net, [(*lists[x], t, x[0] == x[1]) for x, t in goal.items()] + rest


def two(bound, hid):
    S = pickle.load(open(W + "st.pkl", "rb"))
    nets, found, places, bad, t0 = Counter(), [], 0, 0, time.time()
    for n, s in enumerate(S):
        G = groups(s)
        A = [i for i, (f, _) in enumerate(G) if f == "A2"]
        B = [i for i, (f, _) in enumerate(G) if f == "A1"]
        T = sum(m * p for *_, p, m in s["fer"])
        for (i, j), (k, l), flip in itertools.product(itertools.combinations(A, 2), itertools.combinations(B, 2), (False, True)):
            net, L = level2(s, G[i][1], G[j][1], flip, G[k][1][0], G[l][1][0])
            nets[s["kind"], abs(net)] += 1
            if L is None:
                continue
            places += 1
            rows = [x for q, (_, h) in enumerate(G) if q in (i, j, k, l) or not hid for x in h]
            sol, nodes, ok = staged(start(rows, T), L, bound)
            bad += not ok
            if len(sol) or not ok:
                print("  class", n, s["kind"], "+".join(sorted(f for f, _ in G)), "colours", i, j, "flip", flip, "weak", k, l, "solutions", len(sol), "k_Y / k_2 from", round(min([float(z.y0 @ z.y0) for z in sol], default=0), 4), "nodes", nodes, "complete", ok, flush=True)
            found += [dict(n=n, colours=(i, j), weak=(k, l), flip=flip, net=net, y0=z.y0, N=z.N) for z in sol]
    print("levels 2, 2: net quark doublets:", sorted(nets.items()), "; places with net three", places, "; unfinished", bad, "; solutions", len(found), round(time.time() - t0), "s")
    pickle.dump(found, open(W + f"two_{'hid' if hid else 'u1'}.pkl", "wb"))


def scan(bound, hid):
    S = pickle.load(open(W + "st.pkl", "rb"))
    nets, t0, found, bad, nodes, places = Counter(), time.time(), [], 0, 0, 0
    for n, s in enumerate(S):
        G = groups(s)
        T = sum(m * p for *_, p, m in s["fer"])
        for (i, (f, c)), (j, (g, w)) in itertools.product(enumerate(G), repeat=2):
            if f != "A2" or g != "A1":
                continue
            net, L = level1(s, c, w[0])
            nets[s["kind"], abs(net)] += 1
            if L is None:
                continue
            places += 1
            rows = [*c, *w] + ([] if hid else [x for k, (_, h) in enumerate(G) if k not in (i, j) for x in h])
            t1 = time.time()
            sol, k, ok = staged(start(rows, T), L, bound / 2)
            nodes += k
            bad += not ok
            for z in sol:
                found.append(dict(n=n, colour=i, weak=j, net=net, y0=z.y0, N=z.N, kY=2 * float(z.y0 @ z.y0)))
            if len(sol) or not ok:
                print("  class", n, s["kind"], "+".join(sorted(f for f, _ in G)), "place", i, j, "solutions", len(sol), "k_Y from", round(min([2 * float(z.y0 @ z.y0) for z in sol], default=0), 4), "nodes", k, "complete", ok, round(time.time() - t1), "s", flush=True)
        if n % 40 == 0:
            pickle.dump(found, open(W + f"scan_{bound:.4f}_{'hid' if hid else 'u1'}.pkl", "wb"))
            print(n, round(time.time() - t0), "places", places, "nodes", nodes, "found", len(found), "unfinished", bad, flush=True)
    print("net quark doublets of each place (one or two lines, |net|):", sorted(nets.items()))
    print("places with net three:", places, "; nodes", nodes, "; unfinished", bad, "; solutions", len(found), "in classes", len({f["n"] for f in found}))
    print("k_Y (dimension left free):", sorted(Counter((round(f["kY"], 4), len(f["N"])) for f in found).items())[:40])
    pickle.dump(found, open(W + f"scan_{bound:.4f}_{'hid' if hid else 'u1'}.pkl", "wb"))


MZ, IN = 91.19, np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .118])       # inverse alpha_Y, alpha_2, alpha_3 at M_Z, two decimals are enough here
BSM = np.array([41 / 6, -19 / 6, -7.])


def at(Ms):
    return IN - BSM / (2 * math.pi) * math.log(Ms / MZ)


def run():
    """k_Y / k_2 = alpha_Y^-1 / alpha_2^-1 at the string scale, one loop, tree-level matching"""
    print("known particles only: k_Y / k_2 and alpha_2^-1 / alpha_3^-1 at the string scale")
    for Ms in (1e16, 1e17, 3e17, 1e18):
        a = at(Ms)
        print(f"  {Ms:.0e} GeV: {a[0] / a[1]:.3f}  {a[1] / a[2]:.3f}")
    print("extra fermions of mass 1 TeV to M_s = 3e17, one vector-like pair, effect on (alpha_Y, alpha_2, alpha_3)^-1 at 1 TeV:")
    for nm, y, d2, d3 in (("doublet, Y = 0", 0, 2, 1), ("doublet, Y = 1/2", .5, 2, 1), ("singlet, Y = 1/2", .5, 1, 1), ("triplet of colour, Y = 1/3", 1 / 3, 1, 3), ("triplet of colour, Y = 1/6", 1 / 6, 1, 3)):
        print("  ", nm, np.round(4 / 3 * np.array([y * y * d2 * d3, d3 / 2 * (d2 == 2), d2 / 2 * (d3 == 3)]) / (2 * math.pi) * math.log(3e17 / 1e3), 2))


def window(pairs, low=1e3):
    """[(Y, weak dimension, colour dimension, pairs)]: k_Y range that some choice of masses between `low` and the string scale gives, with alpha_2 = alpha_3 there, 5e16 to 1e18 GeV, alpha^-1 >= 5"""
    from scipy.optimize import linprog
    best = []
    for Ms in (5e16, 9.5e16, 2e17, 5e17, 1e18):
        a, ln = at(Ms), math.log(Ms / low) / (2 * math.pi)
        D = np.array([[4 / 3 * y * y * d2 * d3 * n, 4 / 3 * d3 / 2 * (d2 == 2) * n, 4 / 3 * d2 / 2 * (d3 == 3) * n] for y, d2, d3, n in pairs]) * ln
        ok = []
        for k in np.arange(.05, 8.01, .05):
            r = linprog(np.zeros(len(D)), A_ub=[D[:, 1]], b_ub=[a[1] - 5], A_eq=[D[:, 1] - D[:, 2], D[:, 0] - k * D[:, 1]], b_eq=[a[1] - a[2], a[0] - k * a[1]], bounds=(0, 1))
            if r.status == 0:
                ok.append(round(float(k), 2))
        best.append((f"{Ms:.0e}", (min(ok), max(ok)) if ok else None))
    return best


def shortest(f):
    """length squared of the longest of the shortest weights of the classes of a simple factor"""
    r = int(f[1:])
    return {"A": (r + 1) // 2 * (r + 1 - (r + 1) // 2) / (r + 1), "D": max(1, r / 4), "E": {6: 4 / 3, 7: 3 / 2, 8: 0}.get(r)}[f[0]]


def bind():
    """every fractional charge of the whole string (massive states too) bound by the hidden forces: W + w kept by V and the lines, w a hidden weight, |W + w|^2 = 4, k_Y = 17/3 - 2 w^2"""
    S = pickle.load(open(W + "st.pkl", "rb"))
    most, hits, fam, places = Counter(), Counter(), Counter(), 0
    U0 = M.w_pool()
    for n, s in enumerate(S):
        G = groups(s)
        names = [f for f, _ in G]
        U = U0
        for a in s["As"]:
            U = U[M.whole(U @ np.ravel(a))]
        for (i, (f, c)), (j, (g, w)) in itertools.product(enumerate(G), repeat=2):
            if f != "A2" or g != "A1":
                continue
            places += 1
            top = sum(shortest(x) for k, x in enumerate(names) if k not in (i, j))
            most[s["kind"], round(top, 3)] += 1
            H = np.array([x for k, (_, h) in enumerate(G) if k not in (i, j) for x in h])
            sm = np.array([*c, *w])
            z = U[(np.abs(U @ sm.T - [1, 0, 1]) < TOL).all(1)]
            if not len(z) or not len(H):
                continue
            om = z @ np.linalg.pinv(H) @ H
            y = z - om - np.array([1, 0, 1]) @ np.linalg.pinv(sm).T
            for a, b in zip(om, y, strict=True):
                k = round(2 * b @ b, 4)
                hits[s["kind"], round(a @ a, 4), k] += 1
                if k < 5.6:
                    r = M.families(s["fer"], c[0], c[1], w[0], b)[0]
                    fam[s["kind"], k, r] += 1
                    if r:
                        print("class", n, names, "place", i, j, "w^2", round(a @ a, 3), "k_Y", k, "families", r)
    print("places", places, "; largest shortest hidden weight, places:", sorted(most.items()))
    print("(kind, w^2, k_Y): vectors", sorted(hits.items()))
    print("(kind, k_Y, complete families): vectors", sorted(fam.items()))


def fraction(a, y6):
    """part of the electric charge that no bound state of colour singlets can hide: 0 for ordinary matter"""
    return round((y6 / 6 + (2 * a[0] + a[1]) / 3 + a[2] / 2) % 1, 3) % 1


def reading(s, G, i, j, y):
    """spectrum of one reading: families, fractional charges by hidden representation, Higgs doublets, first-order mass terms"""
    fr = (*G[i][1], G[j][1][0], y)
    n, sign, _ = M.families(s["fer"], *fr)
    H = [(k, f, h) for k, (f, h) in enumerate(G) if k not in (i, j)]
    out = dict(n=n)
    for name, st in (("fermions", s["fer"]), ("scalars", s["sca"])):
        P = np.array([p for _, _, p, _ in st])
        m = np.array([m for *_, m in st])
        lab = np.round(P @ np.array(fr[:3]).T).astype(int)
        hl = [np.round(P @ h.T).astype(int) for _, _, h in H]
        hi = (lab >= 0).all(1)
        for h in hl:
            hi &= (h >= 0).all(1)
        c = Counter()
        for x in np.flatnonzero(hi):
            y6 = round(float(6 * P[x] @ y), 3) + 0.
            a = tuple(map(int, lab[x]))
            hid = tuple(f"{f}{''.join(map(str, h[x]))}" for (_, f, _), h in zip(H, hl, strict=True) if h[x].any())
            c[(*a, y6), hid] += int(m[x])
        out[name] = c
    F = out["fermions"]
    dim3 = lambda a: (a[0] + 1) * (a[1] + 1) * (a[0] + a[1] + 2) // 2 * (a[2] + 1)  # noqa: E731
    free = lambda C, w: sum(m * dim3(a) for (a, h), m in C.items() if (fraction(a, a[3]) != 0) and (bool(h) == w))  # noqa: E731
    out["fractional fermions free / hidden"] = free(F, False), free(F, True)
    out["fractional scalars free / hidden"] = free(out["scalars"], False), free(out["scalars"], True)
    out["fractions"] = sorted({fraction(a, a[3]) for C in (F, out["scalars"]) for a, _ in C})
    out["mirror Q"] = sum(m for (a, _), m in F.items() if sign * a[3] == -1 and a[:3] == ((1, 0, 1) if sign == 1 else (0, 1, 1)))
    out["H"] = sum(m for (a, _), m in out["scalars"].items() if a[:3] == (0, 0, 1) and abs(a[3]) == 3) // 2
    out["chiral hidden"] = sum(abs(m - F[(M.CJ(a[:3] + (a[3],))[:3] + (-a[3] + 0.,), conj(h))]) for (a, h), m in F.items() if h) // 2
    T = [((0, 1, 1, 1), (1, 0, 0, -4)), ((0, 1, 1, 1), (1, 0, 0, 2)), ((0, 0, 1, -3), (0, 0, 0, 6))]
    out["mass terms"] = [M.couplings(s["fer"], s["sca0"], fr, sign, *x) for x in T]
    out["sectors of Q"] = dict(Counter(k for k, *_ in M.pick(s["fer"], *fr, (0, 1, 1, 1), sign)))
    return out


def frame2(G, r):
    (i, j), (k, l) = r["colours"], r["weak"]
    c, d = G[i][1], G[j][1]
    b = d[::-1] if r["flip"] else d
    return c, d, b, G[k][1][0], G[l][1][0]


def look2():
    """levels 2, 2: fractional charges, scalars that join the two copies, first-order terms"""
    S, R = pickle.load(open(W + "st.pkl", "rb")), pickle.load(open(W + "two_u1.pkl", "rb"))
    seen, show = Counter(), {}
    for r in R:
        s = S[r["n"]]
        G = groups(s)
        c, d, b, t, u = frame2(G, r)
        y = r["y0"]
        fr = c[0] + b[0], c[1] + b[1], t + u, y
        used = [*c, *d, t, u]
        out, fracs = [], set()
        for st in (s["fer"], s["sca"]):
            P = np.array([p for _, _, p, _ in st])
            m = np.array([m for *_, m in st])
            f = np.round((P @ y + (2 * (P @ fr[0]) + P @ fr[1]) / 3 + P @ fr[2] / 2) % 1, 3) % 1
            hid = np.zeros(len(P), bool)
            for q, (_, h) in enumerate(G):
                if q not in (*r["colours"], *r["weak"]):
                    hid |= (np.abs(P @ h.T) > .5).any(1)
            fracs |= set(f)
            out.append((int(m[(f != 0) & ~hid].sum()), int(m[(f != 0) & hid].sum())))
        P = np.array([p for _, _, p, _ in s["sca"]])
        zero = np.abs(P @ y) < TOL
        lab = np.round(P @ np.array(used).T).astype(int)
        cc = (lab[:, :2] != 0).any(1) & (lab[:, 2:4] != 0).any(1) & (lab[:, 4:] == 0).all(1) & (np.abs(P @ fr[0]) + np.abs(P @ fr[1]) < TOL) & zero
        ww = (lab[:, :4] == 0).all(1) & (lab[:, 4] != 0) & (lab[:, 5] != 0) & (np.abs(P @ fr[2]) < TOL) & zero
        terms = tuple(sum(M.couplings(s["fer"], s["sca0"], fr, 1 if r["net"] > 0 else -1, *x).values()) for x in (((0, 1, 1, 1), (1, 0, 0, -4)), ((0, 1, 1, 1), (1, 0, 0, 2)), ((0, 0, 1, -3), (0, 0, 0, 6))))
        k = ("+".join(sorted(f for f, _ in G)), "k_Y/k_2", round(float(y @ y), 4), "free directions", len(r["N"]), "fractions", str([float(x) for x in sorted(fracs)]) if len(fracs) < 5 else f"{len(fracs)} values", "fractional fermions (free, hidden)", out[0], "scalars", out[1], "join colour", bool(cc.any()), "join weak", bool(ww.any()), "terms", tuple(bool(x) for x in terms))
        seen[k] += 1
        show.setdefault(k, set()).add(r["n"])
    for k, m in sorted(seen.items(), key=lambda x: (len(x[0][7]), x[0][2], str(x[0]))):
        print(m, "readings, classes", sorted(show[k]), *k)


def bind2():
    """levels 2, 2, every charge of the whole string (massive states too) whole or bound: |W + w|^2 = 4, k_Y / k_2 = 5/3 - w^2.  Then the spectrum of the first class with w^2 = 1/2"""
    S, U0, hits, fam, shown = pickle.load(open(W + "st.pkl", "rb")), M.w_pool(), Counter(), defaultdict(set), False
    for n, s in enumerate(S):
        G = groups(s)
        A, B = [i for i, (f, _) in enumerate(G) if f == "A2"], [i for i, (f, _) in enumerate(G) if f == "A1"]
        U = U0
        for a in s["As"]:
            U = U[M.whole(U @ np.ravel(a))]
        for (i, j), (k, l), flip in itertools.product(itertools.combinations(A, 2), itertools.combinations(B, 2), (False, True)):
            r = dict(colours=(i, j), weak=(k, l), flip=flip)
            c, d, b, t, u = frame2(G, r)
            sm = np.array([*c, *b, t, u])
            z = U[(np.abs(U @ sm.T - [1, 0, 1, 0, 1, 1]) < TOL).all(1)]
            if not len(z):
                continue
            H = np.array([x for q, (_, h) in enumerate(G) if q not in (i, j, k, l) for x in h]).reshape(-1, 16)
            om = z @ np.linalg.pinv(H) @ H if len(H) else 0 * z
            y = z - om - np.array([1, 0, 1, 0, 1, 1]) @ np.linalg.pinv(sm).T
            net, L = level2(s, c, d, flip, t, u)
            for a, v in zip(om, y, strict=True):
                key = s["kind"], round(float(a @ a), 3), round(float(v @ v), 4)
                hits[key] += 1
                good = L is not None and any(open_vector(Space(e * v, np.zeros((0, 16))), L, 9.) is None for e in (1, -1))
                if good:
                    fam[key].add(n)
                if good and abs(a @ a - .5) < TOL and not shown:
                    shown = True
                    print("class", n, [f for f, _ in G], r, "3 x lines", [np.round(3 * x, 2).tolist() for x in s["As"]], "6Y", np.round(6 * v, 3).tolist())
                    P = np.array([p for *_, p, _ in s["fer"]])
                    m = np.array([m for *_, m in s["fer"]])
                    lab = np.round(P @ np.array([*c, *b, t, u]).T).astype(int)
                    hl = np.round(P @ H.T).astype(int)
                    tab = Counter()
                    for q in np.flatnonzero((lab >= 0).all(1) & (hl >= 0).all(1)):
                        f = (P[q] @ v + (2 * (lab[q, 0] + lab[q, 2]) + lab[q, 1] + lab[q, 3]) / 3 + lab[q, 4:].sum() / 2) % 1
                        tab["".join(map(str, lab[q])), str(hl[q]), round(float(P[q] @ v), 3) + 0., "half" if abs(f - .5) < .01 else ""] += int(m[q])
                    for q, x in sorted(tab.items(), key=str):
                        print("    ", x, "x colours, weak", q[0], "hidden", q[1], "Y", *q[2:])
    print("levels 2, 2 (kind, w^2, k_Y / k_2): vectors", sorted(hits.items()))
    print("with three complete families: classes", sorted((k, sorted(v)) for k, v in fam.items()))


def look3():
    """readings with part of Y inside a hidden force: is there a massless scalar without colour, weak force or Y that touches every hidden force Y uses (needed to break them down to Y)?"""
    S, R, out, least = pickle.load(open(W + "st.pkl", "rb")), pickle.load(open(W + "scan_1.6667_hid.pkl", "rb")), Counter(), {}
    for r in R:
        s = S[r["n"]]
        G, y = groups(s), r["y0"]
        P = np.array([p for _, _, p, _ in s["sca"]])
        ok = (np.abs(P @ np.array([*G[r["colour"]][1], *G[r["weak"]][1], y]).T) < 1e-4).all(1)
        use = [h for k, (_, h) in enumerate(G) if k not in (r["colour"], r["weak"]) and (np.abs(h @ y) > 1e-4).any()]
        good = all((np.abs(P[ok] @ h.T) > .5).any() for h in use)
        Q = np.array([p for _, _, p, _ in s["fer"]])
        lab = np.array([Q @ G[r["colour"]][1][0], Q @ G[r["colour"]][1][1], Q @ G[r["weak"]][1][0]])
        half = len(set(np.round((Q @ y + (2 * lab[0] + lab[1]) / 3 + lab[2] / 2) % 1, 3) % 1))
        k = s["kind"], "hidden forces used", len(use), "scalar there", good
        out[k] += 1
        z = round(2 * float(y @ y), 4), half, r["n"]
        least[k] = min(least.get(k, z), z)
    for k, m in sorted(out.items()):
        print(m, "readings", *k, "; smallest (k_Y, kinds of fractional part, class)", least[k])


def conj(h):
    """conjugate hidden labels (only A factors change)"""
    out = []
    for x in h:
        f, d = x[:2], x[2:]
        out.append(f + d[::-1] if f[0] == "A" else x)
    return tuple(out)


def look(name):
    S, R, seen = pickle.load(open(W + "st.pkl", "rb")), pickle.load(open(W + name, "rb")), Counter()
    show = {}
    for r in R:
        s = S[r["n"]]
        G = groups(s)
        o = reading(s, G, r["colour"], r["weak"], r["y0"])
        assert o["n"] == 3
        up = sum(o["mass terms"][0].values()), sum(o["mass terms"][1].values()), sum(o["mass terms"][2].values())
        k = ("+".join(sorted(f for f, _ in G)), o["fractional fermions free / hidden"], o["fractional scalars free / hidden"], str(o["fractions"]), "mirror Q", o["mirror Q"], "H", o["H"], "up, down, electron terms", up, "Q from", str(o["sectors of Q"]), "chiral hidden", o["chiral hidden"])
        seen[k] += 1
        show.setdefault(k, set()).add(r["n"])
    for k, m in sorted(seen.items(), key=str):
        print(m, "readings, classes", sorted(show[k]), *k)


def extras(o):
    """what a reading has besides three families: [(Y, weak, colour, pairs)], fermions first, then scalars"""
    DH = {"A11": 2, "A201": 3, "A210": 3, "A3100": 4, "A3001": 4, "A3010": 6}
    fam = {(1 / 6, 2, 3): 3, (2 / 3, 1, 3): 3, (1 / 3, 1, 3): 3, (1 / 2, 2, 1): 3, (1., 1, 1): 3}
    cnt = Counter()
    for (a, h), m in o["fermions"].items():
        dh = math.prod(DH[x] for x in h)
        cnt[round(abs(a[3]) / 6, 4), a[2] + 1, 3 if a[0] + a[1] else 1] += m * dh
    ex = []
    for (y, d2, d3), m in cnt.items():
        m -= next((v for (a, b, c), v in fam.items() if abs(a - y) < 1e-3 and (b, c) == (d2, d3)), 0)
        if m and (y or d2 > 1):
            ex.append((y, d2, d3, m / 2))
    sc = Counter()                                                          # a complex scalar counts as a quarter of a pair of fermions
    for (a, h), m in o["scalars"].items():
        if a[0] or a[2] or a[3] > 0:
            sc[round(abs(a[3]) / 6, 4), a[2] + 1, 3 if a[0] + a[1] else 1] += m * math.prod(DH[x] for x in h) / (8 if a[2] else 4)
    ex += [(*x, m) for x, m in sc.items()]
    return ex


def eight():
    """the readings with three families, every fractional charge of the string bound, and the shortest hypercharge: k_Y = 8/3, w^2 = 3/2"""
    S, U0, seen = pickle.load(open(W + "st.pkl", "rb")), M.w_pool(), set()
    for n, s in enumerate(S):
        if s["kind"] != "one":
            continue
        G, U = groups(s), U0[M.whole(U0 @ np.ravel(s["As"][0]))]
        for (i, (f, c)), (j, (g, w)) in itertools.product(enumerate(G), repeat=2):
            if f != "A2" or g != "A1":
                continue
            H, sm = np.array([x for k, (_, h) in enumerate(G) if k not in (i, j) for x in h]), np.array([*c, *w])
            z = U[(np.abs(U @ sm.T - [1, 0, 1]) < TOL).all(1)]
            for y in z - z @ np.linalg.pinv(H) @ H - np.array([1, 0, 1]) @ np.linalg.pinv(sm).T:
                if abs(2 * y @ y - 8 / 3) > 1e-4 or M.families(s["fer"], c[0], c[1], w[0], y)[0] != 3:
                    continue
                o = reading(s, G, i, j, y)
                k = str(sorted(o["fermions"].items(), key=str)), str(sorted(o["scalars"].items(), key=str))
                if (n, k) in seen:
                    continue
                seen.add((n, k))
                print("class", n, [x for x, _ in G], "colour, weak", i, j, "3 x line", np.round(3 * s["As"][0], 2).tolist(), "6Y", np.round(6 * y, 3).tolist())
                for nm in ("fermions", "scalars"):
                    print("  ", nm, "; ".join(f"{m} x ({a[0]}{a[1]}|{a[2]})_{a[3] / 6:.3g}{'*' if fraction(a, a[3]) else ''} {' '.join(h)}".strip() for (a, h), m in sorted(o[nm].items(), key=str)))
                print("   fractional fermions (free, hidden)", o["fractional fermions free / hidden"], "scalars", o["fractional scalars free / hidden"], "Higgs doublets", o["H"], "up, down, electron terms", o["mass terms"], "Q from", o["sectors of Q"], "tachyon norm", M.tachyon_norm(s["As"]))
                print("   fractional fermions that first-order terms can make heavy at most, of, neutral scalars, scalars used:", heavy(s, (*c, w[0]), y))
                print("   k_Y / k_2 the couplings allow, masses free from 1 TeV up:", window(extras(o)), "; from 10^10 GeV up:", window(extras(o), 1e10))


def best(name):
    """readings whose only fractional charge is 1/2: table, masses of the fractional fermions, coupling window (one example of each kind)"""
    S, R, seen = pickle.load(open(W + "st.pkl", "rb")), pickle.load(open(W + name, "rb")), set()
    for r in R:
        s = S[r["n"]]
        G = groups(s)
        i, j = r["colour"], r["weak"]
        o = reading(s, G, i, j, r["y0"])
        k = str(sorted(o["fermions"].items(), key=str)), str(sorted(o["scalars"].items(), key=str)), str(o["mass terms"])
        if o["fractions"] != [0., .5] or k in seen:
            continue
        seen.add(k)
        print("class", r["n"], s["kind"], [g[0] for g in G], "colour, weak", i, j, "3 x lines", [np.round(3 * a, 2).tolist() for a in s["As"]], "6Y", np.round(6 * r["y0"], 3).tolist(), "T.Y", round(float(sum(m * p for *_, p, m in s["fer"]) @ r["y0"]), 6), "tachyon norm", min(x for x in M.tachyon_norm(s["As"]).values() if x))
        for nm in ("fermions", "scalars"):
            print("  ", nm, "; ".join(f"{m} x ({a[0]}{a[1]}|{a[2]})_{a[3] / 6:.3g}{'*' if fraction(a, a[3]) else ''} {' '.join(h)}".strip() for (a, h), m in sorted(o[nm].items(), key=str)))
        print("   up, down, electron terms by sectors", o["mass terms"], "Q from", o["sectors of Q"])
        print("   fractional fermions (all weights) that first-order terms can make heavy at most, of, neutral scalars, scalars used:", heavy(s, (*G[i][1], G[j][1][0]), r["y0"]))
        ex = extras(o)
        print("   extra fermions and scalars (Y, weak, colour, pairs)", ex)
        print("   k_Y / k_2 the couplings allow, masses free from 1 TeV up:", window(ex), "; from 10^10 GeV up:", window(ex, 1e10))


def heavy(s, fr, y):
    """largest number of fermions with fractional charge that first-order terms f f S can make heavy, S a scalar without colour, weak force or hypercharge (any subset of them switched on); second number: how many there are.
    Charges, right-hand momenta and sectors must add up to zero; a coefficient drawn once per term only decides the generic rank."""
    c1, c2, t = fr[:3]
    sc = {}
    for k, r, p, _ in s["sca0"]:
        if max(abs(p @ c1), abs(p @ c2), abs(p @ t), abs(p @ y)) < TOL:
            sc[k, M.key(p), M.key(r[1:])] = np.round(p, 6)
    fe = [(k, r, p, m) for k, r, p, m in s["fer"] if fraction(tuple(np.round([p @ c1, p @ c2, p @ t]).astype(int)), 6 * float(p @ y)) % 1]
    used = set()
    A = np.zeros((len(fe), len(fe)))
    rng = np.random.default_rng(3)
    P = np.array([p for _, _, p, _ in fe])
    R = np.array([r for _, r, _, _ in fe])
    K = np.array([k for k, *_ in fe])
    for (k, _, rk), p in sc.items():
        for i in range(len(fe)):
            j = np.flatnonzero(((K + K[i] + k) % 6 == 0) & (np.abs(P + P[i] + p).max(1) < 1e-4) & (np.abs(6 * (R[:, 1:] + R[i, 1:]) + np.array(rk)).max(1) < 1e-2))
            for x in j:
                A[i, x] = A[x, i] = rng.normal()
                used.add((k, tuple(np.round(6 * p).astype(int))))
    at_ = np.repeat(np.arange(len(fe)), [m for *_, m in fe])                    # copies written out: one coefficient for each pair of copies, so the rank is an upper bound
    Z = np.triu(rng.normal(size=(len(at_), len(at_))))
    Z = (A[np.ix_(at_, at_)] != 0) * (Z + Z.T)
    return int(np.linalg.matrix_rank(Z)), len(at_), len(sc), len(used)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "prep":
        prep()
    elif a[1] == "run":
        run()
    elif a[1] == "bind":
        bind()
    elif a[1] == "best":
        best(a[2])
    elif a[1] == "look":
        look(a[2])
    elif a[1] == "two":
        two(eval(a[2]), "hid" in a)
    elif a[1] == "look2":
        look2()
    elif a[1] == "eight":
        eight()
    elif a[1] == "look3":
        look3()
    elif a[1] == "bind2":
        bind2()
    elif a[1] == "scan":
        scan(eval(a[2]), "hid" in a)
