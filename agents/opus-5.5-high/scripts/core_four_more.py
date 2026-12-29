# ruff: noqa: E501, E741
"""CORE-29, second part (report core-four.md): what one more ingredient gives, on equal footing.

  level2 NAME OUT     every string of one line of core_four.CASES read with colour and/or weak force at level 2
                      (diagonal of two orthogonal copies), W^2 = 4: k_Y = 14/3, 13/3 ... see 'kY'
  shift NAME M I OUT [STOP]   string number I of that line plus one left-only shift h of order M (it replaces the left lattice by a
                      neighbour): every h up to the Weyl group left by the turn element, every discrete phase;
                      with STOP the scan ends at the first three families with colour and weak in different simple forces
  open FILE [NUM]     last row (or row NUM) of a file of 'shift', or 'open ../data/core_four.json D411-4_2_22': which left lattice h makes, all readings with three families,
                      charges of all massless states, and whether neutral fields with D = 0 leave only SU(3) x SU(2) x U(1)_Y
                      times a hidden rest (abelian directions only; F = 0 is not studied)
  modular             the right-hand tables of core_four are covariant under the modular group (S), setting by setting
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import core_four as cf  # noqa: E402
import core_short as cs  # noqa: E402
from core_check import E8V, S8, components  # noqa: E402


def readn(P, m, W, cols, weaks):
    """same test as core_four.read for diagonal colour (list of (a, b)) and weak (list of c)"""
    A, B, C = sum(a for a, _ in cols), sum(b for _, b in cols), sum(weaks)
    w = sum((2 * a + b) / 3 for a, b in cols) + sum(weaks) / 2
    lab = np.round(np.stack([P @ A, P @ B, P @ C], 1)).astype(int)
    dom = (lab >= 0).all(1)
    P, m, lab = P[dom], m[dom], lab[dom]
    Y = np.round(6 * (P @ W.T - (P @ w)[:, None])).astype(int)
    kinds = list(map(tuple, lab))
    full = {((0, 1, 1), 1): 1, ((1, 0, 0), 2): 1, ((1, 0, 0), -4): 1, ((0, 0, 1), -3): 1, ((0, 0, 0), 6): 1,
            ((1, 0, 1), -1): -1, ((0, 1, 0), -2): -1, ((0, 1, 0), 4): -1, ((0, 0, 1), 3): -1, ((0, 0, 0), -6): -1}
    idx = {k: [i for i, t in enumerate(kinds) if t == k] for k in set(kinds)}

    def count(kind, y):
        s = idx.get(kind)
        return ((Y[s] == y) * m[s][:, None]).sum(0) if s else np.zeros(len(W), int)

    res = count((0, 1, 1), 1)
    good = np.ones(len(W), bool)
    for (kind, y), s in full.items():
        good &= count(kind, y) == s * res
    for kind, s in idx.items():
        if not good.any():
            break
        for y in np.unique(Y[s][:, good]):
            if (kind, int(y)) not in full:
                good &= count(kind, y) == 0
    return res, good


def comps_of(roots):
    return cs.factors(roots) if len(roots) else []


def a2_of(f):
    a = f[0]
    return a, next(x for x in f if abs(a @ x + 1) < 1e-6)


def perp(roots, *v):
    ok = np.ones(len(roots), bool)
    for x in v:
        ok &= abs(roots @ x) < 1e-6
    return roots[ok]


def embeddings(roots, k3, k2):
    """(colour copies, weak copies) one per orbit of simple pieces, both relative orientations of colour"""
    out = []
    cols = []
    fs = [f for f in comps_of(roots) if len(f) > 1]
    for f in fs:
        x = a2_of(f)
        if k3 == 1:
            cols.append([x])
        else:
            for g in comps_of(perp(roots, *x)):
                if len(g) > 1:
                    y = a2_of(g)
                    cols += [[x, y], [x, y[::-1]]]
    for c in cols:
        rest = perp(roots, *[v for x in c for v in x])
        for f in comps_of(rest):
            if k2 == 1:
                out.append((c, [f[0]]))
            else:
                for g in comps_of(perp(rest, f[0])):
                    if tuple(np.round(f[0], 6)) <= tuple(np.round(g[0], 6)) or len(f) > 1 or len(g) > 1:
                        out.append((c, [f[0], g[0]]))
    return out


def level2(name, path):
    case, rows, t0 = cf.Case(name), [], time.time()
    st = list(case.strings())
    for i, s in enumerate(st):
        roots, chir = case.spectrum(*s)
        net = {p: a - b for p, (a, b) in chir.items() if a != b}
        row = {"s": s[:2], "forces": " x ".join(components(roots)) if len(roots) else "", "net": len(net) // 2, "levels": {}}
        if net:
            P, m = np.array(list(net)), np.array(list(net.values()))
            L4 = case.pure4(*s)
            for k3, k2 in ((1, 2), (2, 1), (2, 2)):
                hits = Counter()
                for cols, weaks in embeddings(roots, k3, k2):
                    ok = np.ones(len(L4), bool)
                    for a, b in cols:
                        ok &= (abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6)
                    for c in weaks:
                        ok &= abs(L4 @ c - 1) < 1e-6
                    if ok.any():
                        r, g = readn(P, m, L4[ok], cols, weaks)
                        hits.update(abs(int(x)) for x in r[g])
                row["levels"][f"{k3},{k2}"] = {str(k): v for k, v in sorted(hits.items())}
        rows.append(row)
        if i % 10 == 9 or i == len(st) - 1:
            json.dump(rows, open(path, "w"))
            print(name, i, len(st), f"{time.time() - t0:.0f}s", row["levels"], flush=True)
    tot = defaultdict(Counter)
    for r in rows:
        for k, v in r["levels"].items():
            tot[k].update(v.keys())
    print(name, "strings per number of families", {k: dict(sorted(v.items(), key=lambda t: int(t[0]))) for k, v in tot.items()})


# ---------- one more left shift ----------
def orbits(S, V, m):
    """h in L/m modulo L, up to the reflections that commute with V; L spanned by S"""
    r = cs.closed(S) if len(S) != 8 else cs.ROOTS
    r = r[abs(r @ V - np.round(r @ V)) < 1e-6]
    inv = np.linalg.pinv(S)
    co = np.round(r @ inv).astype(int)
    gram = np.round(S @ r.T).astype(int)  # x.S_i . root
    seen, reps = set(), []
    for x in itertools.product(range(m), repeat=len(S)):
        if x in seen:
            continue
        reps.append(np.array(x) @ S / m)
        st = [x]
        seen.add(x)
        while st:
            z = np.array(st.pop())
            new = (z[None] - (z @ gram)[:, None] * co) % m
            for y in map(tuple, new.tolist()):
                if y not in seen:
                    seen.add(y)
                    st.append(y)
    return reps


class Two:
    def __init__(self, case, V, h, m, t):
        self.c, self.V, self.h, self.m, self.t = case, V, h, m, t
        self.G2 = sum(x @ x for x in V) - case.u @ case.u - case.v @ case.v
        self.H2 = sum(x @ x for x in h)
        self.GH = sum(x @ y for x, y in zip(V, h, strict=True))

    def ok(self):
        w = lambda x: abs(x - round(x)) < 1e-6  # noqa: E731
        return w(self.m * self.H2 / 2) and w(self.c.n * self.GH)

    def shells(self, k, l, top, cache):
        out = []
        for i in (0, 1):
            key = (i, k, l, top, tuple(np.round(self.V[i], 6)), tuple(np.round(self.h[i], 6)))
            if key not in cache:
                s = k * self.V[i] + l * self.h[i]
                y = cs.shell(E8V, s)[0] if top == 2 else cf.big8(s)
                cache[key] = (y, (y**2).sum(1), y @ self.V[i], y @ self.h[i])
            out.append(cache[key])
        z, n, cl = self.c.D.near(k * self.V[2] + l * self.h[2], float(top))
        return out, (z, n, cl, z @ self.V[2], z @ self.h[2])

    def vectors(self, k, l, norm, want, cache):
        """left momenta of this norm that survive h, with class in want; yields (vectors, class, phase of g without the right part)"""
        (A, B), Z = self.shells(k, l, norm, cache)
        pg, ph = -k * self.G2 / 2 + l * self.t / self.m, -l * self.H2 / 2 - k * self.GH - k * self.t / self.m
        nb = np.round(B[1], 4)
        lev = {x: np.where(nb == x)[0] for x in np.unique(nb)}
        for j in range(len(Z[1])):
            if Z[2][j] not in want:
                continue
            for x, js in lev.items():
                ii = np.where(abs(A[1] + x + Z[1][j] - norm) < 3e-4)[0]
                if not len(ii):
                    continue
                f = A[3][ii][:, None] + B[3][js][None] + Z[4][j] + ph
                a, b = np.where(abs(f - np.round(f)) < 1e-6)
                if len(a):
                    a, b = ii[a], js[b]
                    yield np.hstack([A[0][a], B[0][b], np.repeat(Z[0][j][None], len(a), 0)]), Z[2][j], A[2][a] + B[2][b] + Z[3][j] + pg

    def spectrum(self, cache, full=False):
        M = 24 * self.c.n
        roots, chir, self.at = [], {}, defaultdict(Counter)
        for k in range(self.c.n):
            need = defaultdict(dict)
            for (c, q), ab in self.c.tab[k].items():
                need[c][q] = ab
            e = self.c.empty.get(k)
            want = set(need) | ({e} if e is not None else set())
            for l in range(self.m):
                for p, c, f in self.vectors(k, l, 2, want, cache):
                    q = np.round(M * f).astype(int) % M
                    if c == e:
                        roots.append(p[q == 0])
                    for qq, ab in need[c].items() if c in need else ():
                        if ab[0] == ab[1] and not full:
                            continue
                        for x in np.round(p[q == qq], 7) + 0.0:
                            x = tuple(x)
                            self.at[x][k] += int(ab[0] - ab[1])
                            chir[x] = chir.get(x, 0) + (np.array(ab) if full else ab[0] - ab[1])
        return np.vstack(roots), {p: x for p, x in chir.items() if np.any(x)}

    def pure4(self, cache):
        out = []
        for k, cl in self.c.empty.items():
            for l in range(self.m):
                for p, _, f in self.vectors(k, l, 4, {cl}, cache):
                    out.append(p[abs(f - np.round(f)) < 1e-6])
        return np.vstack(out)


def shift(name, m, i, path, stop=""):
    case, m, t0 = cf.Case(name), int(m), time.time()
    s1, s2, V3, _ = list(case.strings())[int(i)]
    V = (cs.element(s1)[0], cs.element(s2)[0], V3)
    O = [orbits(S8, V[0], m), orbits(S8, V[1], m), orbits(case.S, V[2], m)]
    print(name, "base", s1, s2, "classes of h per block", [len(x) for x in O], flush=True)
    cache, rows, done, tried = {}, [], set(), 0
    for h in itertools.product(*O):
        if not any(x.any() for x in h):
            continue
        for t in range(m):
            if case.n * t % m:  # a free phase needs a common divisor of both orders
                continue
            T = Two(case, V, h, m, t)
            if not T.ok():
                break
            roots, net = T.spectrum(cache)
            tried += 1
            if not net or not len(roots):
                continue
            P, mm = np.array(list(net)), np.array(list(net.values()))
            sig = (tuple(components(roots)), abs(mm).sum(), len(mm))
            if sig in done:
                continue
            done.add(sig)
            an = float(cs.check(case.S, Counter(net)))
            assert an < 1e-5, an
            row = {"h": [np.round(x, 6).tolist() for x in h], "t": t, "forces": " x ".join(sig[0]), "net": int(sig[1]) // 2, "anomaly": an}
            five, seven = Counter(), Counter()
            L4 = T.pure4(cache)
            for a, b, c, f3, f2, same in cf.pairs(roots):
                if same:
                    W = roots[(np.round(roots @ a) == 1) & (np.round(roots @ b) == 0) & (np.round(roots @ c) == 1)]
                    if len(W):
                        r, g = cf.read(P, mm, W, a, b, c)
                        assert g.all()
                        five.update(abs(int(x)) for x in r)
                W = L4[(abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6) & (abs(L4 @ c - 1) < 1e-6)]
                if len(W):
                    r, g = cf.read(P, mm, W, a, b, c)
                    seven.update((abs(int(x)), f3, f2, same) for x in r[g])
                    if 3 in abs(r[g]) and "a" not in row:
                        row |= {"a": a.tolist(), "b": b.tolist(), "c": c.tolist(), "W": W[g][abs(r[g]) == 3][0].tolist(), "where": [f3, f2, same]}
            row["k53"] = sorted(five)
            row["k173"] = sorted([*k, x] for k, x in seven.items())
            rows.append(row)
            json.dump({"case": name, "base": [s1, s2, np.round(V3, 8).tolist()], "m": m, "tried": tried, "rows": rows}, open(path, "w"))
            three = [k for k in row["k173"] if k[0] == 3]
            if three or 3 in five:
                print(f"{time.time() - t0:.0f}s tried {tried}:", row["forces"], "net", row["net"], "5/3:", row["k53"], "17/3 three:", three, flush=True)
            if stop and any(not k[3] for k in three):
                return
        if len(cache) > 600:
            cache.clear()
    a = Counter(x for r in rows for x in {*r["k53"]} | {k[0] for k in r["k173"]})
    print(f"{time.time() - t0:.0f}s end: strings {tried}, different contents {len(rows)}, families: contents", dict(sorted(a.items())))


def dflat(F, extra=None):
    """largest set of the momenta F that can be on with sum c_i F_i = - s extra, c_i > 0"""
    from scipy.optimize import linprog
    n = len(F)
    A = np.hstack([F.T, np.zeros((F.shape[1], n))])
    lo, hi = [(0, None)] * n + [(0, 1)] * n, None
    ub = np.hstack([-np.eye(n), np.eye(n)])
    cost = np.r_[np.zeros(n), -np.ones(n)]
    if extra is not None:
        A, ub, cost = np.hstack([A, extra[:, None]]), np.hstack([ub, np.zeros((n, 1))]), np.r_[cost, 0]
        lo.append((1, None))
    r = linprog(cost, A_ub=ub, b_ub=np.zeros(n), A_eq=A, b_eq=np.zeros(F.shape[1]), bounds=lo, method="highs")
    return np.zeros(n, bool) if hi or r.status else r.x[n:2 * n] > 1e-7


def open_(path, num="-1"):
    d = json.load(open(path))
    if "one more left shift" in d:  # the stored summary data/core_four.json; NUM is then the name of the string
        d, num = d["one more left shift"][num], "-1"
    case, m, r = cf.Case(d["case"]), d["m"], d["rows"][int(num)]
    V = (cs.element(d["base"][0])[0], cs.element(d["base"][1])[0], np.array(d["base"][2]))
    near = {round(x, 6): x for k in range(-4 * m * 12, 4 * m * 12 + 1) for x in [k / (4 * m)]}
    h = tuple(np.array([near.get(y, y) for y in x]) for x in r["h"])
    T, cache = Two(case, V, h, m, r["t"]), {}
    zero = tuple([0] * case.S.shape[0])
    lat = np.vstack([p for l in range(m) for p, _, _ in T.vectors(0, l, 2, {zero}, cache)])
    print("base", d["base"], "h", r["h"], "phase", r["t"])
    print("left lattice made by h: roots", " x ".join(components(lat)), "rank of the roots", np.linalg.matrix_rank(lat), "of", 16 + case.S.shape[0])
    roots, chir = T.spectrum(cache, True)
    P, n2 = np.array(list(chir)), np.array(list(chir.values()))
    isroot = {tuple(np.round(x, 5) + 0.0) for x in roots}
    keep = np.array([tuple(np.round(p, 5) + 0.0) not in isroot for p in P])
    P, n2 = P[keep], n2[keep]
    net = n2[:, 0] - n2[:, 1]
    print("forces", " x ".join(components(roots)), "| rank", np.linalg.matrix_rank(np.vstack([P, roots])), "| net states of one hand", abs(net).sum() // 2)
    trace = (P * n2[:, :1]).sum(0)
    print("anomalous direction:", "none" if abs(trace).max() < 1e-4 else "one", "| cubic check", f"{cs.check(case.S, Counter({tuple(p): int(x) for p, x in zip(P, net, strict=True) if x})):.0e}")
    L4 = T.pure4(cache)
    N0 = net != 0
    best, tot = Counter(), Counter()
    shown = 0
    for a, b, c, f3, f2, same in cf.pairs(roots):
        W = L4[(abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6) & (abs(L4 @ c - 1) < 1e-6)]
        if not len(W):
            continue
        fam, g = cf.read(P[N0], net[N0], W, a, b, c)
        for w, f in zip(W[g & (abs(fam) == 3)], fam[g & (abs(fam) == 3)], strict=True):
            assert abs(P @ w - np.round(P @ w)).max() < 1e-5  # whole charges of every massless state
            Y = w - (2 * a + b) / 3 - c / 2
            F = P[n2[:, 0] > 0]
            F = F[(abs(F @ np.array([a, b, c, Y]).T) < 1e-6).all(1)]
            tot[f3, f2, same] += 1
            res = []
            for ex in (None, trace) if abs(trace).max() > 1e-4 else (None,):
                on = dflat(F, ex) if len(F) else np.zeros(0, bool)
                U = F[on]
                left = roots[(abs(roots @ U.T) < 1e-6).all(1)] if len(U) else roots
                q = np.stack([left @ a, left @ b, left @ c, left @ Y], 1)
                mine = left[(abs(q) > 1e-6).any(1)]
                rk = np.linalg.matrix_rank(U) if len(U) else 0
                res.append((len(mine) == 8, 20 - 2 + 4 - rk, " x ".join(components(left)) if len(left) else ""))
            k = max(res, key=lambda x: (x[0], -x[1]))
            best[f3, f2, same, k[0], k[2]] += 1
            if k[0] and not shown:
                shown = 1
                dom = (np.round(P @ np.array([a, b, c]).T) >= 0).all(1)
                con = Counter()
                for p, (x, y) in zip(P[dom], n2[dom], strict=True):
                    key = tuple(int(round(z)) for z in (p @ a, p @ b, p @ c, 6 * (p @ Y)))
                    con[key] += int(x)
                    del y
                print("   example with only the Standard Model forces charged: left-handed multiplets (colour labels, weak label, 6 Y): number", dict(sorted(con.items())))
                q = Counter()
                for p in P[(np.round(P @ np.array([a, b, c]).T) == [0, 1, 1]).all(1)]:
                    q.update(T.at[tuple(np.round(p, 7) + 0.0)])
                print("   net quark doublets by sector of the turn", {k: x for k, x in sorted(q.items()) if x})
                print("   a", a.tolist(), "b", b.tolist(), "c", c.tolist(), "W", w.tolist(), "families", int(f), "rank left", k[1])
    print("readings with three families", dict(tot))
    for k, x in best.items():
        print("   colour in", k[0], "weak in", k[1], "same force" if k[2] else "different", "| only 6 + 2 charged roots left with D = 0:", k[3], "| forces left", k[4], "| readings", x)


def modular():
    e = lambda x: np.exp(2j * np.pi * x)  # noqa: E731
    for name in cf.CASES:
        if name == "A33-4":
            continue  # its fourth power moves the class; A33-8 is the same table over the whole cycle
        c = cf.Case(name)
        n, g2 = c.n, c.u @ c.u + c.v @ c.v
        cl = sorted(set(c.D.c))
        rep, ix = np.array([c.D.y[c.D.c.index(x)] for x in cl]), {x: i for i, x in enumerate(cl)}
        R = np.zeros((n, n, len(cl)), complex)
        for a in range(n):
            for (k, q), (l, r) in c.tab[a].items():
                R[a, :, ix[k]] += (l - r) * e(np.arange(n) * (q / (24 * n) - a * g2 / 2))
        S = e(rep @ rep.T) / np.sqrt(len(cl))
        err = max(abs(R[b, -a % n] + 1j * S @ R[a, b]).max() for a in range(n) for b in range(n) if a + b)
        print(f"{name}: {len(cl)} classes, R[b, -a] = -i S R[a, b] with error {err:.0e}")


if __name__ == "__main__":
    globals()[{"open": "open_"}.get(ARGS[0], ARGS[0])](*ARGS[1:])
