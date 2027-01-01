# ruff: noqa: E501, E731, E741, N803, N806
"""build-tristep: does the rule of order three of a chosen vacuum come from a step of the string? (report build-tristep.md)

classes K : N30, N32, N33, the 6 and the 33 sets of build-nine, and all the stored ones: class (3u)^2 mod 6 of their rule, with the freedom allowed
"""
import pickle
import sys

import build_onesix as O
import numpy as np
from build_nolock import C, Gate, Place, kernel, whole  # noqa: F401

QEM = np.array([-1 / 3, -2 / 3, -1, -1])                                   # electric charge on the four labels: d -1/3 on every colour, e 1, neutral scalars 0


class Point:
    """string K, NUM with the tools to read the rule that a set of fields leaves exact"""
    def __init__(self, k, num=0):
        self.k = k
        self.s, self.p, self.g = O.load(k, num)
        self.R = O.Rules(self.p, self.g)
        self.Qb = self.R.Q[len(self.p.f):]
        c = self.g.C                                                        # B - L: the element diag(1, 1, 1, -3) of SU(4) that keeps our colour; 2 T3R
        col = [i for i in range(3) if np.abs(c[i] @ self.p.S[:2].T).max() > .5]
        H = np.linalg.pinv(c)                                                # columns: coweights
        x = [4 * H[:, i] for i in range(3)]
        keep = [v for v in x if np.abs(v @ self.p.S[:2].T).max() < 1e-6]
        assert len(keep) == 1, (col, len(keep))
        self.BL, self.T3 = keep[0], self.g.R[0]

    def rules(self, on):
        """all the rules of order three that the fields ON leave, up to sign"""
        K = kernel(self.Qb[list(on)], len(self.R.K), 3)
        if not len(K):
            return []
        co = np.array(list(np.ndindex(*(3,) * len(K))))[1:]
        return [x @ K % 3 for x in co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]]

    def u(self, v):
        return (self.R.K.T @ np.array(v) % 3) @ self.R.dual / 3

    def cls(self, T):
        return round(float(9 * T @ T)) % 6

    def table(self, v, br):
        """class of u + (a (B - L) + b 2 T3R) / 3 for a, b = 0, 1, 2 and the charges of the breakers under it"""
        u, out = self.u(v), {}
        for a in range(3):
            for b in range(3):
                T = u + (a * self.BL + b * self.T3) / 3
                out[a, b] = self.cls(T), tuple(int(round(3 * float(self.p.b[i] @ T))) % 3 for i in br)
        return out


def classes(k):
    P = Point(int(k))
    print("string", k, "| (B - L)^2, T3^2", round(float(P.BL @ P.BL), 3), round(float(P.T3 @ P.T3), 3))
    for n in ("N30", "N32", "N33"):
        z = pickle.load(open(f"local/nine/{n}.pkl", "rb"))
        on, br = list(z[0]), list(z[1])
        V = P.rules(on)
        for v in V:
            li = O.light(O.charges(P.R, P.g, v))
            print(n, "fields", len(on), "rules left", len(V), "| class", P.cls(P.u(v)), "| light", li, "| breakers", br, P.Qb[br] @ v % 3, flush=True)
            print("     with a (B - L) + b 2T3R: (a, b): (class, charges of the breakers)", P.table(v, br))
    keep = pickle.load(open("local/nine/keep.pkl", "rb"))
    for z in keep:
        V = P.rules(z[2])
        print("keep", z[:2], "fields", len(z[2]), "breakers", z[3], "| classes", [P.cls(P.u(v)) for v in V], "| light", [O.light(O.charges(P.R, P.g, v)) for v in V], flush=True)


def census(k, clock="45"):
    """every stored set of 9:0 with nine masses: class of its rule, with the first sieve of the forces"""
    import time
    P, t0 = Point(int(k)), time.time()
    sets = {}
    for q in (0, 1):
        for key, v in pickle.load(open(f"local/nine/second_{k}_{q}.pkl", "rb")).items():
            sets[key] = v[0][3], v[0][2][0]
    for z in pickle.load(open(f"local/nine/sieve_{k}.pkl", "rb")):
        sets.setdefault((z[1], z[2]), (z[4], z[0][0]))
    memo, n = {}, C()
    for (on, br), (_n6, miss) in sorted(sets.items(), key=lambda y: y[1][1]):
        if time.time() - t0 > float(clock):
            n["CLOCK"] += 1
            break
        if on not in memo:
            memo[on] = sorted({P.cls(P.u(v)) for v in P.rules(on)})
        free = any(c == 0 and not any(q) for v in P.rules(on)[:1] for c, q in P.table(v, br).values())
        n["miss under 1" if miss < 1 else "miss 1 or more", tuple(memo[on]), "exact below the breakers and class 0" if free else ""] += 1
    print("sets", len(sets), "different sets of large fields", len(memo), C(tuple(x) for x in memo.values()))
    for q, v in sorted(n.items(), key=str):
        print("   ", v, q)


def step(P, T):
    """the string divided by T, with the torsions that make the charge of every state p.T"""
    x = O.Six(P.s, T)
    e, w = (next(e for e in range(3) if whole(y + e / 3)) for y in (x.VT, x.WT))
    x = O.Six(P.s, T, e, w)
    assert x.closes
    return x


def without(k, name, b="1", a="0", h="0"):
    """the string without the step whose remainder is the rule of the point NAME, completed with b 2T3R / 3 a (B - L) / 3 and h roots of SU(8) / 3, orthogonal to each other: what is in it, and which of the fields of the point are already there"""
    P = Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T = P.u(P.rules(on)[0]) + (int(a) * P.BL + int(b) * P.T3) / 3 + P.g.H[[0, 2, 4, 6][:int(h)]].sum(0) / 3
    x = step(P, T)
    print(name, "| class", P.cls(T), "| T^2", round(float(T @ T), 4), "| torsions", x.ep, x.ew, "| tachyon, gravitini without the step:", x.bad())
    x.spectrum()
    print("   anomaly", [round(float(y), 5) for y in O.B.anomaly(x)])
    O.sm(P.s, P.p.S, f"   {k}:0, with the step   ", P.p.g)
    O.sm(x, P.p.S, "   X, without the step  ", P.p.g)
    lab = np.round(2 * P.p.g * -x.out["f"][0] @ P.p.S.T).astype(int)
    t = x.out["f"][2][:, 3]
    net = lambda q, l, m: int(sum(w * ((l == w * 2 * np.array(O.B.KIND[q])).all(1) & m).sum() for w in (1, -1)))
    print("   net by sector of T without the step (0 = shared with the other)", {q: [net(q, lab, t == y) for y in range(3)] for q in "QudLe"})
    c = np.round(3 * P.p.f @ T).astype(int) % 3
    print("   net by charge of T with the step                              ", {q: [net(q, P.p.lf, c == y) for y in range(3)] for q in "QudLe"})
    key = lambda v, r: tuple(np.round(72 * v).astype(int).tolist()) + tuple(int(y) for y in r)
    have = {key(-v, -r) for v, r in zip(x.out["s"][0], x.out["s"][1], strict=True)}
    print("   large fields of the point also in X:", sum(key(P.p.b[i], P.p.br[i]) in have for i in on), "of", len(on), "| breakers", [key(P.p.b[i], P.p.br[i]) in have for i in br], "| lock", O.lock(x, P.p), flush=True)
    pickle.dump((T, x.ep, x.ew), open(f"local/nine/X_{name}_{b}{a}{h}.pkl", "wb"))


def vacuum(k, name, which="100"):
    """the vacuum of the point NAME in the string with the step and in the string without it: new roots that could spoil D = 0, forces left, free electric charges, and net light content by charge"""
    P = Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T, e, w = pickle.load(open(f"local/nine/X_{name}_{which}.pkl", "rb"))
    x = O.Six(P.s, T, e, w).spectrum()
    S, A7 = P.p.S, next(r for m, r, u in P.s.G if m == "A7" and u == 2)
    full = on + [i for i in br if round(3 * float(P.p.b[i] @ T)) % 3 == 0]
    V = P.p.b[on]
    for nm, s in (("with the step", P.s), ("without it", x)):
        D = (V[:, None] - V[None]).reshape(-1, 33)
        r = s.roots
        hit = sum(bool((np.abs(D - y).max(1) < 1e-6).any()) for y in r)
        left = r[np.abs(r @ V.T).max(1) < 1e-6]
        left2 = r[np.abs(r @ P.p.b[full].T).max(1) < 1e-6]
        keep = np.vstack([P.p.S[:2], P.p.S[3:4], A7])
        F = -s.out["f"][0]
        col = P.p.g * F @ S.T
        lab = np.round(2 * col).astype(int)
        q = col @ QEM
        rep = np.abs(lab[:, [0, 1]]).sum(1) == 0                             # no colour
        ei = np.abs(F @ A7.T).max(1) < 1e-6
        print(nm, "| roots", len(r), "| roots that join two of the large fields", hit, "| roots left by the large fields", len(left), sorted(m for m, _ in O.algebra(left)), "| with the neutral breaker", len(left2), "| U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([V, left]), tol=1e-6)), "kept whole", bool((np.abs(left @ keep.T) > 1e-6).any()))
        print("    charges of fermions without colour and SU(8):", sorted(C(np.round(q[rep & ei], 3).tolist()).items()))
        print("    charges of fermions with SU(8), no colour:", sorted(C(np.round(q[rep & ~ei], 3).tolist()).items()), flush=True)


def chiral(k, name, which="100"):
    """net fermions by (SU(3), SU(2), SU(8), electric charge of the highest weight, sector of T) with the step and without it; and the statement: electric charge + triality / 3 = (sector of T) x (charge of T) modulo 1"""
    P = Point(int(k))
    T, e, w = pickle.load(open(f"local/nine/X_{name}_{which}.pkl", "rb"))
    x, S, H = O.Six(P.s, T, e, w).spectrum(), P.p.g * P.p.S, P.g.H
    qv = QEM @ S
    print(name, which, "| charge of the step under electric charge", round(float(qv @ T), 4), "| sectors of T without the step, fermions", C(x.out["f"][2][:, 3].tolist()))
    for nm, s in (("with the step", P.s), ("without it", x)):
        F = -s.out["f"][0]
        A = np.round(F @ S[:2].T).astype(int)
        W = np.round(F @ S[3]).astype(int)
        h = np.round(F @ H.T).astype(int)
        top = (A >= 0).all(1) & (W >= 0) & (h >= 0).all(1)
        q = F @ qv
        net = C()
        for i in np.flatnonzero(top):
            r = tuple(A[i].tolist()), int(W[i]), tuple(h[i].tolist())
            c = (r[0][::-1], r[1], r[2][::-1], round(-float(q[i]) + float(W[i]) * float(qv @ S[3]), 3) + 0.)
            a = (*r, round(float(q[i]), 3) + 0.)
            net[a] += 1
            net[c] -= 1
        print("  ", nm, "net chiral content: (SU(3), SU(2), SU(8) label, charge of the highest weight): number")
        for a, v in sorted(net.items()):
            if v > 0:
                print("      ", v, a[0], a[1], "SU(8)" + str(a[2].index(1) + 1) if any(a[2]) else "1", a[3])
        if nm == "without it":
            free = ~np.abs(h).any(1)
            z = np.round((q + (A[:, 0] - A[:, 1]) / 3) % 1, 3)[free] % 1
            print("   charge + (a - b) / 3 mod 1 against the sector of T, SU(8) singlets:", sorted(C(zip(x.out["f"][2][free][:, 3].tolist(), z.tolist(), strict=True)).items()), flush=True)


def light(k, name, which="100"):
    """the light pieces of the point (left after pairing by the rule u) with their charge under the step T: 0 = they exist without the step; the Higgs pair, the neutral partners left over, and the roots that could spoil D = 0"""
    P = Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T, e, w = pickle.load(open(f"local/nine/X_{name}_{which}.pkl", "rb"))
    x = O.Six(P.s, T, e, w).spectrum()
    p, v = P.p, P.rules(on)[0]
    u = P.u(v)
    c = lambda I, t, X: [int(round(3 * float(X[i] @ t))) % 3 for i in I]
    for q in "QudLe":
        a, b = C(zip(c(p.F[q], u, p.f), c(p.F[q], T, p.f), strict=True)), C((-i % 3, -j % 3) for i, j in zip(c(p.F["~" + q], u, p.f), c(p.F["~" + q], T, p.f), strict=True))
        print("  ", q, "light, (charge u, charge T): number", dict(a - b))
    nn = np.flatnonzero(np.abs(p.f @ P.g.all.T).max(1) < 1e-6)
    a = C(c(nn, u, p.f))
    print("   neutral fermions by charge u", dict(a), "| left over after pairing", {q: a[q] - a[-q % 3] for q in (1, 2)}, "| charge T of the kind left over", C(c([i for i in nn if c([i], u, p.f)[0] == 1], T, p.f)), "| breakers, charge u", c(br, u, p.b), "charge T", c(br, T, p.b))
    print("   Higgs of the first-order top, charge T", {h: c([h], T, p.b)[0] for *_, h in p.tops()[2]})
    V = p.b[on]
    D = (V[:, None] - V[None]).reshape(-1, 33)
    hit = [{tuple(np.round(72 * y).astype(int).tolist()) for y in s.roots if (np.abs(D - y).max(1) < 1e-6).any()} for s in (P.s, x)]
    print("   roots that join two large fields: the same in both strings", hit[0] == hit[1], flush=True)


def partners(k):
    """the stored sets of 9:0 with first sieve under 1: class of the rule against the neutrino condition by charges (three light nu^c, neutrals left over with the charge that joins them through a breaker)"""
    P = Point(int(k))
    sets = {}
    for q in (0, 1):
        for key, v in pickle.load(open(f"local/nine/second_{k}_{q}.pkl", "rb")).items():
            sets[key] = v[0][2][0]
    for z in pickle.load(open(f"local/nine/sieve_{k}.pkl", "rb")):
        sets.setdefault((z[1], z[2]), z[0][0])
    nn = np.abs(P.p.f @ P.g.all.T).max(1) < 1e-6
    n = C()
    for (on, br), miss in sets.items():
        if miss >= 1:
            continue
        v = P.rules(on)[0]
        q = P.R.Q @ v % 3
        a = C(q[:len(P.p.f)][nn].tolist())
        li = O.light(O.charges(P.R, P.g, v))
        fc = C(li["Fc"] if len(li["Fc"]) == 3 else li["F"])
        sg = 1 if P.g.name(next(l for l in P.g.by if P.g.name(l) == "(4,1,2;1)")) else 1
        ok = all(any(a[x] - a[-x % 3] >= m for b in br for x in [(-y - sg * int(P.Qb[b] @ v)) % 3] if x) for y, m in fc.items())
        n["neutrals enough for the three" if ok else "not enough", "class", P.cls(P.u(v)), "S6", len(li["S6"])] += 1
    for a, b in sorted(n.items(), key=str):
        print("   ", b, *a)


def door(most="5", flat="0", which="0", clock="600"):
    """flipped string S WHICH of build-onesix: is there a vacuum with D = 0 that breaks SU(5) with a 10 and a 10b and where no product of up to MOST singlets, conjugates included, has the charge of a mass 10 x 10b of our kind?  Forbidden products are added only when the best set contains one.  FLAT = 1: also no two fields of a neutral cubic product both on (F = 0 term by term, charges only)"""
    import time

    from scipy.optimize import Bounds, LinearConstraint, milp
    t0 = time.time()
    s, p = next((s, p) for n, (_a, s, p) in enumerate(O.strings5(10)) if n == int(which))
    A4, A7 = next(x for m, x, w in s.G if m == "A4" and w == 1), next(x for m, x, w in s.G if m == "A7" and w == 2)
    perp, f = np.eye(33) - np.linalg.pinv(A4) @ A4, O.five(s, p, p.f)
    al, _ = p.neutral()
    col = np.array([O.tenkind(p, A4, x) for x in p.b[al]])
    own = lambda z: [i for i in f[z, "1"] if p.fr[i][6:].sum() == -3]
    h = np.random.default_rng(3).integers(1, 2**40, 33)
    code = lambda X: np.round(72 * np.atleast_2d(X)).astype(np.int64) @ h
    U = np.unique(code(np.array([-(p.f[i] + p.f[j]) @ perp for i in own("10") for j in own("10b")])))
    c, m, one = code(p.b[al]), len(al), np.flatnonzero(col == 0)
    bans = set()
    if int(flat):
        allb = code(p.b[p.br[:, 6:].sum(1) > 0])                             # the third field may be any scalar of this hand, on or off
        has = set((-allb).tolist())
        for x in range(m):
            for y in range(x, m):
                if int(c[x] + c[y]) in has:
                    bans.add((x, y) if x != y else (x,))
        print("pairs forbidden by F = 0 term by term", len(bans), flush=True)

    def find(on, n):
        """products of n fields of ON (signs free) that reach a target: half against half"""
        v = np.r_[c[on], -c[on]]
        idx = np.r_[on, on]
        sums = {0: (np.zeros(1, np.int64), np.zeros((1, 0), int))}
        for k in range(1, (n + 1) // 2 + 1):
            a, w = sums[k - 1]
            b = (a[:, None] + v[None]).ravel()
            b, i = np.unique(b, return_index=True)
            sums[k] = b, np.c_[w[i // len(v)], idx[i % len(v)]]
        (a, wa), (b, wb) = sums[(n + 1) // 2], sums[n // 2]
        out = set()
        for u in U.tolist():
            j = np.searchsorted(b, u - a)
            ok = j < len(b)
            ok[ok] = b[j[ok]] == (u - a)[ok]
            for i in np.flatnonzero(ok)[:400]:
                out.add(tuple(sorted({*wa[i].tolist(), *wb[j[i]].tolist()})))
        return out
    base = [LinearConstraint(np.hstack([p.b[al].T, np.zeros((33, m))]), 0, 0), LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0), LinearConstraint(np.hstack([np.eye(m), -.02 * np.eye(m)]), 0, np.inf)]
    base += [LinearConstraint(np.r_[np.zeros(m), (col == k).astype(float)], 1, np.inf) for k in (1, -1)]
    vis = s.roots[np.abs(s.roots @ A7.T).max(1) < 1e-6]
    for n in range(1, int(most) + 1):
        for turn in range(200):
            X = np.zeros((len(bans), 2 * m))
            for a, b in enumerate(bans):
                X[a, [m + i for i in b]] = 1
            z = milp(np.r_[np.zeros(m), -np.ones(m)], constraints=base + ([LinearConstraint(X, -np.inf, X.sum(1) - 1)] if bans else []), integrality=np.r_[np.zeros(m), np.ones(m)], bounds=Bounds(0, 1), options={"time_limit": 60, "mip_rel_gap": .05})
            if z.x is None:
                print(f"order {n}, turn {turn}: {z.message} | conditions {len(bans)} | {time.time() - t0:.0f} s", flush=True)
                return
            on = np.flatnonzero(z.x[m:] > .5)
            new = find(np.intersect1d(on, one), n) - bans
            if not new:
                P_ = p.b[al[on]]
                print(f"order {n}: open, fields {len(on)}, 10 and 10b {int((col[on] == 1).sum())} {int((col[on] == -1).sum())}, roots left {int((np.abs(vis @ P_.T).max(1) < 1e-6).sum())}, U(1) left {22 - int(np.linalg.matrix_rank(np.vstack([P_, p.S, A7]), tol=1e-6))}, conditions {len(bans)}, {time.time() - t0:.0f} s | fields {al[on].tolist()}", flush=True)
                break
            bans |= new
            if time.time() - t0 > float(clock):
                print(f"order {n}: CLOCK, conditions {len(bans)}", flush=True)
                return


def both(k, clock="50", first="0"):
    """every rule of class 4 of string K that marries three families of equal charge with three light (6,1,1) and no light (1,2,2) (the kind of N30): the string without the step T = u + 2 T3R / 3: net Q, u, d, L, e, tachyon, free charges in thirds"""
    import time
    P, t0 = Point(int(k)), time.time()
    R, g, p = P.R, P.g, P.p
    co = np.array(list(np.ndindex(*(3,) * len(R.K))))[1:]
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]
    U = (co @ R.K % 3) @ R.dual
    cl = np.round((U * U).sum(1)).astype(int) % 6
    Qf = R.Q[:len(p.f)] @ co.T % 3
    ix = {g.name(l): [i for i, _ in v] for l, v in g.by.items()}
    num = lambda a, q: (Qf[ix[a]] == q).sum(0) if a in ix else np.zeros(len(co), int)
    left = lambda a, b: np.stack([np.maximum(num(a, q) - num(b, -q % 3), 0) for q in range(3)], 1)
    big = lambda a, b: (a, b) if len(ix[a]) > len(ix[b]) else (b, a)
    F, Fc = left(*big("(4,2,1;1)", "(4b,2,1;1)")), left(*big("(4b,1,2;1)", "(4,1,2;1)"))
    S6, H = left("(6,1,1;1)", "(6,1,1;1)").sum(1), left("(1,2,2;1)", "(1,2,2;1)").sum(1)
    good = np.flatnonzero((cl == 4) & (F.max(1) == 3) & (F.sum(1) == 3) & (F == Fc[:, [0, 2, 1]]).all(1) & (S6 == 3) & (H == 0))
    print("string", k, "| rules of class 4:", int((cl == 4).sum()), "| of the kind of N30:", len(good), flush=True)
    n = C()
    for i in good[int(first):]:
        if time.time() - t0 > float(clock):
            n["CLOCK after", sum(n.values())] += 1
            break
        x = step(P, P.u(co[i]) + P.T3 / 3).spectrum()
        lab = np.round(2 * p.g * -x.out["f"][0] @ p.S.T).astype(int)
        net = tuple(int(sum(w * (lab == w * 2 * np.array(O.B.KIND[q])).all(1).sum() for w in (1, -1))) for q in "QudLe")
        qv = -x.out["f"][0] @ (QEM @ (p.g * p.S))
        free = (np.abs(lab[:, :2]).sum(1) == 0) & (np.abs(x.out["f"][0] @ g.H.T).max(1) < 1e-6)
        n["net Q, u, d, L, e without the step", net, "tachyon", x.bad()[0] is not None, "free charges in thirds", bool((~whole(qv[free])).any()), "family charge 0" if F[i, 0] == 3 else ""] += 1
    for a, b in n.most_common():
        print("   ", b, *a, flush=True)


if __name__ == "__main__":
    {"classes": classes, "census": census, "without": without, "vacuum": vacuum, "chiral": chiral, "light": light, "partners": partners, "door": door, "both": both}[sys.argv[1]](*sys.argv[2:])
