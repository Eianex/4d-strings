# ruff: noqa: E501, E731, E741, N803, N806
"""build-onetest, second part: the tests of build_onetest.py for strings of ONE generator of order twelve, turn (1,7,4)/12 (report build-onetest.md)
Needs build_twelve.py and build_oneturn.py (branch build-excess, b6ed4d69) on the path or in local/onetest/other, and its list as local/onetest/twelve_strings.txt

check NAME...    : supercurrent of order twelve; fourth-order coupling against charges, and the same pair from both ends
fall NAME...     : falling pairs and falling flat directions of the scalars of the odd boxes, and every coupling of each odd multiplet
first NAME...    : steepest groups by kind (counting rule) and the odd scalars along them
pull NAME...     : which neutral fields pull them down
NAME = NUMBER:PLACE of the list (73:0, 112:0)
"""
import ast
import sys

import numpy as np

sys.path.append("local/onetest/other")
import build_choose as H
import build_onetest as O
import build_twelve as W
from scipy.sparse.csgraph import connected_components

C, T = H.C, W.T
_L = T.B.L                                                               # back to E8 + E8 + E6 (build_onetest loads the other lattice)
T.L, T.TYPES, T.OFF, T.R = _L, T.B.TYPES, T.B.OFF, T.B.B.R
T.ROOT = [T.R[np.array([T.where(x[None]) == i + 1 for x in T.R])] for i in range(len(T.TYPES))]
T.BLOCK.clear()
TURN = np.array([0, 1, 7, -8])
_mem = {}


def string(name):
    """string of the list as tree(), Place and Rule read it: our block 1, lock 2, the rest 3"""
    line = next(l for l in open("local/onetest/twelve_strings.txt") if l.startswith(name + " |"))
    V = np.array(ast.literal_eval(line.split("| V72 ")[1].strip())) / 72
    s = W.Gen([V[:12], V[12:24], V[24:]], 12, W.engine("twelve")).spectrum()
    s.sel = np.array(ast.literal_eval(line.split("| place36 ")[1].split(" | V72")[0])) / 36
    s.raw = list(s.G)
    own = T.where(s.sel[:1])
    assert np.abs(s.V2 - V @ V) < 1e-6
    s.G = [(a, r, 1 if w == own else 2 if a == "A7" else 3) for a, r, w in s.raw]
    assert sum(w == 2 for _, _, w in s.G) == 1 and s.extra == 0
    return s


def right():
    """right roots, and the supercurrent in the frame where the turn is the shift rho/12: |c|^2 of each root in the piece of plane i, by grade (1, 7, 4 and their opposites)"""
    if _mem:
        return _mem
    _, _, _, _, r6 = W.T10.lat()
    S = W.T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x, n = np.linalg.solve(S, np.ones(6)) / 12, len(r6)
    co = np.round(r6 @ np.linalg.inv(S)).astype(int)
    eps = np.tril(np.round(S @ S.T).astype(int), -1) + np.eye(6, dtype=int)
    key = {tuple(c): i for i, c in enumerate(co)}
    f = np.zeros((n + 6, n + 6, n + 6))
    for a in range(n):
        for h in range(6):
            f[n + h, a, a], f[a, n + h, a] = r6[a, h], -r6[a, h]
        for b in range(n):
            t, e = tuple(co[a] + co[b]), (-1)**int(co[a] @ eps @ co[b])
            if t in key:
                f[a, b, key[t]] = e
            elif not any(t):
                f[a, b, n:] = r6[a] * e
    gr = np.round(12 * (r6 @ x)).astype(int) % 12
    one = np.flatnonzero(gr == 1)
    assert len(one) == 7
    _, _, vt = np.linalg.svd(r6[one].T)                                      # sum |c|^2 root = 0
    k = vt[-1] / vt[-1][0]
    assert (k > 0).all() and np.abs(k @ r6[one]).max() < 1e-9
    X = np.zeros(n + 6)
    X[one] = np.sqrt(k)
    _, sv, vt = np.linalg.svd(np.einsum("abc,a->cb", f, X))                   # its centraliser: the turned Cartan directions
    Z = vt[(sv > 1e-8).sum():]
    assert len(Z) == 6
    cur = {}
    for pl in (1, 2, 3):
        for g in (1, -1):
            at = np.flatnonzero(gr == g * TURN[pl] % 12)
            P = np.zeros((n + 6, n + 6))
            P[at, at] = 1
            u, s, _ = np.linalg.svd((Z @ P).T)
            assert (s > 1e-6).sum() == 1
            cur[pl, g] = u[:n, 0]
            assert np.abs(u[:n, 0]**2 @ r6).max() < 1e-9
    _mem.update(r6=r6, x=x, cur=cur, inv=np.linalg.inv(S).T, gr=gr)
    return _mem


class Rule12(H.Rule):
    """counting rule with the right labels in twelfths; hand 6 = ordinary field, as in the order-six programs"""
    def __init__(self, s):
        super().__init__(s)
        assert set(self.hand.tolist()) <= {12, 0, -12}
        self.hand = self.hand // 2
        key, one = lambda w, r: tuple(w.tolist()) + tuple(r.tolist()), 12 * np.r_[np.zeros(6, int), 1, 1, 1]
        for h in (6, -6):
            a = np.flatnonzero(self.hand == h)
            for i in a:
                for j in a:
                    self.N[i, j] = key(-self.w[i] - self.w[j], np.sign(h) * one - self.r[i] - self.r[j]) in self.at
        self.memo = {}

    def vec(self, i):
        return np.r_[self.r[i, :6] / 12 @ right()["inv"], 0, self.r[i, 6:] / 12]

    def picture(self, j):
        """zero-picture vectors of scalar j and their weights"""
        k = ("pic", *self.r[j].tolist())
        if k not in self.memo:
            R, v, P, w = right(), self.vec(j), [], []
            for (pl, _), c in R["cur"].items():
                for i in np.flatnonzero(np.abs(c) > 1e-9):
                    for g in (1, -1):
                        q = R["r6"][i] @ R["x"] + g * TURN[pl] / 12
                        if abs(q - round(q)) < 1e-6:
                            e = np.r_[R["r6"][i], np.zeros(4)]
                            e[6 + pl] = g
                            if abs((v + e) @ (v + e) - 2) < 1e-6:
                                P.append(v + e)
                                w.append(c[i]**2)
            self.memo[k] = np.array(P), np.array(w) / sum(w)
        return self.memo[k]

    def contact(self, i, js):
        """as build_choose.Rule.contact, any left products"""
        import mpmath as mp
        mp.mp.dps = 30
        y, m, out, vi = mp.mpf(10)**-6, self.memo, [], self.vec(i)
        x = -y / 2

        def area(A, n):
            if (A, n) not in m:
                a, g, rg = mp.mpf(A) / 144, mp.gamma, mp.rgamma
                m[A, n] = g(1 + a + x) * g(y - 1) * g(1 - a - n - x - y) * rg(-a - n - x) * rg(2 - y) * rg(a + x + y)
            return m[A, n]
        for j in js:
            a = float(self.p[i] @ self.p[j])
            k = "K", *self.r[i].tolist(), *self.r[j].tolist(), round(a, 4)
            if k not in m:
                (P, w), vj, t = self.picture(j), self.vec(j), mp.mpf(0)
                for s in (1, -1):
                    A = round(s * a * 144)
                    assert abs(A / 144 - s * a) < 1e-6
                    for b, q in H._gather(s * P @ vi - s * a, w):
                        t += q * area(A, b)
                    b = s * vj @ vi - s * a
                    assert abs(b - round(b)) < 1e-5
                    t -= y * area(A, round(b))
                m[k] = -float(t) / 2
            out.append(m[k])
        return np.array(out)


def check(*names):
    R = right()
    print("supercurrent: roots in the piece of each plane", {k: int((np.abs(v) > 1e-9).sum()) for k, v in R["cur"].items()})
    for nm in names:
        s = string(nm)
        Q = Rule12(s)
        a, z, rng = np.flatnonzero(Q.hand == 6), np.flatnonzero(Q.hand == 0), np.random.default_rng(0)
        bad = 0
        for i in rng.choice(a, 12, replace=False):
            j = a[(a != i) & ~Q.root[i, a]]
            bad = max(bad, np.abs(Q.contact(i, j) - ((Q.p[j] @ Q.p[i] + Q.root[i, j]) / 2 + Q.N[i, j])).max())
        ends = 0
        for i in z[::7]:
            j = rng.choice(a, 40, replace=False)
            ends = max(ends, np.abs(Q.contact(i, j) - np.array([Q.contact(x, [i])[0] for x in j])).max())
        print(nm, "|", [(n, w) for n, _, w in s.G], "| fermions", len(s.out["f"][0]), "scalars", len(Q.p), "ordinary", 2 * len(a), "odd", dict(C(Q.sec[z][:, 0].tolist())), "| coupling against charges", round(float(bad), 6), "| odd with ordinary, from both ends", round(float(ends), 6), flush=True)


def fall(*names):
    for nm in names:
        s = string(nm)
        Q = Rule12(s)
        out, rows, n = O.tree(s, Q)
        print("STRING", nm, "| neutral ordinary fields", n, "| {kind: [multiplets, pairs below the limit, with a falling D = F = 0 direction]}", out)
        for r in rows:
            print("   ", dict(zip(("kind", "size", "box", "limit", "least K", "least sum K u"), r, strict=True)), flush=True)


def pull(*names):
    """the neutral ordinary fields that pull the odd scalars below the limit, and the falling direction of each odd multiplet"""
    for nm in names:
        s = string(nm)
        Q = Rule12(s)
        _, comp = connected_components(Q.root)
        ch = np.round(2 * Q.p @ s.sel.T).astype(int)
        N = np.flatnonzero((ch == 0).all(1) & (np.abs(Q.p @ H.strong(s).T).max(1) < 1e-6) & (Q.hand == 6))
        born = {i: (int(Q.sec[i][0]), int(np.argmax(np.abs(Q.r[i, 6:]))) + 1 if Q.sec[i][0] == 0 else 0) for i in N}
        z = np.flatnonzero(Q.hand == 0)
        print("STRING", nm, "| neutral fields by (box, plane)", dict(sorted(C(born[i] for i in N).items())))
        for c in sorted({comp[i] for i in z}):
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            K = np.zeros(len(Q.p))
            K[N] = Q.contact(v[0], N)
            d = H.least(Q, K, N, 60)
            print("  odd multiplet", int(v[0]), "size", len(v), "box", int(Q.sec[v[0]][0]), "planes / 12", sorted(set(map(tuple, Q.r[v][:, 6:].tolist()))), "| 2 p.sel", sorted(set(map(tuple, ch[v].tolist()))), "feels", sorted(f"{n}@{w}" for n, r, w in s.G if np.abs(Q.p[v] @ r.T).max() > 1e-6))
            print("     K of one component, by (box, plane)", dict(sorted(C((born[i], round(float(K[i]), 3)) for i in N).items())))
            print("     mean of K over all neutral fields", round(float(K[N].mean()), 3), "| falling direction", [(int(d.at[i]), born[d.at[i]], round(float(d.x[i]), 3), round(float(K[d.at[i]]), 3)) for i in np.flatnonzero(d.x > 1e-9)], flush=True)


def first(*names):
    """steepest group of ordinary fields with D = F = 0 by kind, by the counting rule, and the odd scalars along the neutral one"""
    from build_whofirst import kinds, steepest
    for nm in names:
        s = string(nm)
        Q = Rule12(s)
        m, comp = O.rule_masses(s, Q)
        V = O.Small(s, Q, m, 12)
        k, c = kinds(V, Q)
        k = np.where(np.char.startswith(k.astype(str), "(4,1,2)"), "coloured, not weak", np.where(k == "(4,2,1)", "coloured and weak", k))
        g, zero = Q.conj[V.F], np.flatnonzero(Q.hand == 0)
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        print("STRING", nm, "| kind: least mass^2, multiplets, negative", {str(x): (round(float(V.mu[k == x].min()), 4), len({c[j] for j in np.flatnonzero(k == x)}), len({c[j] for j in np.flatnonzero((k == x) & (V.mu < 0))})) for x in sorted(set(k))}, "| odd multiplets, mass^2", sorted({(int(comp[x]), round(float(m[x]), 4)) for x in zero}), flush=True)
        ok = np.ones(len(V.F), bool)
        for what, al, need in (("neutral multiplets", k == "neutral", None), ("neutral components", V.neutral, None), ("with colour", ok, V.S[:, :2].any(1)), ("with weak", ok, V.S[:, 3] != 0), ("electric", ok, V.S.any(1) & ~V.S[:, :2].any(1) & (V.S[:, 3] == 0)), ("anything", ok, None)):
            b, cut = steepest(V, bad, V.mu, al, need, most=60) if al.any() and (need is None or need.any()) else (None, False)
            print(f"   {what:20s}", "none" if b is None else f"{b[0]:+.4f} {dict(C(str(x) for x in k[b[1]]))}", "(search cut)" if cut else "", flush=True)
            if b is not None and need is None:
                print("        fields", [(int(g[x]), int(Q.sec[g[x]][0]), round(float(V.mu[x]), 4), round(float(y), 3)) for x, y in zip(b[1], b[2], strict=True)])
                for a in sorted({comp[x] for x in zero if comp[x] <= comp[Q.conj[x]]}):
                    v = np.flatnonzero(comp == a)
                    x = [float(Q.contact(i, g[b[1]]) @ b[2]) for i in v]
                    print("        odd", a, "mass^2", round(float(m[v[0]]), 4), "sum K u from", round(min(x), 3), "to", round(max(x), 3), "| turns at size", round(-float(m[v[0]]) / min(x), 3) if min(x) < -1e-6 else None, flush=True)


def bound(*names):
    """least mean mass^2 with charges zero only (products of three left free): no group of that kind can be lower"""
    from build_whofirst import steepest
    for nm in names:
        s = string(nm)
        Q = Rule12(s)
        m, _ = O.rule_masses(s, Q)
        V = O.Small(s, Q, m, 12)
        free, ok, w = np.zeros((len(V.F), len(V.F)), bool), np.ones(len(V.F), bool), V.S
        for what, al in (("neutral components", V.neutral), ("no colour", ~w[:, :2].any(1)), ("no electric charge, no colour, weak allowed", ~w[:, :3].any(1)), ("all", ok)):
            b, _ = steepest(V, free, V.mu, al)
            print(nm, what, "bound", None if b is None else round(b[0], 4), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
