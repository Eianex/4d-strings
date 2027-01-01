# ruff: noqa: E501, E731, E741, N803, N806
"""build-onetest: tests of the strings of ONE generator of order six with three families (report build-onetest.md)
Needs build_oneturn.py (branch build-excess, bd96a258) on the path or in local/onetest/other, and its lists local/onetest/six_E6E6E6A2A2_*_12.pkl ("six E6E6E6A2A2" in 12 parts)

lists            : the strings, those that differ, lock, other forces in our block, families by box
fall             : falling pairs and falling flat directions of the scalars of the odd boxes, strings with lock
loop I           : checks of the one-loop sum of string I (modular invariance, massless count) and V
masses I [IDS]   : exact one-loop masses against the counting rule
"""
import collections
import glob
import itertools
import pickle
import sys
import time

import numpy as np

sys.path.append("local/onetest/other")
import build_loop20 as L20
import build_nolock as B
import build_oneturn as T
from build_choose import C, Rule
from scipy.sparse.csgraph import connected_components

T.other("E6E6E6A2A2")
PI = np.pi
DIR = "local/onetest/"


class One(T.Turn):
    """one string, as Place and Rule of the other programs read it: our block 1, the forces of the lock 2, the rest 3"""
    def __init__(self, z, lock=0):
        vb, (i, self.nc, self.nw), lk, _, sel = z
        super().__init__(vb=vb)
        self.i, self.sel, self.raw = i, np.array(sel), list(self.G)
        self.locks = self.locking(self.sel[2])
        on = self.locks[lock] if self.locks else ()
        self.locked = "+".join(sorted(self.raw[n][0] for n in on)) if on else ""
        self.G = [(a, r, 1 if w == i + 1 else 2 if n in on else 3) for n, (a, r, w) in enumerate(self.raw)]
        out = {"f": [], "s": [], "v": []}
        for a in range(6):
            aa = a if a < 4 else a - 6
            X = self.left(aa, 2.)
            for kind, cl, g, h, lab in T.RT[0][a, a % 2]:
                if cl in X:
                    out[kind] += [(x, lab, (a, 0, a % 2)) for x in X[cl][self.ok(aa, X[cl], g + h)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, 33), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 3)) for k, v in out.items()}
        assert len(self.out["v"][0]) == len(self.roots)

    def locking(self, x):
        """least sets of simple factors of another block whose roots span a lost y with V.(x + y) whole"""
        out = []
        for q in range(len(T.TYPES)):
            if q == self.i:
                continue
            F = [n for n, (_, _, w) in enumerate(self.raw) if w == q + 1]
            Y, got = T.ROOT[q][T.whole((T.ROOT[q] + x) @ self.v)], []
            for m in range(1, len(F) + 1):
                for s in itertools.combinations(F, m):
                    r = np.vstack([self.raw[n][1] for n in s])
                    if len(Y) and not any(set(g) <= set(s) for g in got) and (np.abs(Y - Y @ np.linalg.pinv(r) @ r).max(1) < 1e-6).any():
                        got.append(s)
            out += got
        return out

    def seen(self):
        """what tells two strings apart here: forces, and norms of every massless left vector under every force, by kind, hand and box"""
        al = [r for _, r, _ in self.raw]
        o = []
        for k in "fs":
            p, r, sec = self.out[k]
            c = np.array([np.round(((p @ np.linalg.pinv(x) @ x)**2).sum(1), 2) for x in al]).T
            o.append(tuple(sorted(C(tuple(a) + (int(h), int(s)) for a, h, s in zip(c.tolist(), r[:, 6:].sum(1), sec[:, 0], strict=True)).items())))
        return hash((tuple((a, w) for a, _, w in self.raw), *o))


def load():
    L = []
    for f in sorted(glob.glob(DIR + "six_E6E6E6A2A2_*_12.pkl"), key=lambda x: int(x.split("_")[-2])):
        L += pickle.load(open(f, "rb"))
    return L


def visible(s):
    """roots of our block that are not of SU(3) x SU(2): number, and those with electric charge"""
    a, b, _, c = s.sel
    r = s.roots[np.array([T.where(x[None]) == s.i + 1 for x in s.roots])]
    q = np.round(r @ s.sel.T, 3)
    own = (np.abs(r - r @ np.linalg.pinv(np.array([a, b])) @ np.array([a, b])).max(1) < 1e-6) | (np.abs(np.abs(r @ c) - 2) < 1e-6)
    return int((~own).sum()), int((~own & (np.abs(q) > 1e-6).any(1)).sum()), r[~own]


def boxes(s):
    """net Q, u, d, L, e of each box of the turn, with the sign that makes the total positive"""
    P, sec = -s.out["f"][0], s.out["f"][2][:, 0]
    n = {a: np.array(T.nets(P[sec == a], s.sel)) for a in range(6)}
    g = int(np.sign(sum(n.values())[0]))
    return {a: tuple((g * v).tolist()) for a, v in n.items() if v.any()}


def lists():
    A, t0 = load(), time.time()
    seen, keep, c = {}, [], C()
    for i, z in enumerate(A):
        s = One(z)
        k = s.seen()
        c["lock", bool(s.locks)] += 1
        if k in seen:
            seen[k].append(i)
            continue
        seen[k] = [i]
        n, charged, _ = visible(s)
        b = boxes(s)
        keep.append(dict(i=i, lock=[("+".join(sorted(s.raw[n][0] for n in x)), s.raw[x[0]][2]) for x in s.locks], place=(s.i + 1, s.nc, s.nw), extra=n, charged=charged, boxes=b, group="+".join(sorted(f"{a}@{w}" for a, _, w in s.raw)), f=len(s.out["f"][0]), s=len(s.out["s"][0]), odd=int((s.out["s"][1][:, 6:].sum(1) == 0).sum())))
    for d in keep:
        d["copies"] = len(seen[next(k for k, v in seen.items() if v[0] == d["i"])])
    pickle.dump(keep, open(DIR + "keep.pkl", "wb"))
    print("strings", len(A), dict(c), "| that differ", len(keep), round(time.time() - t0), "s")
    print("lock", C(bool(d["lock"]) for d in keep), "| (colour, weak, other charged roots of our block, lock)", C((d["place"][1:], d["charged"], bool(d["lock"])) for d in keep))
    print("families by box", C(str(d["boxes"]) for d in keep).most_common(20))
    for d in keep:
        if d["lock"] and not d["charged"]:
            print(d)


def tree(s, Q=None):
    """scalars of the odd boxes against the neutral ordinary ones at fourth order (build_choose fall): by kind, [multiplets, pairs below the limit, multiplets with a falling D = F = 0 direction], least flat sum of K u"""
    from build_choose import least, quartic, strong
    Q = Q or Rule(s)
    _, comp = connected_components(Q.root)
    ch, r8 = np.round(2 * Q.p @ s.sel.T).astype(int), strong(s)
    N = np.flatnonzero((ch == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6) & (Q.hand == 6))
    z = np.flatnonzero(Q.hand == 0)
    out, rows = {}, []
    for c in sorted({comp[i] for i in z}):
        v = np.flatnonzero(comp == c)
        if comp[Q.conj[v[0]]] < c:
            continue
        col, weak, el = (ch[v][:, :2] != 0).any(), (ch[v][:, 3] != 0).any(), (ch[v][:, 2] != 0).any()
        lock = (np.abs(Q.p[v] @ r8.T).max() > 1e-6)
        kind = ("colour" if col else "weak" if weak else "electric" if el else "no charge of ours") + (" lock" if lock else "")
        lim = -np.sqrt(2 * max(quartic(Q, v), 0))
        K = Q.contact(v[0], N)
        o = out.setdefault(kind, [0, 0, 0])
        o[0] += 1
        o[1] += int((K < lim - 1e-6).sum())
        c_ = np.zeros(len(Q.p))
        c_[N] = K
        d = least(Q, c_, N, 60) if K.min() < -1e-6 else None
        f = 0. if d is None else float(d.fun)
        o[2] += f < -1e-6
        rows.append((kind, len(v), int(Q.sec[v[0]][0]), round(float(lim), 3), round(float(K.min()), 3), round(f, 3)))
    return out, rows, len(N)


def fall(seconds="100", which="lock"):
    keep, t0 = pickle.load(open(DIR + "keep.pkl", "rb")), time.time()
    try:
        D = pickle.load(open(DIR + "fall.pkl", "rb"))
    except FileNotFoundError:
        D = {}
    A = load()
    for d in keep:
        if d["i"] in D or (which == "lock" and not d["lock"]):
            continue
        if time.time() - t0 > float(seconds):
            print("left", sum(x["i"] not in D and (which != "lock" or bool(x["lock"])) for x in keep))
            break
        D[d["i"]] = tree(One(A[d["i"]]))
        pickle.dump(D, open(DIR + "fall.pkl", "wb"))
        o = D[d["i"]][0]
        print(d["i"], d["place"], "charged", d["charged"], str(d["boxes"]), "| neutral", D[d["i"]][2], "|", o, "|", round(time.time() - t0), "s", flush=True)


class Loop(L20.Loop):
    """one-loop sum of a string of one generator on N(E6^4) - A2: 27 words of the glue, theta functions of E6 and A2"""
    def __init__(self, s):
        self.s, self.mother = s, False
        F2 = np.linalg.pinv(T.E.comp("A2")[1]) @ np.array([[np.sqrt(2), 0], [-np.sqrt(.5), np.sqrt(1.5)]])
        F6 = L20.frame6(T.E.comp("E6")[1], B.short("E6", 1, np.zeros(9)))
        self.FL = np.zeros((33, 22))
        for i in range(3):
            self.FL[9 * i:9 * i + 9, 6 * i:6 * i + 6] = F6
        self.FL[27:30, 18:20], self.FL[30:33, 20:22] = F2, F2
        self.V = s.v @ self.FL
        assert abs(self.V @ self.V - s.V2) < 1e-6
        _, _, e6, c6, r6 = L20.T10.lat()
        S = L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))
        self.SR, self.FR = S, L20.frame6(S, e6[c6 == 1])
        self.x = np.linalg.solve(S, np.ones(6)) / 6
        self.X = self.x @ self.FR
        self.v, self.f = np.array([0, 1, 1, -2]) / 6, np.array([1., 0, 0, 0])

    def a2(self, th, g, sh, be, p):
        """class g of A2*: x = (m / sqrt 2, n sqrt(3/2)), n in Z - g/3, m = g + n + g/3 mod 2"""
        r, q, out = np.sqrt(.5), np.sqrt(1.5), 0
        for hf in (0, 1):
            out = out + th((g + hf) * r + sh[0], be[0], p[0], 2 * r) * th((hf - g / 3) * q + sh[1], be[1], p[1], 2 * q)
        return out

    def phase(self, aa, k):
        return k * (aa / 2 * (self.x @ self.x + self.v @ self.v) - aa * self.s.V2 / 2) + (k % 2) * (aa % 2) / 2

    def lefts(self, lt, p):
        """{(a, k, class of the right E6): sum}"""
        out = {}
        for a, k in itertools.product(range(6), range(6)):
            aa = a if a < 4 else a - 6
            sh, be, w, memo = aa * self.V, k * self.V, np.exp(2j * PI * self.phase(aa, k)) / 6, {}
            for word, j in T.L.star:
                t = w
                for b, g in enumerate(word):
                    if (b, g) not in memo:
                        o = slice(6 * b, 6 * b + 6) if b < 3 else slice(2 * b + 12, 2 * b + 14)
                        memo[b, g] = (self.e6 if b < 3 else self.a2)(lt, g, sh[o], be[o], p[o])
                    t = t * memo[b, g]
                out[a, k, j] = out.get((a, k, j), 0) + t
        return out

    def rights(self, rt, Ps):
        out = {}
        for a, k in itertools.product(range(6), range(6)):
            aa = a if a < 4 else a - 6
            sR, sv, bR, bv = aa * self.X, aa * self.v + (a % 2) * self.f, -k * self.X, -k * self.v - (k % 2) * self.f
            for g in range(3):
                out[a, k, g] = sum(w * self.e6(rt, g, sR, bR, P[:6]) * self.so8(rt, sv, bv, P[6:]) for P, w in Ps)
        return out

    def total(self, tau, z, p, Ps):
        A, R = self.lefts(L20.Theta(tau, z), p), self.rights(L20.Theta(-tau.conj(), -z.conj()), Ps)
        return sum(A[q] * R[q] for q in A)


def loop(*which):
    A = load()
    for i in which:
        s = One(A[int(i)])
        S = Loop(s)
        t = .23 + 1.07j
        z = L20.Zfun(S, [t, t + 1, -1 / t, .11 + 1.3j])
        n = [len(s.out[q][0]) for q in "fsv"]
        print("string", i, "Z(t), Z(t + 1), Z(-1/t):", np.round(z[:3], 7), "other point", np.round(z[3], 6), "| bosons - fermions", n[1] + 2 * (n[2] + 22) + 4 - 2 * n[0], flush=True)
        x = (np.arange(24) + .5) / 24 - .5
        av = [(L20.Zfun(S, x + 1j * y) * y).mean() for y in (2., 3., 4.)]
        print("   tau2 x average of Z at 2, 3, 4:", np.round(av, 5))
        W, w = L20.points()
        I = (L20.Zfun(S, W) * w).sum().real
        print("   I up to 4:", round(I, 5), "with the tail", round(I + av[-1].real / 32, 5), "| V / M_s^4", round(-(I + av[-1].real / 32) / 2 / (2 * PI)**4, 5), flush=True)


def masses(i, only="", n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="3", seconds="110"):
    """exact one-loop masses of the multiplets, one of each conjugate pair, beside the rule; kept in masses_I.pkl"""
    s = One(load()[int(i)])
    S, Q, t0 = Loop(s), Rule(s), time.time()
    _, r6, cur = L20.current()
    p = s.out["s"][0]
    R = np.c_[s.out["s"][1][:, :6] / 6 @ np.linalg.inv(S.SR).T, np.zeros(len(p)), s.out["s"][1][:, 6:] / 6]
    _, comp = connected_components(Q.root)
    G = L20.Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    lt, rt = L20.Theta(G.tau, G.z), L20.Theta(-G.tau.conj(), -G.z.conj())
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    try:
        D = pickle.load(open(DIR + f"masses_{i}.pkl", "rb"))
    except FileNotFoundError:
        D = {}
    todo = [int(x) for x in only.split(",")] if only else [np.flatnonzero(comp == c)[0] for c in sorted(set(comp)) if c <= comp[Q.conj[np.flatnonzero(comp == c)[0]]]]
    todo.sort(key=lambda a: tuple(np.round(R[a], 4)))
    last = None
    ch = np.round(2 * p @ s.sel.T).astype(int)
    for a in todo:
        if comp[a] in D or comp[Q.conj[a]] in D:
            continue
        if time.time() - t0 > float(seconds):
            print("CLOCK, left", sum(comp[x] not in D and comp[Q.conj[x]] not in D for x in todo))
            break
        k = tuple(np.round(R[a], 4))
        if k != last:
            Ps, _ = L20.picture(R[a, :6], R[a, 6:], r6, cur, S.x)
            rt.memo.clear()
            tab, last = [S.rights(rt, [(fr(P), w) for P, w in Ps]), S.rights(rt, [(fr(R[a]), 1.)])], k
        lt.memo.clear()
        A = S.lefts(lt, p[a] @ S.FL)
        m, c, *_ = G.total(*[sum(A[q] * X[q] for q in A) for X in tab])
        m2 = -(m + c).real / (128 * PI**4)
        D[comp[a]] = m2
        pickle.dump(D, open(DIR + f"masses_{i}.pkl", "wb"))
        v = np.flatnonzero(comp == comp[a])
        print(a, "box", int(s.out["s"][2][a, 0]), "size", len(v), "hand", int(Q.hand[a]), "ours", ch[v].any(0).astype(int).tolist(), "| exact", round(m2, 5), "rule", round(float(Q.mass(a)[0]), 5), "| pole", f"{G.c:.0e}", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
