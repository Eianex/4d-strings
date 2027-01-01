# ruff: noqa: E501, E731, E741, N803, N806
"""build-exact73: one-loop masses of string 73 (one generator t of order twelve, turn (1,7,4)/12), by the rule and exact (report build-exact73.md)

Needs build_onetest12.py, build_onetest.py, build_whofirst.py (branch build-nosusytop, af55ecc9) and build_twelve.py, build_oneturn.py with its list as local/onetest/twelve_strings.txt (branch build-excess)
rule NAME           : ordinary and odd part of the rule for the scalars that join Q, u, e of box 0, and for every multiplet by kind
invariance NAME     : modular invariance and massless count of the sum over twelve boxes, string and mother t^2
swap NAME           : is there a Weyl element with w(m V) = V mod the lattice, m = 5, 7, 11 (t^m makes the same group), and what it does to colour and weak
groups NAME FILE... : lowest charge-zero groups with the rule and with the exact masses read from the outputs of exact (later files win)
exact NAME IDS GRID : exact masses; IDS = scalars; GRID = n1 n2 nx ny NX NY cut-off step; mother=1 keeps the even powers of t
"""
import collections
import itertools
import sys
import time

import build_loop20 as L20
import build_onetest12 as T12
import numpy as np
from build_choose import U
from scipy.sparse.csgraph import connected_components

C, PI = collections.Counter, np.pi


def light(s):
    """{(plane, names): (w, label)} of the scalars made by two left-handed Q, u, e of box 0"""
    a, b, x, c = s.sel
    f, lab, sec = s.out["f"]
    l = np.round(2 * f @ s.sel.T).astype(int) // 2
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    Y, tri, weak = np.round(6 * f @ y).astype(int), (l[:, 0] - l[:, 1]) % 3, np.round(f @ c).astype(int) != 0
    kind = {}
    for g, t in itertools.product((1, -1), (1, -1)):
        k = {(t * 1 % 3, True, g): "Q", (t * 2 % 3, False, -4 * g): "u", (0, False, 6 * g): "e"}
        n = [k.get((int(p), bool(q), int(r)), "") for p, q, r in zip(tri, weak, Y, strict=True)]
        if not kind or C(n)["Q"] > C(kind.values())["Q"]:
            kind = dict(enumerate(n))
    on = [i for i in kind if kind[i] and sec[i, 0] == 0]
    pl = {i: int(np.argmax([abs(lab[i, 6 + q] - np.median(lab[i, 6:])) for q in range(3)])) + 1 for i in on}
    w, out = np.round(72 * f).astype(int), collections.defaultdict(set)
    for i, j in itertools.combinations(on, 2):
        if abs(f[i] @ f[j] + 1) < 1e-6 and pl[i] != pl[j]:
            out[tuple(w[i] + w[j]), tuple(lab[i] + lab[j])].add(" ".join(sorted((kind[i] + str(pl[i]), kind[j] + str(pl[j])))))
    return out


def parts(Q, i):
    """ordinary and odd part, in units 1 / 48 pi^2"""
    a, b = Q.scalars(i)
    return float(a + 1.5 * Q.C[i] - 2 * Q.F[i]), float(b)


def named(s, Q):
    """{name: one scalar}"""
    at = {tuple(w) + tuple(r): i for i, (w, r) in enumerate(zip(Q.w.tolist(), Q.r.tolist(), strict=True))}
    out = collections.defaultdict(list)
    for (w, r), v in light(s).items():
        i = at.get(tuple(w) + tuple(r))
        if i is not None:
            out[" + ".join(sorted(v))].append(i)
    return out


def rule(name):
    s = T12.string(name)
    Q = T12.Rule12(s)
    _, comp = connected_components(Q.root)
    print(name, "| scalars of box 0 that join Q, u, e: ordinary part, odd part, total (1 / 48 pi^2), mass^2")
    for k, v in sorted(named(s, Q).items()):
        for c in sorted({comp[i] for i in v}):
            i = next(x for x in v if comp[x] == c)
            o, z = parts(Q, i)
            print(f"    {k:40s} id {i} size {(comp == c).sum()} plane {int(np.argmax(np.abs(Q.r[i, 6:]))) + 1} | {o:.3f} {z:.3f} {o + z:.3f} | {U * (o + z):.4f}", flush=True)
    ch = np.round(2 * Q.p @ s.sel.T).astype(int)
    tab = collections.defaultdict(list)
    for c in sorted(set(comp)):
        v = np.flatnonzero(comp == c)
        if c <= comp[Q.conj[v[0]]]:
            o, z = parts(Q, v[0])
            kind = ("odd " if Q.hand[v[0]] == 0 else "") + ("colour " if ch[v][:, :2].any() else "") + ("weak" if ch[v][:, 3].any() else "")
            tab[kind or "neither", int(min(Q.sec[v[0]][0], 12 - Q.sec[v[0]][0]))].append((round(o + z, 2), round(o, 2), round(z, 2), len(v), int(v[0])))
    print("every multiplet: (total, ordinary part, odd part, size, id)")
    for k, v in sorted(tab.items()):
        print("   ", k, sorted(v))


class Loop(L20.Loop):
    """one-loop sum of a string of one generator on E8 + E8 + E6, N boxes; step 2 = only the even powers (the mother t^2, with superpartners)"""
    def __init__(self, s, step=1):
        self.s, self.step, self.N, self.over = s, step, 12 // step, 1
        F8, F6 = L20.frame8(), L20.frame6(T12.T.E.comp("E6")[1], T12.T.B.short("E6", 1, np.zeros(9)))
        self.FL = np.zeros((33, 22))
        self.FL[0:12, :8], self.FL[12:24, 8:16], self.FL[24:, 16:] = F8, F8, F6
        self.V = s.v @ self.FL
        assert abs(self.V @ self.V - s.V2) < 1e-6
        _, _, e6, c6, r6 = L20.T10.lat()
        self.SR = S = L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))
        self.FR = L20.frame6(S, e6[c6 == 1])
        self.x = np.linalg.solve(S, np.ones(6)) / 12
        self.X, self.v = self.x @ self.FR, np.array([1, 1 / 12, 7 / 12, -8 / 12])
        self.r2 = self.x @ self.x + self.v @ self.v

    def pairs(self):
        return [(a, a if a <= 6 else a - 12, k) for a in range(0, 12, self.step) for k in range(0, 12, self.step)]

    def lefts(self, lt, p):
        out, memo = {}, {}

        def e8(o, sh, be):
            k = o, tuple(np.round(sh[o:o + 8] * 1e6)), tuple(np.round(be[o:o + 8] * 1e6))
            if k not in memo:
                memo[k] = self.e8(lt, sh[o:o + 8], be[o:o + 8], p[o:o + 8])
            return memo[k]
        for a, aa, k in self.pairs():
            sh, be = aa * self.V, k * self.V
            w = np.exp(2j * PI * k * aa * (self.r2 - self.s.V2) / 2) / self.N * e8(0, sh, be) * e8(8, sh, be)
            for g in range(3):
                out[a, k, g] = w * self.e6(lt, g, sh[16:], be[16:], p[16:])
        return out

    def rights(self, rt, Ps):
        return {(a, k, g): sum(w * self.e6(rt, g, aa * self.X, -k * self.X, P[:6]) * self.so8(rt, aa * self.v, -k * self.v, P[6:]) for P, w in Ps) for a, aa, k in self.pairs() for g in range(3)}

    def total(self, tau, z, p, Ps):
        A, R = self.lefts(L20.Theta(tau, z), p), self.rights(L20.Theta(-tau.conj(), -z.conj()), Ps)
        return sum(A[q] * R[q] for q in A)


def invariance(name):
    s = T12.string(name)
    n = [len(s.out[q][0]) for q in "fsv"]
    t = .23 + 1.07j
    for step in (1, 2):
        S = Loop(s, step)
        z = L20.Zfun(S, [t, t + 1, -1 / t])
        x = (np.arange(12) + .5) / 12 - .5
        av = [(L20.Zfun(S, x + 1j * y) * y).mean().real for y in (2., 3.)]
        print(name, "string" if step == 1 else "mother t^2", "Z(t), Z(t + 1), Z(-1/t)", [f"{q:.6f}" for q in z], "| tau2 x average at 2, 3", np.round(av, 4), "| bosons - fermions of the string", n[1] + 2 * (n[2] + 22) + 4 - 2 * n[0], flush=True)


def exact(name, ids, n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="2.8", d="2e-3", mother=""):
    s, t0 = T12.string(name), time.time()
    Q, S = T12.Rule12(s), Loop(s, 2 if mother else 1)
    G = L20.Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    if float(d) != G.d:
        e, G.d = float(d) / G.d, float(d)
        z = G.z.reshape(-1, G.n)
        z[:, 1:4] *= e
        G.z = z.ravel()
    lt, rt = L20.Theta(G.tau, G.z), L20.Theta(-G.tau.conj(), -G.z.conj())
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    tr = s.out["f"][0].sum(0)
    last = None
    if ids == "all":
        _, comp = connected_components(Q.root)
        ids = ",".join(str(int(np.flatnonzero(comp == c_)[0])) for c_ in sorted(set(comp)) if c_ <= comp[Q.conj[np.flatnonzero(comp == c_)[0]]])
    for a in sorted((int(x) for x in ids.split(",")), key=lambda a: tuple(Q.r[a].tolist())):
        k = tuple(Q.r[a].tolist())
        if k != last:
            (P, w), v = Q.picture(a), Q.vec(a)
            rt.memo.clear()
            tab, last = [S.rights(rt, [(fr(q), x) for q, x in zip(P, w, strict=True)]), S.rights(rt, [(fr(v), 1.)])], k
        lt.memo.clear()
        A = S.lefts(lt, Q.p[a] @ S.FL)
        m, c, *_ = G.total(*[sum(A[q] * X[q] for q in A) for X in tab])
        o, z = parts(Q, a)
        print(name, "MOTHER" if mother else "", a, "box", int(Q.sec[a][0]), "| exact", round(-(m + c).real / (128 * PI**4), 6), "rule", round(U * (o + z), 5), "| p . sum p of fermions", round(float(Q.p[a] @ tr), 3), "| pole", f"{G.c:.0e}", "grid", n1, n2, nx, ny, NX, NY, tail, d, "|", round(time.time() - t0), "s", flush=True)


def alcove(R, v):
    """point of the fundamental alcove equivalent to v (roots R), and the matrix of the reflections used"""
    h = np.random.default_rng(5).normal(size=R.shape[1])
    pos = R[R @ h > 0]
    top = pos[np.argmax(pos @ h)]
    key = {tuple(np.round(6 * p).astype(int)) for p in pos}
    simple = [p for p in pos if not any(tuple(np.round(6 * (p - q)).astype(int)) in key for q in pos)]
    M = np.eye(len(v))
    while True:
        for r, lim in [(p, 0.) for p in simple] + [(-top, -1.)]:
            if v @ r < lim - 1e-9:
                v = v - (v @ r - lim) * r
                M = M @ (np.eye(len(v)) - np.outer(r, r))
                break
        else:
            return v, M


def swap(name):
    s, off = T12.string(name), T12.T.OFF
    a, b, x, c = s.sel
    own = next(i for i in range(3) if np.abs(a[off[i]:off[i + 1]]).max() > 1e-6)
    for m in (5, 7, 11):
        res, W = [], None
        for i in range(3):
            o = slice(off[i], off[i + 1])
            R, v = T12.T.ROOT[i][:, o], s.v[o]
            (p, A), (q, B) = alcove(R, v), alcove(R, m * v)
            same = np.abs(p - q).max() < 1e-6
            res.append((T12.T.TYPES[i], bool(same)))
            if same and i == own:
                W = (B @ A.T).T                                              # rows: root y -> y W; carries m V to V
                d = (m * v) @ W.T - v
                assert np.abs(R @ d - np.round(R @ d)).max() < 1e-6
        print(name, "t ->", f"t^{m}", "planes (1, 7, 4) ->", tuple(m * z % 12 for z in (1, 7, 4)), "| V equivalent in each block", res, flush=True)
        if W is not None:
            o = slice(off[own], off[own + 1])
            for n, r, w in s.raw:
                if w == own + 1:
                    g = r[:, o] @ W.T
                    print("     ", n, "holds", "colour" if np.abs(r @ np.array([a, b]).T).max() > 1e-6 and np.abs(a - a @ np.linalg.pinv(r) @ r).max() < 1e-6 else "weak" if np.abs(r @ c).max() > 1e-6 else "-", "goes to", [n2 for n2, r2, w2 in s.raw if w2 == w and np.abs(r2[:, o] - r2[:, o] @ np.linalg.pinv(g) @ g).max() < 1e-6], "the same one", bool(np.abs(r[:, o] - r[:, o] @ np.linalg.pinv(g) @ g).max() < 1e-6))


def groups(name, *files):
    """as build_onetest12.first and bound, masses by the rule and then exact"""
    from build_whofirst import kinds, steepest
    s = T12.string(name)
    Q = T12.Rule12(s)
    m, comp = T12.O.rule_masses(s, Q)
    e, got = m.copy(), set()
    for f in files:
        for row in open(f):
            if "| exact" in row and "MOTHER" not in row:
                i, x = int(row.split()[1]), float(row.split("| exact")[1].split()[0])
                same = (comp == comp[i]) | (comp == comp[Q.conj[i]])
                e[same] = x
                got |= set(np.flatnonzero(same).tolist())
    d = (e - m)[sorted(got)]
    print(name, "scalars with exact mass", len(got), "of", len(m), "| exact - rule: root mean square", round(float(np.sqrt((d**2).mean())), 4), "largest", round(float(np.abs(d).max()), 4))
    for what, mu in (("RULE", m), ("EXACT", e)):
        V = T12.O.Small(s, Q, mu, 12)
        k, _ = kinds(V, Q)
        g, ok = Q.conj[V.F], np.ones(len(V.F), bool)
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        col, weak = V.S[:, :2].any(1), V.S[:, 3] != 0
        free = np.zeros_like(bad)
        for nm, al, need in (("neutral components", V.neutral, None), ("no colour", ~col, None), ("no weak force", ~weak, None), ("anything", ok, None), ("with colour", ok, col)):
            b, cut = steepest(V, bad, V.mu, al, need, most=80)
            lo, _ = steepest(V, free, V.mu, al, need)
            print(f"   {what} {nm:20s}", "found none" if b is None else f"found {b[0]:+.4f}", "(search cut)" if cut else "", "| cannot be below", None if lo is None else round(lo[0], 4), "|", [] if b is None else [("colour " if col[x] else "") + ("weak " if weak[x] else "") + f"{g[x]}:{V.mu[x]:+.3f}:{y:.2f}" for x, y in zip(b[1], b[2], strict=True)], flush=True)
    print("   least single masses, exact:", sorted({(round(float(e[v]), 4), int(comp[v])) for v in range(len(e))})[:12])


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
