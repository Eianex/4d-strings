# ruff: noqa: E501, E731, E741, N803, N806
"""build-exact24: exact one-loop masses of the strings of build-freeweak, one operation of order twelve in N(E6^4) minus an SU(3) (report build-exact24.md)
The sum is the one of build_exact73.py; only the left lattice changes: blocks E6, E6, E6, SU(3), SU(3) and 27 glue words.
NUM = number in data/build_freeweak_strings.txt; env FW = working folder of build_freeweak.py with exact_0_1.pkl

invariance NUM          : Z(t), Z(t + 1), Z(-1/t) of the string and of its mother t^2
exact NUM IDS GRID..    : exact masses, IDS = scalars or all; appended to FW/exact24_NUM.txt (already done ones are skipped)
mother NUM IDS          : the same in the mother string t^2: zero, except for the anomalous charge
table NUM               : exact against rule by kind, odd scalars, and the lowest multiplets
after NUM I,J,..      : what one group leaves, and another charge with three families (build_readafter.py, branch build-nosusytop)
close NUM SECONDS       : steepest group of each kind by an integer program (that of build_thirteen.close), masses by the rule and exact
inside NUM I,J,..     : our forces inside a larger force left by the group, counted again from the spectrum
again NUM CLOSE F,.. : the two groups with masses of other grids
"""
import collections
import os
import sys
import time

import build_exact73 as E73
import build_freeweak as F
import build_loop20 as L20
import numpy as np
from scipy.sparse.csgraph import connected_components

T12 = F.rule12()
T, C, PI = F.T, collections.Counter, np.pi
R2, R6 = np.sqrt(2), np.sqrt(6)


class Theta(L20.Theta):
    """the same one-dimensional sums; the exponentials of one shift and one insertion are made once and then combined for every phase"""
    def __init__(self, t, z):
        super().__init__(t, z)
        self.base = {}

    def clear(self):
        self.memo.clear()
        self.base.clear()

    def __call__(self, al, be, p, step=1.):
        al = al - step * np.floor(al / step + 1e-9)
        b = round(al * 720720), round(p * 720720), step
        k = b, round(be * 720720)
        if k not in self.memo:
            if b not in self.base:
                m, c = int(5 / step) + 2, -(p * self.iz / self.im)
                x = al + step * np.arange(np.floor((c.min() - al) / step) - m, np.ceil((c.max() - al) / step) + m + 1)
                self.base[b] = x, np.exp(1j * PI * (x * x)[:, None] * self.t + 2j * PI * (p * x)[:, None] * self.z)
            x, M = self.base[b]
            self.memo[k] = np.exp(2j * PI * be * x) @ M
        return self.memo[k]


def get(num):
    s, o, _ = F.string(*F.read()[int(num)])
    F.relabel(s, o)
    return s


def frame3():
    """SU(3) block: coordinates in which class g is (sqrt 2 (n + h), sqrt 6 (m + h - g/3)), h = 0 or 1/2"""
    a, t = T.E.comp("A2")[1], np.array([[R2, 0], [-R2 / 2, R6 / 2]])
    for s in (a, a[::-1]):
        f = np.linalg.pinv(s) @ t
        x = T.B.short("A2", 1, np.zeros(3)) @ f
        g = 3 * (x[:, 0] / R2 - x[:, 1] / R6)
        if (np.abs((g - 1) / 3 - np.round((g - 1) / 3)) < 1e-6).all():
            return f
    raise ValueError


def su3(th, g, sh, be, p):
    return sum(th(R2 * h + sh[0], be[0], p[0], R2) * th(R6 * (h - g / 3) + sh[1], be[1], p[1], R6) for h in (0, .5))


class Loop(E73.Loop):
    def __init__(self, s, step=1):
        self.s, self.step, self.N, self.over = s, step, 12 // step, 1
        F6 = L20.frame6(T.E.comp("E6")[1], T.B.short("E6", 1, np.zeros(9)))
        self.FL, self.at = np.zeros((33, 22)), []
        n = 0
        for ty, o in zip(T.TYPES, T.OFF, strict=False):
            f = F6 if ty == "E6" else frame3()
            self.FL[o:o + f.shape[0], n:n + f.shape[1]] = f
            self.at.append(slice(n, n + f.shape[1]))
            n += f.shape[1]
        assert n == 22
        self.V = s.v @ self.FL
        assert abs(self.V @ self.V - s.V2) < 1e-6
        _, _, e6, c6, r6 = L20.T10.lat()
        self.SR = S = L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))
        self.FR = L20.frame6(S, e6[c6 == 1])
        self.x = np.linalg.solve(S, np.ones(6)) / 12
        self.X, self.v = self.x @ self.FR, np.array([1, 1 / 12, 7 / 12, -8 / 12])
        self.r2 = self.x @ self.x + self.v @ self.v

    def e6s(self, th, sh, be, p):
        """build_loop20.Loop.e6 for the three classes at once: the five coordinates of D5 are shared"""
        out, r3, y = [0, 0, 0], np.sqrt(3), sh[5] * np.sqrt(3)
        for hf in (0, .5):
            for ep in (0, 1):
                t = np.exp(-1j * PI * ep * (sh[:5].sum() + y)) / 2 * (1 if hf == 0 else (-1)**ep)
                for i in range(5):
                    t = t * th(sh[i] + hf, be[i] + ep / 2, p[i])
                for g in range(3):
                    out[g] = out[g] + t * th(((g if hf == 0 else (g + 1.5) % 3) + y) / r3, be[5] + ep * r3 / 2, p[5], r3)
        return out

    def rights(self, rt, Ps):
        out = {}
        for a, aa, k in self.pairs():
            q = [0, 0, 0]
            for P, w in Ps:
                h = w * self.so8(rt, aa * self.v, -k * self.v, P[6:])
                for g, x in enumerate(self.e6s(rt, aa * self.X, -k * self.X, P[:6])):
                    q[g] = q[g] + h * x
            for g in range(3):
                out[a, k, g] = q[g]
        return out

    def lefts(self, lt, p):
        out, memo = {}, {}

        def block(b, aa, k):
            sh, be = aa * self.V[self.at[b]], k * self.V[self.at[b]]
            key = b, tuple(np.round(sh * 1e6)), tuple(np.round(be * 1e6))
            if key not in memo:
                memo[key] = self.e6s(lt, sh, be, p[self.at[b]]) if T.TYPES[b] == "E6" else [su3(lt, g, sh, be, p[self.at[b]]) for g in range(3)]
            return memo[key]
        for a, aa, k in self.pairs():
            w = np.exp(2j * PI * k * aa * (self.r2 - self.s.V2) / 2) / self.N
            B = [block(b, aa, k) for b in range(5)]
            pair = {(x, y): B[3][x] * B[4][y] for x in range(3) for y in range(3)}
            three, sums = {}, collections.defaultdict(lambda: collections.defaultdict(int))
            for c, j in T.L.star:
                sums[j][c[:3]] = sums[j][c[:3]] + pair[c[3:]]
            for j, q in sums.items():
                t = 0
                for c, x in q.items():
                    if c not in three:
                        three[c] = B[0][c[0]] * B[1][c[1]] * B[2][c[2]]
                    t = t + three[c] * x
                out[a, k, j] = w * t
        return out


def invariance(num):
    s = get(num)
    n, t = [len(s.out[q][0]) for q in "fsv"], .23 + 1.07j
    for step in (1, 2):
        S = Loop(s, step)
        z = L20.Zfun(S, [t, t + 1, -1 / t])
        x = (np.arange(12) + .5) / 12 - .5
        av = [(L20.Zfun(S, x + 1j * y) * y).mean().real for y in (2., 3.)]
        print(num, "string" if step == 1 else "mother t^2", "Z(t), Z(t + 1), Z(-1/t)", [f"{q:.6f}" for q in z], "| tau2 x average at 2, 3", np.round(av, 4), "| bosons - fermions of the string", n[1] + 2 * (n[2] + 22) + 4 - 2 * n[0], flush=True)


def path(num):
    return F.DIR + f"exact24_{num}.txt"


def done(num):
    f = path(num)
    return {int(l.split()[1]): float(l.split("| exact")[1].split()[0]) for l in open(f)} if os.path.exists(f) else {}


def exact(num, ids="all", limit="100", n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="2.8", d="2e-3", mother=""):
    s, t0, last = get(num), time.time(), None
    Q, S = T12.Rule12(s), Loop(s, 2 if mother else 1)
    G = L20.Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    if float(d) != G.d:
        e, G.d = float(d) / G.d, float(d)
        z = G.z.reshape(-1, G.n)
        z[:, 1:4] *= e
        G.z = z.ravel()
    lt, rt = Theta(G.tau, G.z), Theta(-G.tau.conj(), -G.z.conj())
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    tr = s.out["f"][0].sum(0)
    _, comp = connected_components(Q.root)
    todo = sorted({min(comp[i], comp[Q.conj[i]]) for i in range(len(comp))}) if ids == "all" else [comp[int(x)] for x in ids.split(",")]
    have = done(num) if ids == "all" else {}
    had = {min(comp[i], comp[Q.conj[i]]) for i in have}
    todo = sorted((int(np.flatnonzero(comp == c)[0]) for c in todo if c not in had), key=lambda a: tuple(Q.r[a].tolist()))
    for n, a in enumerate(todo):
        if time.time() - t0 > float(limit):
            print("left", len(todo) - n, flush=True)
            return
        k = tuple(Q.r[a].tolist())
        if k != last:
            (P, w), v = Q.picture(a), Q.vec(a)
            rt.clear()
            tab, last = [S.rights(rt, [(fr(q), x) for q, x in zip(P, w, strict=True)]), S.rights(rt, [(fr(v), 1.)])], k
        lt.clear()
        A = S.lefts(lt, Q.p[a] @ S.FL)
        m, c, *_ = G.total(*[sum(A[q] * X[q] for q in A) for X in tab])
        row = f"{num} {a} box {int(Q.sec[a][0])} | exact {-(m + c).real / (128 * PI**4):.6f} rule {E73.U * sum(E73.parts(Q, a)):.5f} | p . sum p of fermions {float(Q.p[a] @ tr):.3f} | pole {G.c:.0e} grid {n1} {n2} {nx} {ny} {NX} {NY} {tail} {d}"
        print("MOTHER" if mother else "", row, "|", round(time.time() - t0, 1), "s", flush=True)
        if ids == "all":
            with open(path(num), "a") as h:
                h.write(row + "\n")
    print("left 0")


def mother(num, ids):
    exact(num, ids, mother="1")


def load(num, rule=False):
    s = get(num)
    Q = T12.Rule12(s)
    m, comp = T12.O.rule_masses(s, Q)
    e, got = m.copy(), np.zeros(len(m), bool)
    for i, x in ({} if rule else done(num)).items():
        same = (comp == comp[i]) | (comp == comp[Q.conj[i]])
        e[same], got[same] = x, True
    return s, Q, m, e, got, comp


def feels(s, Q):
    """what each scalar multiplet feels of our three forces: colour, weak, electric (charge only), hidden (only hidden non-abelian forces), neutral; by component: our, ours"""
    S = np.round(2 * Q.p @ s.sel.T).astype(int)
    own = [r for _, r, w in s.raw if w == T.where(s.sel[:1])]
    hid = np.vstack([r for _, r, w in s.raw if w != T.where(s.sel[:1])])
    a, b, x, c = s.sel
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    col, weak = np.zeros(len(S), bool), np.zeros(len(S), bool)
    for r in own:
        on = np.abs(Q.p @ r.T).max(1) > 1e-6
        if np.abs(r @ np.array([a, b]).T).max() > 1e-6:
            col |= on
        else:
            weak |= on
    Y = np.round(6 * Q.p @ y).astype(int)
    h = np.abs(Q.p @ hid.T).max(1) > 1e-6
    k = np.where(col & weak, "colour and weak", np.where(col, "colour", np.where(weak, "weak", np.where(Y != 0, "electric", np.where(h, "hidden", "neutral")))))
    return k, Y, S


def table(num):
    s, Q, m, e, got, comp = load(num)
    k, Y, _ = feels(s, Q)
    print(num, "multiplets with exact mass: scalars", int(got.sum()), "of", len(m), "| exact - rule: root mean square", round(float(np.sqrt(((e - m)[got]**2).mean())), 4), "largest", round(float(np.abs(e - m)[got].max()), 4))
    odd = Q.hand == 0
    for w in ("neutral", "hidden", "electric", "weak", "colour", "colour and weak"):
        for o in (False, True):
            v = np.flatnonzero((k == w) & (odd == o))
            if len(v):
                r = sorted({(round(float(e[i]), 4), round(float(m[i]), 4), int(Q.sec[i][0]), abs(int(Y[i])), int(min(comp[i], comp[Q.conj[i]]))) for i in v if comp[i] <= comp[Q.conj[i]]})
                print(f"  {'odd ' if o else ''}{w:16s} multiplets {len(r)} negative {sum(x[0] < 0 for x in r)} | (exact, rule, box, |6Y|, multiplet)", r[:6])


def close(num, limit="25", which="anything,ours,colour,weak,electric,no colour,neutral"):
    from scipy.optimize import Bounds, LinearConstraint, milp
    s, Q, m, e, got, comp = load(num)
    k, _, S = feels(s, Q)
    g = np.flatnonzero(Q.hand == 6)
    n = len(g)
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    I, J = np.nonzero(np.triu(bad, 1))
    X = np.zeros((len(I), 2 * n))
    X[np.arange(len(I)), n + I] = X[np.arange(len(I)), n + J] = 1
    u, sv, vt = np.linalg.svd(Q.p[g], full_matrices=False)
    P = Q.p[g] @ vt[:(sv > 1e-8).sum()].T
    zero, col, weak = (S[g] == 0).all(1), S[g][:, :2].any(1), S[g][:, 3] != 0
    need = {"ours": ~zero, "colour": col, "weak": weak, "electric": ~zero & ~col & ~weak}
    for name, mu in (("rule", m[g]), ("exact", e[g])):
        if name == "exact" and not got.all():
            print(num, "exact masses missing", int((~got).sum()))
        for w in which.split(","):
            t0, up = time.time(), np.ones(2 * n)
            if w == "neutral":
                up[:n][~zero] = 0
            if w == "no colour":
                up[:n][col] = 0
            con = [LinearConstraint(np.c_[P.T, 0 * P.T], 0, 0), LinearConstraint(np.r_[np.ones(n), np.zeros(n)][None], 1, 1), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(X, -np.inf, 1)]
            if w in need:
                con.append(LinearConstraint(np.r_[need[w].astype(float), np.zeros(n)][None], .2, np.inf))
            r = milp(np.r_[mu, np.zeros(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, up), options=dict(time_limit=float(limit)))
            if r.x is None:
                print(num, name, f"{w:10s} none", r.message, flush=True)
                continue
            on = np.flatnonzero(r.x[:n] > 1e-6)
            print(num, name, f"{w:10s} value {r.fun:+.5f} bound {r.mip_dual_bound:+.5f}", "|", [(str(k[g[i]]) + ("" if zero[i] else "*"), int(g[i]), int(Q.sec[g[i]][0]), round(float(r.x[i]), 3), round(float(mu[i]), 4)) for i in on], round(time.time() - t0), "s", flush=True)


def after(num, *groups):
    """forces left by a group of fields (indices I,J,..) and every charge Y' with three families in them (linear problem of build_readafter.py)"""
    import build_readafter as RA
    s, Q, m, e, got, comp = load(num)
    print("STRING", num, flush=True)
    RA.show(s, "origin", RA.places(s))
    for g in groups:
        on = [int(x) for x in g.split(",")]
        print("  group", g, "| charges of the group have rank", np.linalg.matrix_rank(Q.p[on], 1e-6))
        RA.show(s, "after", RA.places(s, Q.p[on]))


def again(num, closed, *files):
    """the winning and the neutral group of a close output with the masses of other grids (files = outputs of exact with chosen scalars)"""
    import ast
    _, Q, _, e, _, comp = load(num)
    G = {w: ast.literal_eval(l.split(" | ")[1].rsplit("]", 1)[0] + "]") for l in open(closed) if " exact " in l for w in ("anything", "neutral") if w in l.split("value")[0]}
    for f in (None, *files):
        m, got = e.copy(), np.ones(len(e), bool)
        if f:
            got[:] = False
            for l in open(f):
                if "| exact" in l and "MOTHER" not in l:
                    i = int(l.split()[1])
                    v = (comp == comp[i]) | (comp == comp[Q.conj[i]])
                    m[v], got[v] = float(l.split("| exact")[1].split()[0]), True
        v = {w: sum(x[3] * m[x[1]] for x in g) / sum(x[3] for x in g) for w, g in G.items()}
        print(num, os.path.basename(f) if f else "table", "| all there", all(got[x[1]] for g in G.values() for x in g), "| winner", round(v["anything"], 5), "neutral", round(v["neutral"], 5), "gap", round(v["neutral"] - v["anything"], 5), "| largest change of one mass", round(max(abs(m[x[1]] - e[x[1]]) for g in G.values() for x in g), 5), flush=True)


def multiplets(W, R, H):
    """weights W with right labels R gathered in multiplets of the roots H: list of index arrays; components of one multiplet differ by roots and share the rest of the weight"""
    P = np.linalg.pinv(H) @ H
    out = []
    rest, key = np.round(72 * (W - W @ P)).astype(int), {}
    for i, x in enumerate(map(tuple, np.c_[rest, R].tolist())):
        key.setdefault(x, []).append(i)
    HH = {tuple(x) for x in np.round(72 * H).astype(int)}
    for v in key.values():
        v, w = np.array(v), np.round(72 * W[v]).astype(int)
        A = np.array([[tuple(x - y) in HH for y in w] for x in w])
        _, c = connected_components(A)
        for j in range(c.max() + 1):
            u = v[c == j]
            # equal weights = several copies of the multiplet
            m = C(map(tuple, np.round(72 * W[u]).astype(int).tolist()))
            out.append((u, min(m.values())))
    return out


def inside(num, group, colour="A5", weak="A2"):
    """our forces inside a larger force that survives the group: independent count, without the code that found Y'.  Families, every charge, multiplets of what survives, and the scalars that could break the larger force to ours"""
    import build_readafter as RA
    s, Q, m, e, got, _ = load(num)
    on = Q.p[[int(x) for x in group.split(",")]]
    res, forces, _ = RA.places(s, on)
    H = np.array(s.roots)
    H = H[np.abs(H @ on.T).max(1) < 1e-6]
    F_ = RA.simple(H)
    f, tr = s.out["f"][0], s.out["f"][0].sum(0)
    print("STRING", num, "forces after the group", forces)
    for nc, nw, _, q, z in res:
        if (nc, nw) != (colour, weak) or z is None:
            continue
        a, b, c, P = z
        for y, B in P.sol:
            sg = np.sign(q)
            big = next(x for x in F_ if np.abs(x @ a).max() > 1e-6)
            print(" net (3,2)", q, "| free directions of Y", len(B), "| k_Y", round(2 * y @ y, 4), "| Y . fields that are on", np.abs(on @ y).max().round(6), "| Y . trace", round(float(abs(y @ tr)), 6), "| Y along the larger force", round(float(np.linalg.norm(y @ np.linalg.pinv(big) @ big)**2 / (y @ y)), 4), "| a, b, c inside it", all(np.abs(x - x @ np.linalg.pinv(big) @ big).max() < 1e-6 for x in (a, b, c)))
            n = np.round(f @ np.array([a, b, c]).T).astype(int)
            top = (n >= 0).all(1)
            net = C()
            for (i, j, k), h in zip(n[top].tolist(), f[top] @ y, strict=True):
                net[i, j, k, round(float(h), 4)] += 1
            left = {}
            for (i, j, k, h), x in net.items():
                left[i, j, k, h] = x - net.get((j, i, k, round(-h, 4)), 0)
            print(" net left-handed content (colour labels, 2 T3, Y):", {k: v for k, v in sorted(left.items()) if v > 0})
            tri = (a + 2 * b) / 3
            for k in "fs":
                p = s.out[k][0]
                el = p @ y + p @ c / 2
                ok = [np.abs(x - np.round(x)) < 1e-4 for x in (el + p @ tri, el - p @ tri)]
                print(" ", dict(f="fermions", s="scalars")[k], len(p), "| charge + or - colour third is whole:", [int(x.sum()) for x in ok], "| electric charges of the colourless ones", dict(C(np.round(np.abs(el[np.abs(p @ np.array([a, b]).T).max(1) < 1e-6]), 3).tolist())))
            for k in "fs":
                p, L = s.out[k][0], C()
                for u, x in multiplets(p, np.round(12 * s.out[k][1]).astype(int), H):
                    w = p[u]
                    dims = tuple(len({tuple(np.round(72 * v @ np.linalg.pinv(r) @ r).astype(int)) for v in w}) for r in [big, *[r for r in F_ if r is not big]])
                    L[dims, x] += 1
                print(" ", dict(f="fermions", s="scalars")[k], "under", RA.name(big), [RA.name(r) for r in F_ if r is not big], "(dimensions, copies): number", dict(L))
            p = Q.p
            br = np.flatnonzero((np.abs(p @ np.array([a, b, c, y]).T).max(1) < 1e-6) & (np.abs(p @ big.T).max(1) > 1e-6))
            mu = C()
            for u, _ in multiplets(p, Q.r, H):
                v = [i for i in u if i in set(br.tolist())]
                if v:
                    d = len({tuple(np.round(72 * p[i] @ np.linalg.pinv(big) @ big).astype(int)) for i in u})
                    mu[d, round(float(e[v[0]]), 4), "odd" if Q.hand[v[0]] == 0 else "ordinary"] += 1
            print("  scalars that are neutral for our forces and not for", RA.name(big), "(dimension, exact mass^2 at the origin, kind): number", dict(sorted(mu.items(), key=str)), "| trace sign", sg, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
