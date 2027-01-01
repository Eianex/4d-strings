# ruff: noqa: E501, E731, E741, N803, N806
"""build-onesix: the strings of build-nolock with one more step T of order three, a shift of the left lattice (report build-onesix.md)

Sector (a, b, c, t): p in I* + aV + bW + cd + tT.  New phase t_T = p.T - t T^2/2 - a V.T - b W.T - c d.T - a e/3, and t_V gets + t e/3; 3T in the root lattice, 3 T^2 even, 6 V.T and 2 W.T whole.
both K NUM ON SMALL  : T = the rule of order three that the fields on and the breakers leave exact; the string divided by it
level K NUM           : which rules of order three can come from a step at all
known K NUM PATH      : the same for a list of points
"""
import collections
import itertools
import pickle
import sys

import build_nolock as B
import numpy as np
from build_nolock import (
    OFF,
    RT,
    C,
    D,
    Gate,
    L,
    Mother,
    NoSusy,
    Place,
    kernel,
    readings,
    short,
    whole,
)
from nosusy_z3_class import algebra
from sixth_susy_parity import coordinates


class Six:
    """string A (M, d, e1, e2) divided by T with torsion e"""
    def __init__(self, A, T, e=0, w=0):
        self.A, self.M, self.T, self.ep, self.ew = A, A.M, T, e, w
        self.Tb = [T[OFF[i]:OFF[i + 1]] for i in range(3)]
        self.T2, self.VT, self.WT, self.DT = T @ T, A.M.v @ T, A.M.W @ T, A.D @ T
        self.closes = bool(whole(3 * self.T2 / 2) and whole(6 * self.VT) and whole(2 * self.WT + 2 * w / 3))
        self.memo = {}

    def block(self, i, g, a, b, c, t):
        M = self.M
        s = a * M.vb[i] + b * M.wb[i] + c * self.A.d[i] + t * self.Tb[i]
        k = i, g, tuple(np.round(72 * s).astype(int))
        if k not in self.memo:
            self.memo[k] = short(B.TYPES[i], g, s)
        return self.memo[k]

    def join(self, a, b, c, t, cl, top):
        X = []
        for w, j in L.star:
            if j != cl:
                continue
            bl = [self.block(i, g, a, b, c, t) for i, g in enumerate(w)]
            n = [(x * x).sum(1) for x in bl]
            if any(not len(m) for m in n) or sum(m.min() for m in n) > top + 1e-5:
                continue
            I, J = np.nonzero(n[0][:, None] + n[1][None] < top - n[2].min() + 1e-5)
            nn = n[0][I] + n[1][J]
            for k in range(len(n[2])):
                s = np.flatnonzero(np.abs(nn + n[2][k] - top) < 1e-5)
                if len(s):
                    X.append(np.c_[bl[0][I[s]], bl[1][J[s]], np.repeat(bl[2][k][None], len(s), 0)])
        return np.vstack(X) if X else np.zeros((0, OFF[-1]))

    def phases(self, a, b, c, t, X, g, h):
        M, A = self.M, self.A
        q = np.c_[X[:, 0] * 0, X @ M.v, X @ M.W, X @ A.D]
        P = A.phases(a, b, c, q, g, h)
        P[:, 0] += t * self.ep / 3
        P[:, 1] += t * self.ew / 3
        return np.c_[P, X @ self.T - t * self.T2 / 2 - a * self.VT - b * self.WT - c * self.DT - a * self.ep / 3 - b * self.ew / 3]

    def bad(self):
        """(tachyon sector or None, number of gravitini)"""
        tach, n = None, 0
        for t, a, b in itertools.product(range(3), range(-2, 4), (0, 1)):
            for c in (0, 1):
                R = {(z[0], round(z[1] % 1, 6), round(z[2] % 1, 6), z[3]) for z in RT[1].get((a % 6, c), ())}
                memo = {}
                for cl, g, h, top in R:
                    if (cl, top) not in memo:
                        memo[cl, top] = self.join(a, b, c, t, cl, top)
                    X = memo[cl, top]
                    if len(X) and whole(self.phases(a, b, c, t, X, g, h)).all(1).any():
                        tach = tach or (a, b, c, t)
                X = self.join(a, b, c, t, 0, 0.)
                if len(X):
                    n += sum(int(whole(self.phases(a, b, c, t, X, x[2], x[3])).all(1).sum()) for x in RT[0][a % 6, c] if x[0] == "f" and x[1] == 0)
        return tach, n

    def spectrum(self):
        out = {"f": [], "s": [], "v": []}
        for (a, c), R in RT[0].items():
            aa = a if a < 4 else a - 6
            for b, t in itertools.product((0, 1) if self.M.W.any() else (0,), range(3)):
                memo = {}
                for (kind, cl, g, h, lab), m in C((x[0], x[1], round(x[2], 6), round(x[3], 6), x[4]) for x in R).items():
                    if cl not in memo:
                        memo[cl] = self.join(aa, b, c, t, cl, 2.)
                    X = memo[cl]
                    if len(X):
                        assert m == 1
                        out[kind] += [(x, lab, (a, b, c, t)) for x in X[whole(self.phases(aa, b, c, t, X, g, h)).all(1)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, OFF[-1]), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 4)) for k, v in out.items()}
        v = self.out["v"][0]
        self.roots = v[(v * v).sum(1) > 1.9]
        self.G = []
        for n, x in algebra(self.roots):
            on = [np.abs(x[:, a:b]).max() > 1e-6 for a, b in ((0, 12), (12, 24), (24, 33))]
            self.G.append((n, x, on.index(True) + 1 if sum(on) == 1 else 0))
        self.D = self.A.D
        return self


def load(k, num, which=0):
    """(string A, its place p, its gate g)"""
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    return s, p, Gate(p, 2).order()


class Rules:
    """rules of order three of a string (they keep SU(4) x SU(2) x SU(2) x SU(8)) as vectors u: charge of a state = 3 p.u mod 3"""
    def __init__(self, p, g, m=3):
        self.A = np.vstack([p.f, p.b])
        self.E, self.f = coordinates(self.A, g.all)
        self.K = kernel(self.f(g.all), len(self.E), m)
        self.Q = self.f(self.A) @ self.K.T % m
        self.dual = np.linalg.pinv(self.E).T                                # rows: dual basis


    def step(self, co, s):
        """class (3u)^2 mod 6 of the rule and, if it is 0, the step T = u with the torsions that make the charge of every state p.u"""
        u = (self.K.T @ np.array(co) % 3) @ self.dual / 3
        k = round(float(9 * u @ u)) % 6
        if k:
            return k, None
        x = Six(s, u)
        e, w = (next(e for e in range(3) if whole(y + e / 3)) for y in (x.VT, x.WT))
        x = Six(s, u, e, w)
        assert x.closes
        return 0, x


def table(s, p0, name):
    """multiplets of a string with the place of p0"""
    p = Place(s, p0.S)
    g = Gate(p, 2).order()
    f = C({g.name(l): len(v) for l, v in g.by.items()})
    b = C()
    for i in np.flatnonzero((p.b @ g.all.T > -1e-6).all(1)):
        b[g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())), int(np.sign(p.br[i, 6:].sum()))] += 1
    print(name, "| group", "+".join(sorted(f"{x}@{w}" for x, _, w in s.G)), "| fermions, scalars, vectors", [len(s.out[q][0]) for q in "fsv"])
    print("     fermions", dict(sorted(f.items())))
    print("     scalars ", {f"{n}{'-0+'[h + 1]}": v for (n, h), v in sorted(b.items())}, flush=True)
    return p, g, f, b


def charges(R, g, co):
    q, nm = R.Q @ np.array(co) % 3, collections.defaultdict(list)
    for l, v in g.by.items():
        nm[g.name(l)] += [int(q[i]) for i, _ in v]
    return nm


def anom(nm):
    """sum of charges times index for SU(4), modulo 3"""
    dim = {"(4,2,1;1)": 2, "(4b,2,1;1)": 2, "(4,1,2;1)": 2, "(4b,1,2;1)": 2, "(6,1,1;1)": 2, "(6,2,2;1)": 8}
    return sum(dim.get(n, 0) * sum(v) for n, v in nm.items()) % 3


def level(k, num):
    """every rule of order three: anomaly A for SU(4), and class of (3u)^2 mod 6 (a step of order three needs 0; u may move by the dual lattice of the charges)"""
    s, p, g = load(k, num)
    R = Rules(p, g)
    G = R.dual
    V, W = s.M.v, s.M.W
    print("string", k, num, "| free charges", len(R.K), "| dual lattice: norms times 3, mod 2, of its basis", C(np.round(3 * (G * G).sum(1) % 2, 3).tolist()), "| inside the root lattice", bool(whole(G @ B.B.R.T).all()), "| V, W products whole", bool(whole(6 * G @ V).all()), bool(whole(2 * G @ W).all()))
    n, seen = C(), C()
    co = np.array(list(np.ndindex(*(3,) * len(R.K))))[1:]
    U = (co @ R.K % 3) @ G
    sq = np.round((U * U).sum(1) % 6, 3)
    six, two = whole(2 * U @ V), whole(2 * U @ W / 3)
    w = np.zeros(len(p.f), int)
    for l, v in g.by.items():
        for i, _ in v:
            w[i] = {"(4,2,1;1)": 2, "(4b,2,1;1)": 2, "(4,1,2;1)": 2, "(4b,1,2;1)": 2, "(6,1,1;1)": 2, "(6,2,2;1)": 8}.get(g.name(l), 0)
    an = co @ (w @ R.Q[:len(p.f)] % 3) % 3
    half = co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1
    for x, v in C(zip(an[half].tolist(), sq[half].tolist(), six[half].tolist(), two[half].tolist(), strict=True)).items():
        n["A", x[0], "(3u)^2 mod 6", x[1], "products with V, W", x[2], x[3]] += v
    for q, v in sorted(n.items(), key=str):
        print("   ", v, q)
    # does the class change when u moves by the dual lattice?
    rng = np.random.default_rng(2)
    for i in rng.integers(0, len(co), 200):
        for z in rng.integers(-1, 2, (20, len(G))):
            x = U[i] + 3 * z @ G
            seen["same class" if abs(((x @ x - sq[i]) % 6 + 1e-6) % 6) < 1e-3 else "class changes"] += 1
    print("    moving u by the dual lattice:", dict(seen))


def light(nm):
    """charges left after pairing equal and opposite ones: F, Fc, (6,1,1), (1,2,2)"""
    out = {}
    for n, a, b in (("F", "(4b,2,1;1)", "(4,2,1;1)"), ("Fc", "(4,1,2;1)", "(4b,1,2;1)"), ("S6", "(6,1,1;1)", "(6,1,1;1)"), ("H", "(1,2,2;1)", "(1,2,2;1)")):
        x, y = C(nm.get(a, [])), C(-v % 3 for v in nm.get(b, []))
        out[n] = [q for q in range(3) for _ in range(max(0, x[q] - y[q]))]
    return out


def known(k, num, path):
    """class of the rule of every point of the list PATH (lines: name large N [fields] small [fields])"""
    import ast
    import re
    s, p, g = load(k, num)
    R = Rules(p, g)
    Qb = R.Q[len(p.f):]
    for z in open(path):
        m = re.search(r"(\S+) large \d+ (\[[^]]*\]) small (\[[^]]*\])", z)
        if not m or not m[1].startswith(f"{k}_"):
            continue
        on = ast.literal_eval(m[2])
        for c in kernel(Qb[on], len(R.K), 3):
            print(m[1], "fields", len(on), "| class (3u)^2 mod 6:", R.step(c, s)[0], "|", light(charges(R, g, c)), "breakers", (Qb[ast.literal_eval(m[3])] @ c % 3).tolist(), flush=True)


def sm(s, S, name, flip=1):
    """content read with the labels of our forces only (the step may cut SU(2)_R): net and total numbers of every kind, scalars by hand"""
    from build_nolock import KIND
    K = {k: 2 * np.array(v) for k, v in KIND.items()}
    lab = lambda P: np.round(2 * P @ S.T).astype(int)
    lf, lb = flip * lab(-s.out["f"][0]), flip * lab(-s.out["s"][0])
    h = -s.out["s"][1][:, 6:].sum(1)
    F = {k: (int((lf == v).all(1).sum()), int((lf == -v).all(1).sum())) for k, v in K.items()}
    Z = {k: tuple(int(((lb == v).all(1) & (np.sign(h) == q)).sum()) for q in (1, -1, 0)) for k, v in K.items()}
    print(name, "| group", "+".join(sorted(f"{x}@{w}" for x, _, w in s.G)), "| fermions, scalars, vectors", [len(s.out[q][0]) for q in "fsv"], "bosons - fermions", len(s.out["s"][0]) + 2 * (len(s.out["v"][0]) + (0 if len(s.out["v"][0]) != len(s.roots) else 22)) + 4 - 2 * len(s.out["f"][0]))
    print("     fermions (field, mirror)", F, "| net", {k: x - y for k, (x, y) in F.items()})
    print("     scalars (one hand, other hand, no hand)", Z, flush=True)
    return F, Z


def both(k, num, on, small):
    """the rule that stays exact below the breakers: T = u + t r / 3 with r the root of SU(2)_R; the string divided by T"""
    s, p, g = load(k, num)
    R = Rules(p, g)
    on, small = ([int(x) for x in z.split(",")] for z in (on, small))
    r = g.R[0]
    for co in kernel(R.Q[len(p.f):][on], len(R.K), 3):
        u = (R.K.T @ co % 3) @ R.dual / 3
        for j in (0, 1, 2):
            T = u + j * r / 3
            n = round(float(9 * T @ T)) % 6
            ok = bool(whole(p.b[on + small] @ T).all())
            print("rule", co.tolist(), "+", j, "/ 3 of 2 T3R | class", n, "| fields on and breakers neutral", ok, flush=True)
            if n or not ok:
                continue
            x = Six(s, T)
            x = Six(s, T, *(next(e for e in range(3) if whole(y + e / 3)) for y in (x.VT, x.WT)))
            print("   closes", x.closes, "| tachyon, gravitini", x.bad(), flush=True)
            x.spectrum()
            print("   anomaly", [round(y, 6) for y in B.anomaly(x)])
            x0 = p.S[2]
            y = [v for v in B.B.R if np.abs(v[:12]).max() < 1e-6 and whole(np.r_[(v + x0) @ s.M.v, (v + x0) @ s.M.W, (v + x0) @ s.D]).all() and np.abs(v - v @ np.linalg.pinv(g.H) @ g.H).max() < 1e-6][0]
            P = np.vstack([x.out[q][0] for q in "fsv"])
            print("   lock: p.(x + y) whole for every massless state", bool(whole(P @ (x0 + y)).all()))
            sm(s, p.S, "   D20     ", p.g)
            sm(x, p.S, "   D20 / T ", p.g)
            print("     matter by sector of T, net Q, u, d:", {t: [int((w * (np.round(2 * -x.out["f"][0][x.out["f"][2][:, 3] == t] @ p.S.T).astype(int) * p.g == w * 2 * np.array(B.KIND[q])).all(1)).sum()) for q in "Qud" for w in (1, -1)] for t in range(3)})
            pickle.dump((T, x.ep, x.ew), open(f"local/nolock/both_{k}_{num}.pkl", "wb"))


def wanted(k, num):
    """all rules of order three: light content after pairing, charges of the families, and class (3u)^2 mod 6 (0 = it can come from a step)"""
    s, p, g = load(k, num)
    R = Rules(p, g)
    co = np.array(list(np.ndindex(*(3,) * len(R.K))))[1:]
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]
    U = (co @ R.K % 3) @ R.dual
    cl = np.round((U * U).sum(1)).astype(int) % 6
    Qf = R.Q[:len(p.f)] @ co.T % 3
    ix = {g.name(l): [i for i, _ in v] for l, v in g.by.items()}
    num_ = lambda a, q: (Qf[ix[a]] == q).sum(0) if a in ix else np.zeros(len(co), int)
    left = lambda a, b: np.stack([np.maximum(num_(a, q) - num_(b, -q % 3), 0) for q in range(3)], 1)
    big = lambda a, b: (a, b) if len(ix[a]) > len(ix[b]) else (b, a)
    F, Fc = left(*big("(4,2,1;1)", "(4b,2,1;1)")), left(*big("(4b,1,2;1)", "(4,1,2;1)"))
    S6, H = left("(6,1,1;1)", "(6,1,1;1)").sum(1), left("(1,2,2;1)", "(1,2,2;1)").sum(1)
    three = (F.sum(1) == 3) & (Fc.sum(1) == 3) & (F == Fc[:, [0, 2, 1]]).all(1)
    al, _ = p.neutral()
    on0 = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    many = (R.Q[len(p.f):][on0] @ co.T % 3 == 0).sum(0)
    n = C()
    for i in np.flatnonzero(three):
        kind = "three equal" if F[i].max() == 3 else "one of each" if F[i].max() == 1 else "two and one"
        n[kind, "family charge 0" if F[i, 0] == 3 else "", "light (6,1,1)", int(S6[i]), "class", int(cl[i])] += 1
    print("string", k, num, "| rules", len(co), "class 0:", int((cl == 0).sum()), "| three families married:", int(three.sum()))
    for q, v in sorted(n.items()):
        print("   ", v, *q)
    good = np.flatnonzero(three & (S6 == 3) & (H == 0) & (cl == 0) & (F.max(1) == 3))
    zero = np.flatnonzero(three & (cl == 0) & (F[:, 0] == 3))
    pickle.dump([(co[i].tolist(), int(S6[i])) for i in zero], open(f"local/nolock/zero_{k}_{num}.pkl", "wb"))
    pickle.dump([(co[i].tolist(), int(many[i])) for i in good], open(f"local/nolock/wanted_{k}_{num}.pkl", "wb"))
    print("    divisible, three equal families, three light (6,1,1), no light (1,2,2):", len(good), "| neutral fields they allow", C(many[good].tolist()).most_common(5))


def divide(k, num, first, last, extra=0):
    """the string divided by T for the wanted rules number first..last (extra = "zero": the rules with the three families at charge 0; extra = seed: divisible rules drawn at random)"""
    import time
    s, p, g = load(k, num)
    R = Rules(p, g)
    L_ = [x[0] for x in pickle.load(open(f"local/nolock/{'zero' if extra == 'zero' else 'wanted'}_{k}_{num}.pkl", "rb"))]
    if extra != "zero" and int(extra):
        rng = np.random.default_rng(int(extra))
        L_ = []
        while len(L_) < int(last):
            c = rng.integers(0, 3, len(R.K))
            if c.any() and R.step(c, s)[0] == 0:
                L_.append(c.tolist())
    for n in range(int(first), min(int(last), len(L_))):
        t0 = time.process_time()
        _, x = R.step(L_[n], s)
        tach, gr = x.bad()
        head = f"rule {n} {''.join(map(str, L_[n]))} torsions {x.ep}{x.ew} | tachyon {tach} gravitini {gr}"
        if tach or gr:
            print(head, flush=True)
            continue
        x.spectrum()
        an = [round(float(y), 4) for y in np.ravel(B.anomaly(x))]
        sm(x, p.S, head + f" | anomaly {an[0]}", p.g)
        old = x.roots[x.out["v"][2][(x.out["v"][0] ** 2).sum(1) > 1.9][:, 3] > 0]
        lab = np.round(2 * p.g * -x.out["f"][0] @ p.S.T).astype(int)
        print("     vectors born in t = 1, 2:", len(old), "touching ours", int((np.abs(old @ np.vstack([g.C, g.L]).T).max(1) > 1e-6).sum()) if len(old) else 0, "| net Q by t", [int(sum(w * ((lab == w * 2 * np.array(B.KIND["Q"])).all(1) & (x.out["f"][2][:, 3] == z)).sum() for w in (1, -1))) for z in range(3)], "| cpu", round(time.process_time() - t0), flush=True)


def lock(x, p):
    """a root y of the whole lattice (or of the sectors of T), hidden, with (x0 + y) kept by everything: half charges only inside SU(8)"""
    x0, H = p.S[2], next((r for n, r, w in x.G if n == "A7" and w == 2), None)
    if H is None:
        return False
    y = B.B.R[(np.abs(B.B.R[:, :12]).max(1) < 1e-6) & (np.abs(B.B.R - B.B.R @ np.linalg.pinv(H) @ H).max(1) < 1e-6)] + x0
    A = np.vstack([x.out[q][0] for q in "fsv"])
    return bool(whole(y @ A.T).all(1).any())


def content(x, sel):
    """Place and Gate of the divided string, and what the sector label t leaves light: F, Fc, (6,1,1), (1,2,2) by label; scalar families left over; tops"""
    p = Place(x, sel)
    g = Gate(p, 2).order()
    nm = {g.name(l): [int(x.out["f"][2][i, 3]) for i, _ in v] for l, v in g.by.items()}
    b = collections.defaultdict(list)
    for i in np.flatnonzero((p.b @ g.all.T > -1e-6).all(1)):
        h = int(np.sign(p.br[i, 6:].sum()))
        b[g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())), h].append(int(-x.out["s"][2][i, 3] % 3) if h < 0 else int(x.out["s"][2][i, 3]))
    return p, g, nm, b


def hunt(k, num, seed, first, last):
    """divisible rules drawn at random (seed): the strings with three whole families, with the sector of each family, lock, the light content the sector label allows, tops and scalar families"""
    s, p, g = load(k, num)
    R = Rules(p, g)
    rng, n, seen = np.random.default_rng(int(seed)), C(), set()
    for j in range(int(last)):
        while True:
            c = rng.integers(0, 3, len(R.K))
            if c.any() and R.step(c, s)[0] == 0:
                break
        if j < int(first):
            continue
        _, x = R.step(c, s)
        x.spectrum()
        lab = np.round(2 * p.g * -x.out["f"][0] @ p.S.T).astype(int)
        net = lambda a, z=..., lab=lab: int(sum(w * (lab[z] == w * 2 * np.array(B.KIND[a])).all(1).sum() for w in (1, -1)))
        N = tuple(net(a) for a in "QudLe")
        n["strings"] += 1
        if len(set(N)) > 1 or abs(N[0]) != 3:
            n["families", "whole" if len(set(N)) == 1 else "broken", abs(N[0]) if len(set(N)) == 1 else ""] += 1
            continue
        t = x.out["f"][2][:, 3]
        Q, U = (tuple(net(a, t == z) for z in range(3)) for a in "Qu")
        lk, bad = lock(x, p), x.bad()
        gr = "+".join(sorted(f"{z}@{w}" for z, _, w in x.G))
        key = gr, Q, U, lk, len(x.out["f"][0]), len(x.out["s"][0])
        n["three families", "lock" if lk else "no lock", "clean" if bad == (None, 0) else "tachyon or gravitino", "one label" if max(map(abs, Q)) == 3 and min(map(abs, Q)) == 0 and sum(map(abs, Q)) == 3 else "several"] += 1
        if key in seen:
            continue
        seen.add(key)
        print("rule", j, "".join(map(str, c)), "|", gr, "| Q, u by t", Q, U, "| lock", lk, "| tachyon, gravitini", bad, "| f, s", key[-2:], flush=True)
        try:
            q, h, nm, b = content(x, p.S)
        except StopIteration:
            print("      our forces are mixed or enlarged")
            continue
        li = light(nm)
        if not li["F"]:
            li = light({n: nm.get(m, []) for n, m in {"(4b,2,1;1)": "(4,2,1;1)", "(4,2,1;1)": "(4b,2,1;1)", "(4,1,2;1)": "(4b,1,2;1)", "(4b,1,2;1)": "(4,1,2;1)"}.items()} | {n: nm.get(n, []) for n in ("(6,1,1;1)", "(1,2,2;1)")})
        if len(set(li["F"])) == 1 and len(li["F"]) == 3 and li["Fc"] == [-li["F"][0] % 3] * 3:
            n["MARRIED, all equal", "label", li["F"][0], "light (6,1,1)", tuple(li["S6"]), "(1,2,2)", tuple(li["H"])] += 1
        print("      light by label", li, "| tops", q.tops()[:2], "| scalars (hand)", {f"{a[0]}{'-0+'[a[1] + 1]}": sorted(v) for a, v in sorted(b.items()) if "4" in a[0][:3] and ";1)" in a[0]})
    print("string", k, num, "seed", seed, "rules", first, last)
    for a, v in sorted(n.items(), key=str):
        print("   ", v, a)


def bare(k):
    """mother of string k with the turn V only"""
    M = Mother(int(k))
    M.W = 0 * M.W
    M.wb, M.z, M.W2, M.VW, M.memo = [0 * y for y in M.wb], 0, 0., 0., {}
    return M


def once(s):
    """spectrum of a string without W: the code walks b = 0 and b = 1, which are then the same sector; keep b = 0"""
    s.spectrum()
    s.out = {q: tuple(y[v[2][:, 1] == 0] for y in v) for q, v in s.out.items()}
    s.extra = len(s.out["v"][0]) - len(s.roots)
    return s


def flipped(k):
    """the mother of string k with W off: one step of order two d with (-1)^F that leaves SU(5) and not more from SO(10) in the first E8; all classes of d, both torsions"""
    M, n, seen = bare(k), C(), {}
    S = M.steps()
    r = B.E.comp("E8")[0]
    S[0] = [d for d in S[0] if "A4" in [y[0] for y in algebra(r[whole(r @ M.vb[0]) & whole(r @ d)])]]
    print("string", k, "V", M.V, "| steps of the first E8 that leave SU(5):", len(S[0]), "| others", [len(y) for y in S[1:]])
    for d in itertools.product(*S):
        for e in (0, 1):
            s = NoSusy(M, d, e)
            if not s.closes:
                n["does not close"] += 1
                continue
            n["strings"] += 1
            if s.tachyon() is not None:
                n["tachyon"] += 1
                continue
            if s.gravitino():
                n["superpartners"] += 1
                continue
            once(s)
            P, out = -s.out["f"][0], {}
            a4 = next(x for m, x, w in s.G if m == "A4" and w == 1)
            A = np.round(a4 @ a4.T)
            ends = [i for i in range(4) if (A[i] == -1).sum() == 1]
            lost = B.B.R[whole(B.B.R @ M.v) & (np.abs(B.B.R[:, 12:]).max(1) < 1e-6) & ~whole(B.B.R @ s.D)]
            for i in ends:
                o = [i]
                while len(o) < 4:
                    o.append(next(j for j in range(4) if A[o[-1], j] == -1 and j not in o))
                a, b, c = a4[o[0]], a4[o[1]], a4[o[3]]
                for x in lost[(np.abs(lost @ a) < 1e-6) & (np.abs(lost @ b + 1) < 1e-6) & (np.abs(lost @ c + 1) < 1e-6)]:
                    l = np.round(2 * P @ np.array([a, b, x, c]).T).astype(int)
                    net = tuple(int((l == 2 * y).all(1).sum() - (l == -2 * y).all(1).sum()) for y in B.KIND.values())
                    lb = np.round(2 * s.out["s"][0] @ np.array([a, b, x, c]).T).astype(int)
                    nu = (lb == 0).all(1) & (np.abs(s.out["s"][0] @ a4.T).max(1) > 1e-6)
                    lk = B.lock(s, x)
                    out.setdefault((net, tuple(lk), int(nu.sum())), (a, b, x, c))
            gr = "+".join(sorted(f"{m}@{w}" for m, _, w in s.G))
            n["no tachyon, no superpartners"] += 1
            for (net, lk, nu), sel in out.items():
                n["nets", net, "lock", lk, "scalars like the neutrino partner", nu] += 1
                seen.setdefault((gr, net, lk, nu, len(s.out["f"][0]), len(s.out["s"][0])), (d, e, sel))
    for a, v in sorted(n.items(), key=str):
        print("   ", v, a)
    for a in seen:
        if len(set(a[1])) == 1 and abs(a[1][0]) == 3:
            print("   three families:", a)
    pickle.dump(seen, open(f"local/nolock/flip_{k}.pkl", "wb"))


def strings5(k):
    """the distinct three-family strings of flipped(): (key, string, place), one per mirror pair"""
    for a, (d, e, sel) in pickle.load(open(f"local/nolock/flip_{k}.pkl", "rb")).items():
        if set(a[1]) == {3} and a[2]:
            s = once(NoSusy(bare(k), d, e))
            yield a, s, Place(s, sel)


def five(s, p, P):
    """SU(5) x SU(8) name of every highest weight in the rows of P: dictionary name -> rows"""
    A4, A7 = next(x for m, x, w in s.G if m == "A4" and w == 1), next(x for m, x, w in s.G if m == "A7" and w == 2)
    def chain(r, first):
        A = np.round(r @ r.T)
        ends = [i for i in range(len(r)) if (A[i] == -1).sum() == 1]
        o = [first if first is not None else ends[0]]
        while len(o) < len(r):
            o.append(next(i for i in range(len(r)) if A[o[-1], i] == -1 and i not in o))
        return r[o]
    a = p.g * p.S[0]                                                        # the chain of SU(5) starts at the colour side, so that Q, d, e.. lie in the same way in all strings
    near = [i for i in range(4) if (np.round(A4 @ A4.T)[i] == -1).sum() == 1]
    A4 = chain(A4, max(near, key=lambda i: abs(A4[i] @ a)))
    D = {(0, 0, 0, 0): "1", (1, 0, 0, 0): "5", (0, 0, 0, 1): "5b", (0, 1, 0, 0): "10", (0, 0, 1, 0): "10b", (1, 0, 0, 1): "24"}
    H = {(0,) * 7: "1", (1, 0, 0, 0, 0, 0, 0): "8", (0, 0, 0, 0, 0, 0, 1): "8b", (0, 1, 0, 0, 0, 0, 0): "28", (0, 0, 0, 0, 0, 1, 0): "28b", (0, 0, 0, 1, 0, 0, 0): "70", (1, 0, 0, 0, 0, 0, 1): "63"}
    l, m = np.round(P @ A4.T).astype(int), np.round(P @ chain(A7, None).T).astype(int)
    out = collections.defaultdict(list)
    for i in np.flatnonzero((l >= 0).all(1) & (m >= 0).all(1)):
        out[D.get(tuple(l[i].tolist()), "?"), H.get(tuple(m[i].tolist()), "?")].append(int(i))
    return out


def door(k):
    """the three-family flipped SU(5) strings: whole content, breakers 10 with 10b, flat direction with only our forces left, heavy quarks at first order"""
    for n, (a, s, p) in enumerate(strings5(k)):
        f, b = five(s, p, p.f), five(s, p, p.b)
        h = np.sign(p.br[:, 6:].sum(1)).astype(int)
        print("string S", n, a[0], "| fermions, scalars, vectors", [len(s.out[q][0]) for q in "fsv"], "| extra vectors", s.extra, "| anomaly", [round(x, 4) for x in B.anomaly(s)], "| tachyon", s.tachyon(), "gravitini", s.gravitino())
        print("     fermions", {"x".join(q): len(v) for q, v in sorted(f.items())})
        print("     scalars by hand (-, 0, +)", {"x".join(q): tuple(int((h[v] == z).sum()) for z in (-1, 0, 1)) for q, v in sorted(b.items())})
        on, left, u1, odd = p.flat()
        A4 = next(x for m, x, w in s.G if m == "A4" and w == 1)
        ch = np.abs(p.b[on] @ A4.T).max(1) > 1e-6
        print("     D = 0: fields on", len(on), "of them in a 10 or 10b", int(ch.sum()), "| roots of SU(5) and other visible left", left, "| U(1) left besides charge-blind ones", u1, "| neutral without hand", odd, "| heavy quarks at first order", p.tops()[:2], flush=True)


def light5(k, first, last, tries="12", m="3"):
    """every rule of order M of strings FIRST..LAST of door(): families 10 with charge f, 5b with -3f, singlets e with 5f and a Higgs 5 with -2f (all three Yukawas allowed); what the rule leaves light besides; D = 0 with only the fields it allows, a 10 and its 10b among them, and only our forces and SU(8) left"""
    for n, (_a, s, p) in enumerate(strings5(k)):
        if int(first) <= n < int(last):
            fivelight(f"S {n}", s, p, tries, int(m))


def fivelight(n, s, p, tries="12", m=3):
    """the count of light5() for one string"""
    from types import SimpleNamespace
    A4, A7 = next(x for m, x, w in s.G if m == "A4" and w == 1), next(x for m, x, w in s.G if m == "A7" and w == 2)
    R = Rules(SimpleNamespace(f=p.f, b=p.b), SimpleNamespace(all=np.vstack([A4, A7])), m)
    co = np.array(list(np.ndindex(*(m,) * len(R.K))), np.int8)[1:]
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]
    Q = R.Q.astype(np.int16) @ co.T.astype(np.int16) % m
    Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    F = {}
    for q in "QudLe":
        x, y = (np.stack([(Qf[p.F[z]] == c).sum(0) for c in range(m)], 1) for z in (q, "~" + q))
        F[q] = x - y[:, [-c % m for c in range(m)]]                                       # net number of every charge
    ok = np.zeros(len(co), int) - 1
    for f in range(m):
        want, h = {"Q": f, "u": -3 * f % m, "L": -3 * f % m, "e": 5 * f % m}, -2 * f % m
        H = (Qb[p.B["H_d"]] == h).any(0) | (Qb[p.B["H_u"]] == -h % m).any(0)
        good = H.copy()
        for q, c in want.items():
            good &= F[q][:, c] >= (3 if q != "e" else 0)
        ok[good & (ok < 0)] = f
    I = np.flatnonzero(ok >= 0)
    spare = {q: np.abs(F[q][I] - 3 * np.eye(m, dtype=int)[c]).sum(1) // 2 for q, c in (("Q", ok[I]), ("u", -3 * ok[I] % m), ("L", -3 * ok[I] % m))}
    D_ = np.abs(F["d"][I] - 3 * np.eye(m, dtype=int)[ok[I]]).sum(1) // 2
    cnt = C(zip(spare["Q"].tolist(), spare["u"].tolist(), D_.tolist(), spare["L"].tolist(), strict=True))
    cls = np.round((((co[I].astype(int) @ R.K) % m @ R.dual) ** 2).sum(1)).astype(int) % (2 * m)
    print("string", n, "| rules", len(co), "| three families married with all Yukawas", len(I), "| spare pairs (Q, u, d, L), most frequent", cnt.most_common(6))
    al, _ = p.neutral()
    t = [j for j in range(len(I)) if 2 <= spare["Q"][j] <= 4 and spare["u"][j] == 0]
    col = np.array([tenkind(p, A4, x) for x in p.b[al]])
    both_ = ((Qb[al][:, I] == 0) & (col == 1)[:, None]).any(0) & ((Qb[al][:, I] == 0) & (col == -1)[:, None]).any(0)
    r0 = len(t), int((cls[t] == 0).sum())
    t = [j for j in t if both_[j]]
    t.sort(key=lambda j: spare["L"][j])
    r = C()
    for j in t[:int(tries)]:
        on = al[Qb[al, I[j]] == 0]
        z = zero(p, on)
        vis = s.roots[np.abs(s.roots @ A7.T).max(1) < 1e-6]
        left = int((np.abs(vis @ p.b[z].T).max(1) < 1e-6).sum()) if len(z) else len(vis)
        rank = 22 - int(np.linalg.matrix_rank(np.vstack([p.b[z], p.S, A7]), tol=1e-6))
        nb = int((np.abs(p.b[z] @ A4.T).max(1) > 1e-6).sum())
        r["pairs of 10", int(spare["Q"][j]), "of 5 (D, H)", int(spare["L"][j]), "class", int(cls[j]), "fields on", len(z), "in 10 or 10b", nb, "roots left", left, "U(1) left", rank, "PASSES" if left == 8 and not rank and nb else ""] += 1
    print("     rules that leave 2 to 4 whole pairs 10 + 10b, and only 5 + 5b of the kind (D, H) besides:", *r0, "(of class 0) | of them with a 10 and a 10b without charge:", len(t), int((cls[t] == 0).sum()), "| breakers on offer: 10", int((col == 1).sum()), "10b", int((col == -1).sum()), "| D = 0 of the first", min(len(t), int(tries)))
    for q, v in r.most_common():
        print("       ", v, *q, flush=True)


def tenkind(p, A4, v):
    """1, -1, 0: the neutral scalar v lies in a 10, in a 10b, in neither"""
    w = v @ np.linalg.pinv(A4) @ A4
    if np.abs(w).max() < 1e-6:
        return 0
    q = p.f[p.F["Q"][0]] @ np.linalg.pinv(A4) @ A4                           # a Q of the families lies in a 10
    return 1 if whole((w - q) @ np.linalg.pinv(A4)).all() else -1            # same class of weights: the difference is a combination of roots


def zero(p, on):
    """largest set of the fields ON that can be on together with D = 0"""
    from scipy.optimize import linprog
    P, m = p.b[on], len(on)
    if not m:
        return on
    r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
    return on[r.x[m:] > .5]


def tens(k, first, last):
    """least number of neutral scalars (all that can be on with D = 0; field only, conjugates only through a picture of the other hand) in the mass of every 10 with every 10b, and of 5b with 5; same conventions as point() of build_sister"""
    from build_loop20_forces import Hol
    for n, (_a, s, p) in enumerate(strings5(k)):
        if not int(first) <= n < int(last):
            continue
        A4 = next(x for m, x, w in s.G if m == "A4" and w == 1)
        al, _ = p.neutral()
        on = zero(p, al[np.abs(p.b[al] @ A4.T).max(1) < 1e-6])
        O, perp = Hol(p.b[on], p.br[on], 4), np.eye(33) - np.linalg.pinv(A4) @ A4
        f = five(s, p, p.f)
        print("string S", n, "| neutral singlets on with D = 0", len(on), "| trace on our four labels", np.round(p.S @ p.f.sum(0), 6).tolist())
        for x, y in (("10", "10b"), ("5", "5b")):
            I, J = f[x, "1"], f[y, "1"]
            t = np.full((len(I), len(J)), 9)
            for a, i in enumerate(I):
                for b, j in enumerate(J):
                    u, r = (p.f[i] + p.f[j]) @ perp, p.fr[i] + p.fr[j]
                    t[a, b] = O.least(u, r) if r[6:].sum() == 6 else O.least(-u, -r)
            print("    ", x, "with", y, "orders (9 = none up to 4 fields):", C(t.ravel().tolist()).most_common())
            print(np.array2string(t, prefix="      ", max_line_width=150), flush=True)


def apart(k, which, most="3", clock="40", conj="0"):
    """string S WHICH of door(): largest set of neutral scalars with D = 0, a 10 and a 10b in it, and no product of up to MOST singlets with the charge of a mass 10 x 10b of our kind (charges only; CONJ = 1: conjugates count as well); then, what forces are left"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    s, p = next((s, p) for n, (_a, s, p) in enumerate(strings5(k)) if n == int(which))
    A4, A7 = next(x for m, x, w in s.G if m == "A4" and w == 1), next(x for m, x, w in s.G if m == "A7" and w == 2)
    perp, f = np.eye(33) - np.linalg.pinv(A4) @ A4, five(s, p, p.f)
    al, _ = p.neutral()
    col = np.array([tenkind(p, A4, x) for x in p.b[al]])
    key = lambda x: tuple(np.round(72 * x).astype(int).tolist())
    one = [i for i in range(len(al)) if col[i] == 0]
    own = lambda z: [i for i in f[z, "1"] if p.fr[i][6:].sum() == -3]
    U = {key(-(p.f[i] + p.f[j]) @ perp) for i in own("10") for j in own("10b")}   # fermion + fermion + fields = 0, as in Place.terms
    P = np.round(72 * p.b[al]).astype(int)
    m = len(al)
    if int(conj):                                                           # row i + m is the conjugate of row i
        P, one = np.vstack([P, -P]), one + [i + m for i in one]
    bad = [{(i,) for i in one if tuple(P[i].tolist()) in U}]
    idx = {}
    for i in one:
        idx.setdefault(tuple(P[i].tolist()), []).append(i)
    two = [(i, j) for a, i in enumerate(one) for j in one[a:]]
    Q2 = P[[i for i, _ in two]] + P[[j for _, j in two]]
    bad.append({tuple(sorted({*two[x]})) for x, v in enumerate(Q2.tolist()) if tuple(v) in U})
    d2 = collections.defaultdict(list)
    for x, v in enumerate(Q2.tolist()):
        d2[tuple(v)].append(x)
    if int(most) > 2:
        bad.append({tuple(sorted({i, *two[x]})) for u in U for i in one for x in d2.get(tuple((np.array(u) - P[i]).tolist()), ())})
    if int(most) > 3:
        bad.append({tuple(sorted({*two[y], *two[x]})) for u in U for y in range(len(two)) for x in d2.get(tuple((np.array(u) - Q2[y]).tolist()), ())})
    print("string S", which, "| neutral", len(al), "of them 10", int((col == 1).sum()), "10b", int((col == -1).sum()), "| different charges of a mass", len(U), "| products with 1, 2, 3, 4 fields", [len(x) for x in bad])
    bad = [{tuple(sorted({i % m for i in c})) for c in b} for b in bad]
    keep = set()
    for b in sorted(set().union(*bad), key=len):                             # only the smallest ones matter
        if not any(set(c) <= set(b) for r in range(1, len(b)) for c in itertools.combinations(b, r) if c in keep):
            keep.add(b)
    R_ = [LinearConstraint(np.hstack([p.b[al].T, np.zeros((33, m))]), 0, 0), LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0), LinearConstraint(np.hstack([np.eye(m), -.02 * np.eye(m)]), 0, np.inf)]
    for c in (1, -1):
        R_.append(LinearConstraint(np.r_[np.zeros(m), (col == c).astype(float)], 1, np.inf))
    if keep:
        X = np.zeros((len(keep), 2 * m))
        for a, b in enumerate(keep):
            X[a, [m + i for i in b]] = 1
        R_.append(LinearConstraint(X, -np.inf, X.sum(1) - 1))
    z = milp(np.r_[np.zeros(m), -np.ones(m)], constraints=R_, integrality=np.r_[np.zeros(m), np.ones(m)], bounds=Bounds(0, 1), options={"time_limit": float(clock)})
    print("   conditions", len(keep), "| search:", z.message)
    if z.x is None:
        return
    on = al[z.x[m:] > .5]
    vis = s.roots[np.abs(s.roots @ A7.T).max(1) < 1e-6]
    print("   fields on", len(on), "| 10, 10b", [int((col[z.x[m:] > .5] == c).sum()) for c in (1, -1)], "| roots left besides SU(8)", int((np.abs(vis @ p.b[on].T).max(1) < 1e-6).sum()), "(ours 8) | U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([p.b[on], p.S, A7]), tol=1e-6)), "| fields", on.tolist(), flush=True)


def order6(k, which, seed, many):
    """flipped SU(5): the cube is the step of order two number WHICH of flipped() with three whole families and lock; the square is a random T of order three that keeps SU(5) x SU(8)"""
    from types import SimpleNamespace
    seen = [(a, v) for a, v in pickle.load(open(f"local/nolock/flip_{k}.pkl", "rb")).items() if set(a[1]) in ({3}, {-3}) and a[2]]
    a, (d, e, sel) = seen[int(which)]
    s = once(NoSusy(bare(k), d, e))
    A4, A7 = next(x for m, x, w in s.G if m == "A4" and w == 1), next(x for m, x, w in s.G if m == "A7" and w == 2)
    sel, sg = np.array(sel), np.sign(a[1][0])
    R = Rules(SimpleNamespace(f=-s.out["f"][0], b=-s.out["s"][0]), SimpleNamespace(all=np.vstack([A4, A7])))
    print("cube only", int(which), "of", len(seen), a, "| free charges", len(R.K))
    rng, n = np.random.default_rng(int(seed)), C()
    for _j in range(int(many)):
        while True:
            c = rng.integers(0, 3, len(R.K))
            if c.any() and R.step(c, s)[0] == 0:
                break
        _, x = R.step(c, s)
        x.spectrum()
        lab, lb = (np.round(2 * sg * -x.out[q][0] @ sel.T).astype(int) for q in "fs")
        net = lambda a, z=..., lab=lab: int(sum(w * (lab[z] == w * 2 * np.array(B.KIND[a])).all(1).sum() for w in (1, -1)))
        N = tuple(net(a) for a in "QudLe")
        n["net", N] += 1
        n["(Q + u) / 2 =", (N[0] + N[1]) / 2] += 1
        if len(set(N)) > 1 or abs(N[0]) != 3:
            continue
        t = x.out["f"][2][:, 3]
        nu = (lb == 0).all(1) & (np.abs(x.out["s"][0] @ A4.T).max(1) > 1e-6)
        print("   rule", "".join(map(str, c)), "+".join(sorted(f"{z}@{w}" for z, _, w in x.G)), "| Q, u by t", *[tuple(net(a, t == z) for z in range(3)) for a in "Qu"], "| lock", lock(x, SimpleNamespace(S=sel)), "| tachyon, gravitini", x.bad(), "| f, s", len(t), len(lb), "| breakers", int(nu.sum()), flush=True)
        names = [(z, w) for z, _, w in x.G]
        if ("A4", 1) in names and ("A7", 2) in names:
            fivelight(f"cube {which}, rule {''.join(map(str, c))}", x, Place(x, sel))
    for q, v in sorted(n.items(), key=str):
        print("   ", v, *q)


def back(k, num, path):
    """the points of the list PATH whose rule has class 0: the string is then X / T' of order six, and X = the string / T is what its cube alone gives"""
    import ast
    import re
    s, p, g = load(k, num)
    R = Rules(p, g)
    for z in open(path):
        m = re.search(r"(\S+) large \d+ (\[[^]]*\]) small (\[[^]]*\])", z)
        if not m or not m[1].startswith(f"{k}_"):
            continue
        for c in kernel(R.Q[len(p.f):][ast.literal_eval(m[2])], len(R.K), 3):
            k6, x = R.step(c, s)
            if x is None:
                print(m[1], "class", k6)
                continue
            print(m[1], "class 0 | tachyon, gravitini of the string / T:", x.bad())
            x.spectrum()
            sm(x, p.S, "   string / T", p.g)
            lab = np.round(2 * p.g * -x.out["f"][0] @ p.S.T).astype(int)
            t = x.out["f"][2][:, 3]
            print("     net Q, u by t", *[[int(sum(w * ((lab == w * 2 * np.array(B.KIND[a])).all(1) & (t == y)).sum() for w in (1, -1))) for y in range(3)] for a in "Qu"], "| lock", lock(x, p))
            print("     neutral fields the rule allows", int((R.Q[len(p.f):][p.neutral()[0]] @ c % 3 == 0).sum()), "of", len(p.neutral()[0]), flush=True)


if __name__ == "__main__":
    {"wanted": wanted, "divide": divide, "hunt": hunt, "flipped": flipped, "order6": order6, "door": door, "light5": light5, "tens": tens, "apart": apart, "back": back, "both": both, "level": level, "known": known}[sys.argv[1]](*sys.argv[2:])
