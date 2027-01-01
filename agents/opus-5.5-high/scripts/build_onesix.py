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
            for b, t in itertools.product((0, 1), range(3)):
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
    def __init__(self, p, g):
        self.A = np.vstack([p.f, p.b])
        self.E, self.f = coordinates(self.A, g.all)
        self.K = kernel(self.f(g.all), len(self.E), 3)
        self.Q = self.f(self.A) @ self.K.T % 3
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
        x, y = C(nm[a]), C(-v % 3 for v in nm[b])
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
    pickle.dump([(co[i].tolist(), int(many[i])) for i in good], open(f"local/nolock/wanted_{k}_{num}.pkl", "wb"))
    print("    divisible, three equal families, three light (6,1,1), no light (1,2,2):", len(good), "| neutral fields they allow", C(many[good].tolist()).most_common(5))


if __name__ == "__main__":
    {"wanted": wanted, "both": both, "level": level, "known": known}[sys.argv[1]](*sys.argv[2:])
