# ruff: noqa: E501, E731, E741, N803, N806
"""build-three: does the rule of order three of a chosen vacuum come from a step of the string? (report build-three.md)

classes K : N30, N32, N33, the 6 and the 33 sets of build-nine, and all the stored ones: class (3u)^2 mod 6 of their rule, with the freedom allowed
"""
import pickle
import sys

import build_onesix as O
import numpy as np
from build_nolock import C, Gate, Place, kernel, whole  # noqa: F401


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


def without(k, name, b="1", a="0"):
    """the string without the step whose remainder is the rule of the point NAME, completed with b 2T3R / 3 and a (B - L) / 3: what is in it, and which of the fields of the point are already there"""
    P = Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T = P.u(P.rules(on)[0]) + (int(a) * P.BL + int(b) * P.T3) / 3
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
    pickle.dump((T, x.ep, x.ew), open(f"local/nine/X_{name}.pkl", "wb"))


def vacuum(k, name):
    """the vacuum of the point NAME in the string with the step and in the string without it: new roots that could spoil D = 0, forces left, free electric charges, and net light content by charge"""
    P = Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T, e, w = pickle.load(open(f"local/nine/X_{name}.pkl", "rb"))
    x = O.Six(P.s, T, e, w).spectrum()
    S, A7 = P.p.S, next(r for m, r, u in P.s.G if m == "A7" and u == 2)
    full = np.r_[on, [i for i in br if round(3 * float(P.p.b[i] @ T)) % 3 == 0]]
    V = P.p.b[on]
    # electric charge as a vector: 0 on the neutral scalars and on SU(8), -1/3 on a d, 2/3 on a Q; lives in the span of our four labels
    lam = O.B.FIVE
    Q = np.linalg.lstsq(np.array([O.B.KIND["u"], O.B.KIND["d"], O.B.KIND["e"], O.B.KIND["Q"]], float), np.array([-2 / 3, 1 / 3, 1., -1 / 3]), rcond=None)
    print("electric charge on the labels", Q[0].round(3).tolist(), "rest", Q[1], lam.shape)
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
        q = col @ Q[0] * 1.0
        rep = np.abs(lab[:, [0, 1]]).sum(1) == 0                             # no colour
        ei = np.abs(F @ A7.T).max(1) < 1e-6
        print(nm, "| roots", len(r), "| roots that join two of the large fields", hit, "| roots left by the large fields", len(left), [f"{m}@{u}" for m, _, u in O.algebra(left)], "| with the neutral breaker", len(left2), "| U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([V, left]), tol=1e-6)), "kept whole", bool((np.abs(left @ keep.T) > 1e-6).any()))
        print("    charges of fermions without colour and SU(8):", sorted(C(np.round(q[rep & ei], 3).tolist()).items()))
        print("    charges of fermions with SU(8), no colour:", sorted(C(np.round(q[rep & ~ei], 3).tolist()).items()), flush=True)


if __name__ == "__main__":
    {"classes": classes, "census": census, "without": without, "vacuum": vacuum}[sys.argv[1]](*sys.argv[2:])
