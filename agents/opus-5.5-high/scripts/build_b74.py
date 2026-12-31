# ruff: noqa: E501, E741
"""build-b74: the light down Higgs of M74, and one line of order three on the SO(10) and E6 mothers  (R18019, R18070-R18079, R18140-R18149)

save MOTHER PLACE OUT   : one string as a pickle (MOTHER as in build_turn123.py line, PLACE = i,j,m,e,q)
first IN                : first-order terms Q u Hu, Q d Hd, Hu Hd N, d dbar N
order IN FIELDS         : least number of neutral fields in each Hu Hd and d dbar mass, only with FIELDS (comma list) on; charges, whole plane momentum, picture changes
align IN FIELDS         : M74, D = 0 with the doublets n = (294, 295) and m = (380, 381) parallel, and the size of a = 69 against them
matrix                  : first-order 6 x 6 of M74: light pair and V_tb against |n| / sqrt(n^2 + a^2)
miss IN ...             : pairs by least number of fields (1, 2, 3 or more) and least miss of the three forces with every pair at x^n (one loop, no hidden brake)
sectors IN ...          : fraction of the charge by sector of the line, and hidden charges of the fractional fields
contents EXAM ...       : contents of the output of `exam`, and number of loose pairs
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_b74.py COMMAND ...
"""
import collections
import itertools
import math
import os
import pickle
import sys

import numpy as np

C = collections.Counter


def save(mother, place, out):
    import build_turn123 as B
    B.patch()
    os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, B.index(*map(int, mother.split(","))))))
    import build_line3 as L
    x = L.look(tuple(map(int, place.split(","))), L.classes())[1]
    x.pop("line")
    pickle.dump(x, open(out, "wb"))
    print("forces", x["group"], "values", x["values"], "fields", len(x["X"]))


class String:
    def __init__(self, path):
        self.x = x = pickle.load(open(path, "rb"))
        self.X, self.sm = x["X"], x["sm"]
        self.H, self.K = np.array([z[2] for z in x["lab"]]), np.array([z[3] for z in x["lab"]])
        self.s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
        self.y = np.round(self.s * np.c_[self.X @ self.sm[:2].T, self.X @ self.sm[2], 6 * self.X @ self.sm[3]], 3) + 0.
        self.N = np.flatnonzero(x["N"])
        self.Hu, self.Hd = self.at(0, 0, -1, 3), self.at(0, 0, -1, -3)
        w, up = self.s * self.sm[2], self.at(0, 0, 1, -3)
        self.up = {b: next(j for j in up if abs(self.X[j] - self.X[b] - w).max() < 1e-4 and abs(self.H[j] - self.H[b]).max() < 1e-3 and abs(self.K[j] - self.K[b]).max() < 1e-3) for b in self.Hd}

    def at(self, *w):
        return np.flatnonzero((self.y == w).all(1)).tolist()

    def ok(self, i, j, k):
        z = [i, j, k]
        return abs(self.X[z].sum(0)).max() < 1e-4 and abs(self.H[z].sum(0) - 1).max() < 2e-2 and abs(self.K[z].sum(0)).max() < 2e-2

    def least(self, on):
        """function (i, j) -> 1, 2 or 3 (three or more) neutral fields of `on`"""
        Z, h6 = np.round(self.X * 72).astype(np.int64), np.round(self.H * 6).astype(int)
        k = Z @ np.random.default_rng(1).integers(1, 2**40, Z.shape[1])          # one whole number for each charge vector
        one, two = collections.defaultdict(list), collections.defaultdict(set)
        for a, i in enumerate(on):
            one[int(k[i])].append(i)
            for j in on[a:]:
                two[int(k[i] + k[j])].add(tuple(h6[i] + h6[j]))

        def n(i, j):
            t, h = -int(k[i] + k[j]), h6[i] + h6[j]
            if any((h + h6[a] == 6).all() for a in one.get(t, [])):
                return 1
            for q in two.get(t, ()):
                z = h + np.array(q)
                if (z % 6 == 0).all() and abs(z // 6 - 1).sum() <= 1:
                    return 2
            return 3
        return n


def first(path):
    t = String(path)
    Q, u, d, db = t.at(1, 0, 1, 1), t.at(-1, 0, 0, -4), t.at(-1, 0, 0, 2), t.at(1, 0, 0, -2)
    print("Hu", t.Hu, "Hd", t.Hd, "Q", Q, "u", u, "d", d, "dbar", db)
    print("Q u Hu", [z for z in itertools.product(Q, u, t.Hu) if t.ok(*z)])
    print("Q d Hd", [z for z in itertools.product(Q, d, t.Hd) if t.ok(*z)])
    print("u e D", [z for z in itertools.product(u, t.at(0, 0, 0, 6), db) if t.ok(*z)])
    N = t.N.tolist()
    print("Hu Hd N", [(a, b, n) for a, b, n in itertools.product(t.Hu, t.Hd, N) if t.ok(a, t.up[b], n)])
    print("d dbar N", [z for z in itertools.product(d, db, N) if t.ok(*z)])


def order(path, fields):
    t = String(path)
    n = t.least(list(map(int, fields.split(","))))
    print("Hu Hd: rows Hu, columns", t.Hd)
    for a in t.Hu:
        print("  ", a, [n(a, t.up[b]) for b in t.Hd])
    d = t.at(-1, 0, 0, 2)
    print("dbar d: rows dbar, columns", d)
    for a in t.at(1, 0, 0, -2):
        print("  ", a, [n(a, b) for b in d])


def align(path, fields):
    from scipy.optimize import linprog
    t = String(path)
    on = [i for i in map(int, fields.split(",")) if i not in (295, 381)]          # n and m in one direction of the hidden SU(2)
    X, tr, ix = t.X, t.X.sum(0), {i: q for q, i in enumerate(on)}
    n = len(on)
    print("least sum of |value|^2", round(linprog(np.ones(n), A_eq=X[on].T, b_eq=-tr / 12, bounds=(0, None), method="highs").fun, 3), "with", n, "fields")
    for vn, vm in ((.23, 1.), (.23, .23), (.04, .04), (.0016, .04)):
        for lo in (.3, .05):
            b = [(lo, None)] * n
            b[ix[69]] = (0, None)
            A = np.zeros((2, n))
            A[:, ix[69]] = 1
            A[0, ix[294]], A[1, ix[380]] = -vn, -vm
            r = linprog(np.ones(n), A_ub=A, b_ub=[0, 0], A_eq=X[on].T, b_eq=-tr / 12, bounds=b, method="highs")
            print(f"   a^2/n^2 <= {vn}, a^2/m^2 <= {vm}, every other |value|^2 >= {lo}:", "impossible" if r.status else f"sum {r.fun:.1f}, a^2 {r.x[ix[69]]:.3f}, n^2 {r.x[ix[294]]:.3f}, m^2 {r.x[ix[380]]:.3f}")


def matrix():
    E, b, p, q = np.array([[0, 1], [-1, 0.]]), .5, np.array([.2, 1.]), np.array([1., .1])
    for a, th in ((.35, 0), (.35, .01), (.35, .3), (.05, 0), (.05, .3), (1., 0)):
        n, m, M = np.array([1., 0]), np.array([np.cos(th), np.sin(th)]), np.zeros((6, 6))
        M[:2, :2], M[:2, 2], M[2, :2] = a * E, n @ E, m @ E
        M[3:5, 3:5], M[3:5, 5], M[5, 3:5] = b * E, p @ E, q @ E
        U, s, V = np.linalg.svd(M)
        up, down = np.zeros((3, 2)), np.zeros((3, 1))                           # rows: the two Q of plane 1 and the third Q
        up[:2, 0], up[2, 1], down[:2, 0], down[2, 0] = E @ U[:2, -1], U[2, -1], E @ V[-1][:2], V[-1][2]
        T, D = np.linalg.svd(up), np.linalg.svd(down)
        print(f"a {a}, angle of n and m {th}: least Higgs mass {s[-1]:.4f}, a sin(angle) scale {a * np.sin(th):.4f}, next {s[-2]:.3f}, V_tb {abs(T[0][:, 0] @ D[0][:, 0]):.4f}, |n|/sqrt(n^2+a^2) {1 / np.hypot(1, a):.4f}, up masses {T[1].round(3).tolist()}")


def base(m, M=5e17):
    """1/alpha (hypercharge / (5/3), weak, colour) at M with superpartners at m, one loop"""
    return np.array([59.0, 29.6, 8.45]) - (np.array([4.1, -19 / 6, -7]) * math.log(m / 91.19) + np.array([6.6, 1, -3]) * math.log(M / m)) / (2 * math.pi)


def weight(w):
    three, two = 3 if w[0] or w[1] else 1, 2 if w[2] else 1
    return np.array([2 * three * two * (w[3] / 6)**2 * 3 / 5, three * (two == 2), two * (three == 3) * 1.]) * (.5 if w == (0, 0, 1, 0) else 1)


def miss(*paths):
    from build_line3 import flat
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    print("superpartners alone, half spread at 5e17 GeV by m", {f"1e{k}": round(float(np.ptp(base(10.**k))) / 2, 2) for k in (4, 7, 10)})
    for path in paths:
        t, out = String(path), {}
        on = t.N[flat(t.X[t.N], t.X.sum(0))]
        n = t.least(on)
        for w in sorted({tuple(q) for q in t.y.tolist()}):
            if min(w[:3]) < 0 or w == (0, 0, 0, 0) or w[:2] == (0, 1) or w[:2] == (0, 0) and w[3] < 0:
                continue
            A, B = t.at(*w), t.at(*[-q + 0. for q in w])
            if A and B:
                M, got, r = np.array([[n(i, j) for j in B] for i in A]), 0, C()
                for q in (1, 2):
                    z = int((match(csr_matrix(M <= q), "column") >= 0).sum())
                    r[q], got = z - got, z
                r[3] = min(len(A), len(B)) - got
                if w == (0, 0, 1, 3):
                    r[max(q for q in r if r[q])] -= 1                        # one Higgs pair stays light
                out[w] = {q: v for q, v in r.items() if v}
        loose = C()
        for w, r in out.items():
            if w[:3] == (0, 0, 0):
                loose.update(r)
        print(os.path.basename(path), "neutral on", len(on), "| loose pairs by fields", dict(sorted(loose.items())), "| all", {tuple(int(q) for q in w): r for w, r in out.items()})
        for late in (3, 6):
            tab = {}
            for x in (.01, .03, .1, .2, .3):
                best = (99.,)
                for lm in np.arange(4, 13.1, .5):
                    m = 10**lm
                    v = base(m) - sum(weight(w) * v * min(math.log(5e17 / m), (late if q == 3 else q) * math.log(1 / x)) for w, r in out.items() for q, v in r.items()) / (2 * math.pi)
                    if v.min() > 0 and np.ptp(v) / 2 < best[0]:
                        best = (round(float(np.ptp(v)) / 2, 2), f"m {m:.0e}")
                tab[x] = best
            print(f"   miss by x, three or more fields counted as {late}:", tab, flush=True)


def sectors(*paths):
    from build_line3 import blocks, name
    for path in paths:
        t = String(path)
        f = np.round(t.y[:, 3] + 2 * (t.y[:, 0] - t.y[:, 1]) - 3 * t.y[:, 2]).astype(int) % 6
        hid = [z for z in blocks(t.x["g"]) if not (abs(z @ t.sm.T) > 1e-6).any()]
        bare = (f != 0) & ~np.any([(abs(t.X @ z.T) > 1e-6).any(1) for z in hid], axis=0)
        print(os.path.basename(path), "(line sector, sixths of charge): fields", dict(C(zip([z[1] for z in t.x["lab"]], f.tolist(), strict=True))), "| hidden", [name(z)[0] for z in hid], "| fractional", int((f != 0).sum()), "without hidden non-abelian charge", int(bare.sum()))


def contents(*paths):
    z = [r for p in paths for r in pickle.load(open(p, "rb")) if tuple(r["left"]) == (3,) * 5]
    d = {}
    for r in z:
        d.setdefault((tuple(r["group"]), tuple(r["tops"]), r["up"], r["down"], r["udd"], r["lle"], r["neutral"], r["on"], r["rank"], r["values"], tuple(sorted(r["kinds"].items())), tuple(sorted(r["light"].items()))), []).append(r["o"])
    print("clean places", len(z), "contents", len(d), "| loose pairs (no colour, no weak, fractional)", sorted(C(sum(n for w, n in r["kinds"].items() if w[:3] == (0, 0, 0) and w[3] % 6) for r in z).items()))
    for k, v in sorted(d.items(), key=lambda t: sum(n for w, n in t[0][10] if w[:3] == (0, 0, 0))):
        show = lambda q: {tuple(int(a) for a in w): n for w, n in q}              # noqa: E731
        print("  ", len(v), v[0], *k[0], "| tops by Higgs", k[1], "QuH QdH udd LLe", k[2:6], "| neutral, on, rank, values", k[6:10], "| pairs", show(k[10]), "| cannot weigh", show(k[11]))


if __name__ == "__main__":
    print("==", *[os.path.basename(a) for a in sys.argv[1:]], flush=True)
    {"save": save, "first": first, "order": order, "align": align, "matrix": matrix, "miss": miss, "sectors": sectors, "contents": contents}[sys.argv[1]](*sys.argv[2:])
