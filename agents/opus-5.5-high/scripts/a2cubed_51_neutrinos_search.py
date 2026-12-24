# ruff: noqa: E501
"""Content 51 with the exact Z3: sets of vevs with light neutrinos and heavy bottom and tau at once? (a2cubed-51-neutrinos)

All 50 X-neutral singlet components, all terms with at most K vevs as bit masks. For a set S the effective orders are those of
minimum-weight matchings: with generic coefficients the k-th singular value of a matrix v^(order) has order W_k - W_(k-1).
Heavy fields are integrated out by matching the whole mass matrix, one entry of it being a Yukawa coupling.
Run: python FILE K STEPS SEED [out]
"""

import itertools
import json
import sys
import time
from pathlib import Path

import a2cubed_51_check_light as li
import a2cubed_51_check_rules as ru
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

BIG = 1000
HU = 172


class Tables:
    def __init__(self, k):
        c, comps, x, _ = li.setup(0)
        self.c, self.x, self.k = c, x, k
        self.keys = [q for q in c.neutral if x[q] == 0]
        self.ids = [c.neutral[q] for q in self.keys]
        self.bit = {i: b for b, i in enumerate(self.ids)}
        self.start = sum(1 << self.bit[i] for i in comps)
        f = ru.Finder(c, self.ids, 3)
        nb = [(q, i) for q, i in c.neutral.items() if x[q] == 1]
        nn = [(q, i) for q, i in c.neutral.items() if x[q] == 2]
        g = {o: ru.legs(c, o) for o in ("db d", "ub u", "eb e", "H L", "Q u H", "Q d L", "L L e", "W3 W3")}
        self.g, self.nb, self.nn = g, nb, nn
        self.lx = {v: [j for j, (q, _) in enumerate(g["H L"][1]) if x[q] == v] for v in range(3)}
        self.hx = {v: [j for j, (q, _) in enumerate(g["H L"][0]) if x[q] == v] for v in range(3)}
        hu = c.comp((HU, 0), 0, 0, -1)
        self.top = [j for j, (q, _) in enumerate(g["Q u H"][2]) if q[0] == HU][0]
        jobs = {o: [g[o][0], g[o][1]] for o in ("db d", "ub u", "eb e", "H L", "W3 W3")}
        jobs["up"] = [g["Q u H"][0], g["Q u H"][1], [((HU, 0), hu)]]
        jobs["down"] = [*g["Q d L"][:2], [g["Q d L"][2][j] for j in self.lx[1]]]
        jobs["lep"] = [[(q, i) for q, i in g["L L e"][0] if x[q] == 2], [g["L L e"][1][j] for j in self.lx[1]], g["L L e"][2]]
        jobs["NN"] = [nb, nn]
        jobs["nu"] = [[(q, c.comp(q, 0, 0, 1)) for q, _ in g["H L"][1] if x[q] == 2], nn]
        self.t = {}
        for o, lg in jobs.items():
            sh, rows = tuple(map(len, lg)), []
            for t in itertools.product(*[range(n) for n in sh]):
                q = [lg[a][i][0] for a, i in enumerate(t)]
                if (sum(x[z] for z in q) + 2 * (o == "nu")) % 3:
                    continue
                ex = [lg[a][i][1] for a, i in enumerate(t)] + ([hu] if o == "nu" else [])
                lo = 0 if len(ex) == 3 else 1
                for n in range(lo, k + 1):
                    for m in f.terms(ex, n):
                        rows.append((n, np.ravel_multi_index(t, sh), sum(1 << self.bit[i] for i in set(m))))
            rows.sort(key=lambda r: -r[0])
            self.t[o] = sh, np.array([r[0] for r in rows]), np.array([r[1] for r in rows], dtype=int), np.array([r[2] for r in rows], dtype=np.uint64)
        q = c.q[self.ids].astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
        t = c.q.sum(0).astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
        u, s, _ = np.linalg.svd(np.vstack([q, t]).T, full_matrices=False)
        u = u[:, s > 1e-8 * s[0]]
        self.a, self.fi = q @ u, t @ u
        self.r = (c.roots.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float)))
        self.qf = q
        by = {}
        for b, z in enumerate(self.keys):
            by.setdefault(z[0], []).append(b)
        self.twin = [v for v in by.values() if len(v) > 1]

    def low(self, o, s):
        sh, n, e, m = self.t[o]
        out = np.full(int(np.prod(sh)), BIG)
        a = (m & np.uint64(~s & ((1 << 50) - 1))) == 0
        out[e[a]] = n[a]
        return out.reshape(sh)

    def flat(self, s):
        """(size of the largest D-flat subset, that subset) if it leaves only the Standard Model, else (0, 0)."""
        on = [b for b in range(50) if s >> b & 1]
        a, n = self.a[on].T, len(on)
        r = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, self.fi], b_eq=np.zeros(len(a)),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if r.status:
            return 0
        s = sum(1 << b for b, x in zip(on, r.x[:n], strict=True) if x > 1e-6)
        on = [b for b in range(50) if s >> b & 1]
        if np.linalg.matrix_rank(self.a[on], 1e-8) < self.a.shape[1] or (np.abs(self.r @ self.qf[on].T).max(1) < 1e-6).sum() != 8:
            return 0
        return s


def weight(m):
    if min(m.shape) == 0:
        return 0
    i, j = linear_sum_assignment(m)
    return int(m[i, j].sum())


def lightest(heavy, yuk):
    """Effective orders of the light Yukawa matrix: rows of `heavy` (all matched) plus k rows of `yuk` (same columns)."""
    w = [weight(heavy)]
    best = []
    for k in range(1, len(yuk) + 1):
        z = [(weight(np.vstack([heavy, yuk[list(c)]])), c) for c in itertools.combinations(range(len(yuk)), k)]
        w.append(min(z)[0])
        best.append(min(z)[1])
    return [b - a for a, b in itertools.pairwise(w)], best


def evaluate(t, s, full=False):
    """Everything asked of S: a dictionary of orders (>= BIG / 2: absent up to K)."""
    hl = t.low("H L", s)
    r = {}
    p = np.array([i for i in t.hx[2] if t.g["H L"][0][i][0][0] != HU])
    hu = [i for i in t.hx[2] if i not in p][0]
    m = hl[np.ix_(p, t.lx[1])]
    r["mu entries"] = int(hl[hu, t.lx[1]].min())
    miss = weight(m) // BIG
    cof = np.array([weight(np.delete(m, j, 1)) for j in range(m.shape[1])])
    mix = cof - cof.min()                                             # order of L_j inside the light H_d
    r["Hd"] = [(t.g["H L"][1][j][0][0], int(z)) for j, z in zip(t.lx[1], mix, strict=True) if z < BIG / 2]
    m2 = hl[np.ix_(t.hx[1], t.lx[2])]
    miss += weight(m2) // BIG + weight(hl[np.ix_(t.hx[0], t.lx[0])]) // BIG
    d, u, e, w3 = (t.low(o, s) for o in ("db d", "ub u", "eb e", "W3 W3"))
    w3 = np.minimum(w3, w3.T)
    miss += sum(weight(z) // BIG for z in (d, u, e, w3))
    r["massless pairs"] = int(miss)
    up, _ = lightest(u, t.low("up", s)[:, :, 0])
    dn, who = lightest(d, np.minimum((t.low("down", s) + mix[None, None, :]).min(2), 10 * BIG))
    r["up"], r["down"], r["Q of the bottom"] = up, dn, t.g["Q u H"][0][who[0][0]][0][0]
    lep = (t.low("lep", s) + mix[None, :, None]).min(1)                # rows: L with X = 2
    # charged leptons: rows eb, H with X = 1 (their charged part pairs with L) ; columns e, L
    ne, nl = e.shape[1], len(t.lx[2])
    top = np.block([[e, np.full((len(e), nl), 10 * BIG)], [np.full((len(m2), ne), 10 * BIG), m2]])
    # light Yukawa entry L_i e_j: add it as "one more pair": columns e_j and L_i both used. Work with the square matrix.
    r["lepton"] = lepton(e, m2, lep)
    del top
    nn, nu = t.low("NN", s), t.low("nu", s)
    r["neutrino"], r["singlets massless"] = neutrino(nn, m2, nu)
    return r


def lepton(e, hl, y):
    """Orders of the 3 light charged lepton Yukawas. Square matrix: rows (eb, L), columns (e, H): L_i e_j is a Yukawa entry."""
    n1, n2 = e.shape
    h, el = hl.shape
    out, w = [], [weight(e) + weight(hl)]
    base = np.full((n1 + el, n2 + h), 100 * BIG)
    base[:n1, :n2] = e
    base[n1:, n2:] = hl.T
    base[n1:, :n2] = np.minimum(y, 10 * BIG) + 5 * BIG                 # each Yukawa costs 5 BIG: counted below
    for k in range(1, 4):
        # k Yukawa entries: add 3 - k dummy rows/columns that absorb light fields for free
        d = 3 - k
        m = np.full((n1 + el + d, n2 + h + d), 100 * BIG)
        m[: n1 + el, : n2 + h] = base
        m[n1: n1 + el, n2 + h:] = 0
        m[n1 + el:, :n2] = 0
        w.append(weight(m) - 5 * BIG * k)
    for a, b in itertools.pairwise(w):
        out.append(b - a)
    return out


def neutrino(nn, hl, y):
    """Orders of the Dirac Yukawas: rows (N of X = 1, L), columns (N of X = 2, H)."""
    n1, n2 = nn.shape
    h, el = hl.shape
    lost = weight(nn) // BIG
    base = np.full((n1 + el, n2 + h), 100 * BIG)
    base[:n1, :n2] = nn
    base[n1:, n2:] = hl.T
    base[n1:, :n2] = np.minimum(y, 10 * BIG) + 5 * BIG
    w = [weight(nn) + weight(hl)]
    for k in range(1, 4):
        d = 3 - k
        m = np.full((n1 + el + d, n2 + h + d), 100 * BIG)
        m[: n1 + el, : n2 + h] = base
        m[n1: n1 + el, n2 + h:] = 0
        m[n1 + el:, :n2] = 0
        w.append(weight(m) - 5 * BIG * k)
    return [b - a for a, b in itertools.pairwise(w)], int(lost)


def cost(t, s, target=13):
    f = t.flat(s)
    if not f:
        return 60 + max(0, 30 - bin(s).count("1")) * 0.5, None, s
    r = evaluate(t, f)
    z = 6 * r["massless pairs"] + 4 * max(0, 7 - r["mu entries"])
    z += 6 * max(0, r["up"][0]) if r["up"][0] < 20 else 60
    for o, w in (("down", 2), ("lepton", 2)):
        z += w * min(12, max(0, r[o][0] - 4))
    z += 1.5 * (r["Q of the bottom"] != 59)
    z += 1.5 * max(0, target - r["neutrino"][0])
    return z, r, f


def anneal(t, steps, seed, start=None, hot=6):
    rng = np.random.default_rng(seed)
    s = t.start if seed % 2 == 0 else int(sum(1 << b for b in range(50)))
    for v in t.twin:
        if seed % 2:
            s &= ~(1 << int(rng.choice(v)))
    s = start or s
    z, r, f = cost(t, s)
    s, best = f, (z, f, r)
    for n in range(steps):
        temp = hot * (1 - n / steps) + 0.3
        q = s
        for _ in range(int(rng.integers(1, 4))):
            q ^= 1 << int(rng.integers(50))
        for v in t.twin:
            if all(q >> b & 1 for b in v):
                q &= ~(1 << int(rng.choice(v)))
        y, r, f = cost(t, q)
        if y <= z or rng.random() < np.exp((z - y) / temp):
            s, z = f, y
        if y < best[0]:
            best = y, f, r
    return best


def main(k=6, steps=4000, seeds=4, out=None, first=0, warm=None):
    t0 = time.time()
    t = Tables(k)
    print({o: len(v[1]) for o, v in t.t.items()}, f"{time.time() - t0:.0f} s", flush=True)
    print("39 vevs:", evaluate(t, t.start))
    res, old = [], []
    if warm:                                                          # start from stored sets, best first
        old = sorted((json.loads(x) for x in Path(warm).read_text().splitlines()), key=lambda x: x["cost"])
        old = [sum(1 << t.keys.index(tuple(q)) for q in x["set"]) for x in old]
    for seed in range(int(first), int(first) + seeds):
        z, s, r = anneal(t, steps, seed, old[seed % len(old)] if old else None, 2.5 if old else 6)
        res.append({"seed": seed, "cost": z, "set": [t.keys[b] for b in range(50) if s >> b & 1], **(r or {})})
        print(seed, round(z, 1), bin(s).count("1"), r, f"{time.time() - t0:.0f} s", flush=True)
    if out:
        Path(out).write_text("\n".join(json.dumps(x) for x in res) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(*map(int, a[:3]), *a[3:])
