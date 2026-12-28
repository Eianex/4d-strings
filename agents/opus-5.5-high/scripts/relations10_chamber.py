# ruff: noqa: E501, E741
r"""Can a limit point without neutral products be isolated and keep J finite?  Counts with the hidden symmetry in, no coefficient (task relations-10, part 5).

At such a point p all fields on have y.c > 0 for a charge y.  Let S(y) be ALL class-0 fields with y.c > 0.  F = 0 on S(y), modulo the gauge motions with y.root >= 0, has at every point dimension at least
    I(y) = #{class 0, y.c > 0} - (U(1)s + #{class-0 roots, y.root > 0}) - #{class t, y.f < 0} + #{class-t roots, y.root < 0}.
The last term: a hidden root of the class of W gives sum_X F_X (root v)_X = 0, an identity between the F equations (relations9_isolated.py left it out).
J = det Y_e / det Y_d x masses^w needs, besides the heavy pairs, the three light families in Y_d and Y_e: `sector` blocks (d and Q-partners against Q and d-partners; L and e-partners against e and L-partners).
Search (annealing, products of at most 8 vevs, 7 with a pair): S inside S(y); cost = missing masses + F with one product alone + free directions.   No certificate.
Run: python FILE DEFS CACHE LABELS SETS.json KEY SECONDS SEED [1|0] [all]     1: the light families must get Y_d and Y_e too, 0: only the heavy pairs (what the forces need); all: every stored character of KEY, SECONDS for each      (data/relations10_chamber.json)
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
from relations3_hidden import load
from relations9_full import Full, supports
from relations9_lib import Case, Content, contents
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching as matching

Q, U, D, L, E = (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)
bar = lambda t: (t[1], t[0], t[2], -t[3])  # noqa: E731
DATA = Path(__file__).resolve().parents[1] / "data"


def bits(s):
    return np.uint64(sum(1 << int(k) for k in s))


class Chamber:
    def __init__(self, key, x, cl, cs, ct, families=True):
        self.c = c = Content(cs[key])
        self.q = q = Case(c, x)
        x = np.array(x)
        self.C, self.f, self.T, n = q.C.astype(float), q.f[q.tee].astype(float), q.T.astype(float), len(q.zero)
        assert n < 64
        self.r = np.linalg.matrix_rank(self.C)
        comp = [tuple(z) for z in cs[key]["comp"]]
        self.name = [f"{comp[i][0]}.{comp[i][1]}" for i in range(len(comp))]
        neu, z0, zt = c.neu, {i: k for k, i in enumerate(q.zero)}, {i: k for k, i in enumerate(q.tee)}
        self.roots = []                                                          # (class, charge, [(source among class 0, target place)])
        for _, e in ct.generators():
            a = np.argwhere(np.abs(e) > 1e-9)
            d = c.co[neu[a[0][0]]] - c.co[neu[a[0][1]]]
            w = int((d[c.free] @ x + 3 * c.s * d[c.tors[0]]) % 9)
            to = z0 if w == 0 else zt
            self.roots.append((w, d[c.free].astype(float), [(z0[neu[i]], to[neu[j]]) for j, i in a if neu[i] in z0 and neu[j] in to] if w in (0, 3) else []))
        self.nu = n - self.r - sum(w == 0 for w, *_ in self.roots) - len(self.f) + sum(w == 3 for w, *_ in self.roots)
        g = Full(q, 8, only="mass")
        prod = lambda h, least: supports(g.p(h, least)) if h.any() else [()]     # noqa: E731
        self.F, self.ex = [], []
        for X in q.tee:
            m = g.p(-q.f[X], 1)
            self.ex.append(np.array([v for v in m if v.sum() > 1], float).reshape(-1, n))
            self.F.append((np.array([bits(np.flatnonzero(v)) for v in m if v.sum() > 1], np.uint64), {int(np.argmax(v)) for v in m if v.sum() == 1}))
            # linear terms of an off field t: products with t once
        self.lin = [[bits(s) for s in map(np.flatnonzero, g.p(-q.f[X], 2))] for X in q.tee]
        F = lambda t, w: [i for i, z in enumerate(c.type) if z == t and q.cl[i] == w % 9]  # noqa: E731
        hd = F(L, cl[6])
        pair = lambda i, j: prod(-q.f[i] - q.f[j], 1)  # noqa: E731
        yuk = lambda i, j: [s for h in hd for s in prod(-q.f[i] - q.f[j] - q.f[h], 1)]  # noqa: E731
        none = lambda i, j: []  # noqa: E731
        self.blocks = []
        sect = {"down": ([(F(D, cl[2]), "a"), (F(bar(Q), 3 - cl[0]), "b")], [(F(Q, cl[0]), "a"), (F(bar(D), 3 - cl[2]), "b")], {"aa": yuk, "ab": pair, "ba": pair, "bb": none}),
                "lepton": ([(F(L, cl[3]), "a"), (F(bar(E), 3 - cl[4]), "b")], [(F(E, cl[4]), "a"), (F(bar(L), 3 - cl[3]), "b")], {"aa": yuk, "ab": pair, "ba": pair, "bb": none})}
        done = {("Q", cl[0] % 9), ("d", cl[2] % 9), ("L", cl[3] % 9), ("e", cl[4] % 9)}
        if not families:
            sect, done = {}, set()
        for k, (R, Cc, how) in sect.items():
            rows, cols = ([(i, s) for z, s in A for i in z] for A in (R, Cc))
            self.blocks.append((k, len(cols), [[self.pack(how[a + b](i, j)) for j, b in cols] for i, a in rows]))
        for k, w, R, Sx, need in q.blocks:
            if (k, w) not in done:
                self.blocks.append((f"{k}{w}", need, [[self.pack(pair(i, j)) for j in Sx] for i in R]))
        self.need = sum(b[1] for b in self.blocks)

    @staticmethod
    def pack(s):
        return np.array([bits(z) for z in s], np.uint64)

    def index(self, y):
        a = {w: sum((v @ y > 0) if w == 0 else (v @ y < 0) for u, v, _ in self.roots if u == w) for w in (0, 3)}
        return int((self.C @ y > 0).sum()) - self.r - a[0] - int((self.f @ y < 0).sum()) + a[3]

    def implied(self, S, on, rng):
        """One equation per identity, by elimination: it follows from the others where every field of S is on."""
        A = np.zeros((0, len(self.F)))
        for w, _, h in self.roots:
            if w == 3:
                v = np.zeros(len(self.F))
                for i, j in h:
                    if S[i] and on[j]:
                        v[j] = rng.normal()
                if v.any():
                    A = np.vstack([A, v])
        out = set()
        for r in range(len(A)):
            c = int(np.argmax(np.abs(A[r])))
            if abs(A[r, c]) > 1e-9:
                out.add(c)
                for k in range(r + 1, len(A)):
                    A[k] -= A[k, c] / A[r, c] * A[r]
        return out

    def count(self, y, off):
        """(missing masses, lonely F, free directions, excess of F inside the set, dimension inside, index)"""
        up = self.C @ y > 0
        S = up & ~off
        out = ~bits(np.flatnonzero(S))
        miss = 0
        for _, need, b in self.blocks:
            M = np.array([[bool(len(m)) and bool(((m & out) == 0).any()) for m in r] for r in b], int)
            miss += max(0, need - int((matching(csr_matrix(M)) >= 0).sum()) if M.any() else need)
        felt = [((m & out) == 0).sum() if len(m) else 0 for m, _ in self.F]
        on = np.array(felt) > 0
        lonely = int((np.array(felt) == 1).sum())
        ident, gauge, move = 0, self.r, 0
        for w, v, h in self.roots:
            if w == 3 and any(S[i] and on[j] for i, j in h):
                ident += 1
            if w == 0 and v @ y > 0:
                hit = [j for i, j in h if S[i] and up[j]]
                gauge += bool(hit) and all(S[j] for j in hit)
                move += bool(hit) and not all(S[j] for j in hit)
        short = 0
        if not miss and not lonely:                                              # Rado: one random combination of the differences of exponents per equation, without the equations implied by the identities
            rng, D = np.random.default_rng(1), []
            for X in np.flatnonzero(on):
                e = self.ex[X][(self.F[X][0] & out) == 0]
                D.append(rng.normal(size=len(e) - 1) @ (e[1:] - e[0]))
            if D:
                tied = self.implied(S, on, rng)                                  # equations that follow from the others by the identities
                left = [d for d, X in zip(D, np.flatnonzero(on), strict=True) if X not in tied]
                short = len(left) - int(np.linalg.matrix_rank(np.array(left), 1e-8)) if left else 0
        dim = int(S.sum()) - gauge - (int(on.sum()) - ident)
        t = np.flatnonzero(up & off)
        held = 0
        if len(t):
            bt = np.uint64(1) << t.astype(np.uint64)
            M = [[any((s & out) == b and s != b for s in self.lin[X]) for b in bt] for X in range(len(self.F)) if not on[X]]
            held = int((matching(csr_matrix(np.array(M, int))) >= 0).sum()) if M and np.any(M) else 0
        return miss, lonely, max(max(dim, 0) + max(len(t) - move - held, 0), self.index(y)), max(-dim, 0) + short, dim, int(up.sum())   # at least I(y): an identity can also tie the F that hold the off fields

    def flat(self, y, off):
        a = self.C[(self.C @ y > 0) & ~off]
        return len(a) >= self.r and np.linalg.matrix_rank(a) == self.r and linprog(np.zeros(len(a)), A_eq=a.T, b_eq=-self.T / 50, bounds=[(1e-4, None)] * len(a), method="highs").status == 0


def hunt(o, seconds, seed, starts=()):
    rng, t0, n, m = np.random.default_rng(seed), time.time(), o.C.shape[1], len(o.C)
    sc, best, seen = 3 / np.maximum(np.abs(o.C).max(0), 1), {}, {}
    cost = lambda v: 3 * v[0] + 2.5 * v[1] + v[2] + 1.5 * v[3]  # noqa: E731
    steps = 20000
    while time.time() - t0 < seconds:
        y = rng.normal(size=n) * sc
        y *= -np.sign(y @ o.T)
        off = rng.random(m) < rng.choice([0, 0.1, 0.3])
        hot = 1.5
        if len(starts) and rng.random() < 0.5:                                   # from a set of relations-9, less heat
            (y, off), hot = starts[rng.integers(len(starts))], 0.7
        v = o.count(y, off)
        for it in range(steps):
            tau = hot * (1 - it / steps) + 0.12
            z, w = y, off
            if rng.random() < 0.5:
                z = y + rng.normal(size=n) * sc * rng.choice([0.03, 0.1, 0.4]) * (rng.random(n) < rng.choice([0.15, 0.5, 1]))
                if z @ o.T >= 0:
                    continue
            if z is y or rng.random() < 0.3:
                w = off.copy()
                w[rng.integers(m, size=rng.integers(1, 3))] ^= True
            u = o.count(z, w)
            if cost(u) <= cost(v) or rng.random() < np.exp((cost(v) - cost(u)) / tau):
                y, off, v = z, w, u
                if not v[0] + v[1] + v[3] and v[2] <= 3:
                    k = tuple(np.flatnonzero((o.C @ y > 0) & ~off).tolist())
                    if k not in seen and len(seen) < 400 and o.flat(y, off):
                        seen[k] = v[2], np.flatnonzero((o.C @ y > 0) & off).tolist()
                        o.seen = seen
                for k in ((v[0], v[1] + v[3]),):
                    if sum(k) <= 3 and (k not in best or v[2] < best[k][0]) and o.flat(y, off):
                        best[k] = v[2], np.flatnonzero((o.C @ y > 0) & ~off).tolist(), v, o.index(y)
            if time.time() - t0 > seconds:
                break
    return best


def main(defs, cache, labels, sets, key, seconds, seed, families="1", every=""):
    cs, ct = contents(cache), load(defs, key, labels)
    z9 = json.loads((DATA / "relations9_isolated.json").read_text())[key]
    path = DATA / "relations10_chamber.json"
    res = json.loads(path.read_text()) if path.exists() else {"note": __doc__}
    for r in json.load(open(sets))[key]:
        if not every and r["x"] != z9["x"]:
            continue
        o = Chamber(key, r["x"], r["cl"], cs, ct, families == "1")
        old, starts = [], []
        if not every:                                                            # the best sets of relations-9 with the corrected count
            for S, *_ in z9["starts"]:
                y = linprog(np.zeros(o.C.shape[1]), A_ub=-o.C[S], b_ub=-np.ones(len(S)), bounds=[(None, None)] * o.C.shape[1], method="highs").x
                y = y + 1e-6 * np.random.default_rng(1).normal(size=len(y))
                off = np.ones(len(o.C), bool)
                off[S] = False
                old.append([len(S), *o.count(y, off), o.index(y)])
                starts.append((y, off))
        b = hunt(o, float(seconds), int(seed), starts)
        rec = {"x": r["x"], "light": r["p"], "index nu": o.nu, "light families asked too": families == "1", "masses asked": o.need, "relations-9 sets: size, (missing, lonely, free, excess, dimension, fields with y > 0), I(y)": old,
               "best (missing; lonely + excess): free, fields, counts, I(y)": {f"{k[0]};{k[1]}": [v[0], [o.name[o.q.zero[i]] for i in v[1]], list(map(int, v[2])), v[3]] for k, v in sorted(b.items())}, "seconds": float(seconds),
               "solvable by rank, every mass, at most 3 free: [free, fields, off fields with y > 0]": sorted([[int(a), [o.name[o.q.zero[i]] for i in k], [o.name[o.q.zero[i]] for i in b]] for k, (a, b) in getattr(o, "seen", {}).items()], key=lambda z: z[0])[:60]}
        res.setdefault(key, []).append(rec)
        path.write_text(json.dumps(res, default=int) + "\n")
        print(key, r["p"], "families", families, "nu", o.nu, "asked", o.need, "| relations-9:", old, "| best", {k: (v[0], len(v[1]), v[2], v[3]) for k, v in sorted(b.items())}, "| at most 3 free", len(getattr(o, "seen", {})), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
