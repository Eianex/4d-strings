# ruff: noqa: E501, E741
"""build-only0: string 0 with a proton parity: the fields that give the Q pair, the octet and the triplet their masses are asked on, and D = F = 0 is solved once  (report build-only0.md)

solve LIST SECONDS SEED FLOOR CAP OUT.npy [ASK]  : exact points; ASK = all, or `Q` for the fields of the Q mass alone
block LIST [CAP]              : which products stop the Q mass, each product of the superpotential alone (no cancellation): integer programme over the fields that are on
read LIST TRIES OUT.npy [CAP] : the points that exist if the one product BLOCK is zero: masses and forces, nothing moved
Environment: PAR = parity, HIGGS=1 = one Higgs pair without mass, OFF = fields kept at zero (numbers with commas).  Coefficients: +-1 at three fields; at four and six drawn around the size computed for M65, with the products of six U and of six t put to zero
"""

import collections
import itertools
import os
import sys
import time

import numpy as np
from build_light import UNIT, Group, Masses, Str, Sys, Vacuum, even, newton
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here
from scipy.optimize import Bounds, LinearConstraint, milp

SCALE = {4: 2 * 2.235 / 2**.5 / 4.47, 6: 8 * 1.861 / 2**.5 / 44.7}               # size computed over size drawn in build_light
NEED = {"Q": (282, 424, 288, 399), "trip": (282, 424, 288, 399, 318, 117, 116, 159, 245, 340), "all": (282, 424, 288, 399, 318, 246, 116, 117, 179, 172)}

BLOCK = {(117, 179, 246, 288, 403, 407), (117, 179, 246, 295, 399, 407), (117, 179, 246, 302, 399, 403)}      # one invariant product, three colour components
JOIN = (288, 295, 302), (399, 403, 407), (318, 322), (424, 428)                   # components of a fusing field: equal sizes


def system(path, seed):
    S = Str(path, 0)
    s = Sys(S, Group(S), even(S), int(seed))
    kind = np.array([S.s.tag(S.fa[a]).split("/")[0].split("(")[0] for a in s.E])
    for n in (4, 6):
        M, c = s.terms[n]
        k = kind[M]
        c = np.where((k == "U").all(1) | (k == "t").all(1) & (n == 6), 0, c * SCALE[n])
        s.terms[n] = M[c != 0], c[c != 0]
    m = Masses(s)
    for b in m.b.values():
        for n in (2, 4):
            if n in b[3]:
                at, N, c = b[3][n]
                b[3][n] = at, N, c * SCALE[n + 2]
    return S, s, m


def tell(S, s, v, t, short=False):
    val = collections.defaultdict(float)
    for a, x in zip(s.E, abs(v.p), strict=True):
        val[int(S.fa[a])] = max(val[int(S.fa[a])], float(x))
    m = collections.defaultdict(list)
    for x, k in sorted(v.items):
        m[k].append(f"{x * 2.41e18:.0e}")
    print("  cost", np.round(v.cost(), 1), "without mass", {k: z for k, z in v.zero.items() if z}, "extra U(1)s", v.extra, "largest", abs(v.p).max().round(3), "top", t[1].round(3), "| Q", m["Q"], "octet", m["octet matter"], "triplet", m["triplet matter"], "d", m["d"][:3], "L", m["L"][:3], "e", m["e"][:3], flush=True)
    if not short:
        print("    values", {k: round(x, 3) for k, x in sorted(val.items()) if x > 1e-6})
    for ms in (1e6, 1e8):
        a, M, _, y = v.forces(ms)
        print("    superpartners", f"{ms:.0e}", "1/alpha", None if a is None else a.round(1), f"{M:.1e}", "top asked", y and round(float(y), 2))


def solve(path, secs, seed, floor, cap, out, ask="all"):
    S, s, m = system(path, seed)
    print("parity", os.environ["PAR"], "states", len(s.E), "terms", {n: len(x[0]) for n, x in s.terms.items()}, "net", m.net, flush=True)
    g, where = s.g, {}
    for i, a in enumerate(s.E):
        where.setdefault(int(S.fa[a]), []).append(i)
    s.ask = [(np.array([i for i, a in enumerate(s.E) if g.of[a] == g.of[s.E[where[f][0]]]]) if f in (288, 399, 424, 318) else np.array(where[f]), float(floor)) for f in NEED[ask]]
    s.mu = m if "HIGGS" in os.environ else None
    off = np.isin([S.fa[a] for a in s.E], [int(x) for x in os.environ.get("OFF", "").split(",") if x])
    if off.any():                                                                 # states kept at zero by hand; their F is still asked
        w, V = np.linalg.svd(s.B[off])[1:]
        s.B = s.B @ V[int((w > 1e-9).sum()):].T
        s.B[off], s.n = 0, s.B.shape[1]
    rng, t0, k, L, miss = np.random.default_rng(int(seed)), time.time(), 0, [], []
    while time.time() - t0 < float(secs):
        k += 1
        y, e = newton(s, rng.normal(size=2 * s.n) * .5 * float(cap), float(cap), 150)
        miss.append(e)
        if e < 1e-10:
            v = Vacuum(m, s.B @ (y[:s.n] + 1j * y[s.n:]))
            L.append((v, v.yukawa()))
    print("starts", k, "exact points", len(L), "least miss", f"{min(miss):.0e}")
    for q in ("Q", "u", "d", "L", "e", "octet", "triplet"):
        print("  ", q, "without mass", dict(sorted(collections.Counter(v.zero[q] for v, _ in L).items())))
    L.sort(key=lambda x: sum(x[0].cost()) + 5 * x[0].extra + 20 * (x[1][0] < .3))
    for v, t in L[:5]:
        tell(S, s, v, t, True)
    if L:
        np.save(out, np.array([v.p for v, _ in L]))


class Alone:
    """fields on or off so that D = 0 and every derivative of every product is zero by itself; the products named in `free` are let go"""

    def __init__(self, path, cap):
        self.S, self.s, self.m = system(path, 0)
        S, s = self.S, self.s
        self.fid = np.array([int(S.fa[a]) for a in s.E])
        self.F = sorted(set(self.fid))
        self.P = np.array([S.X[s.E][self.fid == f][0] for f in self.F])
        self.T = {k: sorted({tuple(sorted(int(self.fid[i]) for i in r)) for r in M}) for k, (M, _) in s.terms.items()}
        self.tr, self.cap = S.s.s.m @ S.s.s.X, float(cap)
        roots, nm = {tuple(r) for r in np.round(S.s.s.roots, 4).tolist()}, S.s.s.nm
        self.pairs = [(i, j) for i, j in itertools.combinations(range(len(self.F)), 2) if nm[self.F[i]] == nm[self.F[j]] and tuple((np.round(self.P[i] - self.P[j], 4) + 0.).tolist()) in roots and not any(self.F[i] in q and self.F[j] in q for q in JOIN)]

    def go(self, must, free=None, weight=None, floor=.03):
        """free None: count the fewest products of six that have to go; weight: which fields one would like on"""
        F, n, T6 = self.F, len(self.F), self.T[6]
        ix, N, A, lo, hi = {f: i for i, f in enumerate(F)}, 2 * n + len(T6), [], [], []

        def add(r, a, b):
            v = np.zeros(N)
            for k, x in r:
                v[k] += x
            A.append(v), lo.append(a), hi.append(b)

        for i in range(n):
            add([(i, 1), (n + i, -self.cap**2 / UNIT)], -np.inf, 0)
            add([(i, 1), (n + i, -floor**2 / UNIT)], 0, np.inf)
        for k in range(self.P.shape[1]):
            add([(i, self.P[i, k]) for i in range(n)], -self.tr[k], -self.tr[k])
        for q in JOIN:
            for f in q[1:]:
                add([(ix[q[0]], 1), (ix[f], -1)], 0, 0)
        for i, j in self.pairs:
            add([(n + i, 1), (n + j, 1)], -np.inf, 1)
        for t, a in [(t, None) for k in (3, 4) for t in self.T[k]] + [(t, 2 * n + a) for a, t in enumerate(T6)]:
            for x in set(t):
                r = list(t)
                r.remove(x)
                add([(n + ix[y], 1) for y in set(r)] + ([(a, -1)] if a else []), -np.inf, len(set(r)) - 1)
        lb, ub = np.zeros(N), np.r_[np.full(n, np.inf), np.ones(N - n)]
        lb[[n + ix[f] for f in must]] = 1
        if free is not None:
            ub[[2 * n + a for a, t in enumerate(T6) if t not in free]] = 0
        c = np.r_[np.zeros(2 * n), np.ones(len(T6))] if weight is None else np.r_[np.zeros(n), -weight, np.zeros(len(T6))]
        r = milp(c, integrality=np.r_[np.zeros(n), np.ones(N - n)], bounds=Bounds(lb, ub), constraints=LinearConstraint(np.array(A), lo, hi), options={"time_limit": 20})
        if r.x is None:
            return "impossible" if r.status == 2 else r.message
        return {f: float(np.sqrt(r.x[ix[f]] * UNIT)) for f in F if r.x[n + ix[f]] > .5}, [t for a, t in enumerate(T6) if r.x[2 * n + a] > .5]


def block(path, cap=.7):
    w = Alone(path, cap)
    print("parity", os.environ["PAR"], "products", {k: len(t) for k, t in w.T.items()})
    print("four fields of the Q mass, no product let go:", w.go(NEED["Q"], ()))
    print("fewest to let go:", w.go(NEED["Q"]))
    print("only the one invariant product let go:", w.go(NEED["Q"], BLOCK))
    for f in NEED["Q"]:
        print("without", f, "none let go:", w.go([x for x in NEED["Q"] if x != f], ()))
    for k in ("trip", "all"):
        if set(NEED[k]) <= set(w.F):                                              # the other parity renames these fields
            print("with the fields of", k, "too, all of six let go:", w.go(NEED[k]))


def read(path, tries, out, cap=.3):
    w = Alone(path, cap)
    rng, seen, L = np.random.default_rng(0), set(), []
    for _ in range(int(tries)):
        r = w.go(NEED["Q"], BLOCK, rng.exponential(size=len(w.F)))
        if isinstance(r, str) or tuple(r[0]) in seen:
            continue
        seen.add(tuple(r[0]))
        p = np.array([r[0].get(int(f), 0.) for f in w.fid], complex)
        M, c = w.s.terms[6]
        k = np.array([tuple(sorted(int(w.fid[i]) for i in x)) not in BLOCK for x in M])
        w.s.terms[6] = M[k], c[k]
        push = abs(w.s.W(p, False)[0]).max()
        w.s.terms[6] = M, c
        v = Vacuum(w.m, p)
        L.append((v, v.yukawa(), push))
    print("different sets of fields", len(L), "largest F left", max((x[2] for x in L), default=None))
    for q in ("Q", "u", "d", "L", "e", "octet", "triplet"):
        print("  ", q, "without mass", dict(sorted(collections.Counter(v.zero[q] for v, _, _ in L).items())))
    a = [f[0] for f in (v.forces(1e8) for v, _, _ in L) if f[0] is not None]
    print("   superpartners at 1e8: smallest gap between the three 1/alpha", min((float(np.ptp(x)), *x.round(1).tolist()) for x in a), "of", len(a))
    print("   U(1)s left over", dict(collections.Counter(v.extra for v, _, _ in L)))
    L.sort(key=lambda x: sum(x[0].zero.values()) + 5 * x[0].extra + 5 * (x[1][0] < .3))
    for v, t, _ in L[:4]:
        tell(w.S, w.s, v, t)
    np.save(out, np.array([v.p for v, _, _ in L]))


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    dict(solve=solve, block=block, read=read)[sys.argv[1]](*sys.argv[2:])
