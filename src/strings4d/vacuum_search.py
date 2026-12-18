"""Smarter vacuum search for the exotic masses of the k_Y = 5/3 points (R200-, astra's line #130).

Author: opus-5.5-high (2026-12-16). Note: notes/astra-line10.md. Builds on exotic_masses (R175).

R175 found, at P2, a D-flat vev set of 33 SM singlets with no F-term source up to degree 4 in
which every fractionally charged exotic gets a mass (generic rank of the mass matrices up to
degree 8). Its random greedy search reached at most 102 of 127 pairings when sources were
excluded up to degree 6. Here the same conditions are attacked with a precompute-then-search
strategy:

* `Finder`: every multiset of candidate vevs with a given charge sum, vectorized (a random
  integer linear hash of the 24 charges, then an exact integer check), with the selection rules
  of `exotic_masses.rules_ok` vectorized (`Finder.rules`; test: same verdict on every row);
* `invariant_monomials`: rule-passing gauge-invariant monomials among the candidates up to
  degree 8 (degree 7 and 8 as one or two single fields plus two halves of size 3);
* `forbidden_family`: the F-flatness condition "no source up to degree d0" as a monotone
  family of forbidden subsets (a set of vevs is allowed iff it contains none of them): for
  every invariant monomial of degree <= d0 its support (all fields with vev: F of each of them
  is non-zero) and, for every field that appears exactly once, the rest (that field without
  vev: its own F is non-zero). Pairs of vevs in one multiplet of a broken factor are added
  (the conflict rule of exotic_masses);
* `edge_supports`: for every mass entry X_i Xbar_j, the minimal supports of the rule-passing
  vev multisets that switch it on (degree <= dmass);
* `VacuumProblem`: flat support (one LP: the D-flat cone with the anomalous FI term cancelled),
  the generic rank of every mass matrix (bipartite matching; for the self-conjugate (1,2)_0
  class the antisymmetric mass matrix X_i X_j eps, whose generic rank is twice a maximum
  matching of the general graph: Edmonds via networkx);
* `local_search`: simulated annealing over vev sets (add with repair, remove), keeping the set
  allowed, scored lexicographically (fractional pairs first).

Every vacuum reported in the note is then re-checked with the exact functions of
exotic_masses (f_sources, d_flat_weights, conflict_free, mass_rank): tests/test_astra_line10.py.
"Allowed" means not forbidden by the selection rules; coefficients are generic, not computed.
"""

from __future__ import annotations

import itertools
import math
import random
import time
from collections import Counter

import numpy as np

import strings4d.exotic_masses as E

SC = 72          # charges times SC are integers (as in exotic_masses.VevTable)


# ------------------------------------------------------------------ multisets of vevs

class Finder:
    """Multisets of the fields C by their summed u1 charge (sizes up to 2 * half), vectorized.
    levels[k] = (rows of sorted index k-tuples, hashes), sorted by hash."""

    def __init__(self, C, half: int = 3, seed: int = 12345):
        self.C = C
        rng = np.random.default_rng(seed)
        self.A = rng.integers(-2 ** 20, 2 ** 20, size=24)
        self.q = np.array([[int(x * SC) for x in f.u1] for f in C], dtype=np.int64)
        assert all((x * SC).denominator == 1 for f in C for x in f.u1)
        self.h = self.q @ self.A
        self.t = np.array([f.t for f in C], dtype=np.int64)
        self.r = np.array([[int(x * 6) for x in f.rb] for f in C], dtype=np.int64)
        assert all((x * 6).denominator == 1 for f in C for x in f.rb)
        self.levels = []
        for k in range(half + 1):
            if k:
                ms = np.array(list(itertools.combinations_with_replacement(range(len(C)), k)),
                              dtype=np.int16)
                hh = self.h[ms].sum(axis=1)
            else:
                ms = np.zeros((1, 0), dtype=np.int16)
                hh = np.zeros(1, dtype=np.int64)
            o = np.argsort(hh, kind="stable")
            self.levels.append((ms[o], hh[o]))

    def key(self, u1) -> np.ndarray:
        return np.array([int(x * SC) for x in u1], dtype=np.int64)

    def _join(self, m1, h1, m2, h2, target_hash):
        need = target_hash - h1
        lo = np.searchsorted(h2, need, "left")
        hi = np.searchsorted(h2, need, "right")
        cnt = hi - lo
        a = np.nonzero(cnt)[0]
        if not len(a):
            return np.zeros((0, m1.shape[1] + m2.shape[1]), dtype=np.int16)
        ra = np.repeat(a, cnt[a])
        offs = np.arange(len(ra)) - np.repeat(np.cumsum(cnt[a]) - cnt[a], cnt[a])
        rb = np.repeat(lo[a], cnt[a]) + offs
        return np.concatenate([m1[ra], m2[rb]], axis=1)

    def find_k(self, tv: np.ndarray, k: int) -> np.ndarray:
        """Every multiset (sorted row) of size k with charge sum exactly tv (scaled)."""
        half = len(self.levels) - 1
        th = int(tv @ self.A)
        if k <= 2 * half:
            k1 = k // 2
            m1, h1 = self.levels[k1]
            m2, h2 = self.levels[k - k1]
            ms = self._join(m1, h1, m2, h2, th)
        else:
            assert k <= 2 * half + 2, "raise half"
            me, he = self.levels[k - 2 * half]
            m3, h3 = self.levels[half]
            parts = []
            for e in range(len(he)):
                j = self._join(m3, h3, m3, h3, th - int(he[e]))
                if len(j):
                    parts.append(np.concatenate([np.repeat(me[e:e + 1], len(j), axis=0), j],
                                                axis=1))
            ms = np.concatenate(parts) if parts else np.zeros((0, k), dtype=np.int16)
        if not len(ms):
            return ms.reshape(0, k)
        ms = np.unique(np.sort(ms, axis=1), axis=0)
        return ms[(self.q[ms].sum(axis=1) == tv).all(axis=1)]

    def rules(self, ext, ms: np.ndarray) -> np.ndarray:
        """exotic_masses.rules_ok(...) == 'pass' for the externals ext plus each row of ms."""
        k = ms.shape[1]
        tsum = self.t[ms].sum(axis=1) + sum(f.t for f in ext)
        r_ext = np.array([sum(int(f.rb[i] * 6) for f in ext) for i in range(3)], dtype=np.int64)
        rsum = self.r[ms].sum(axis=1) + r_ext
        ok = tsum % 6 == 0
        if k + len(ext) == 3:
            ok &= (rsum == 6).all(axis=1)
        ok &= (rsum[:, 1] - 6) % 18 == 0                        # rule B
        ts = self.t[ms]
        ext_t = {f.t for f in ext}
        has3 = (ts == 3).any(axis=1) | (3 in ext_t)
        has24 = ((ts == 2) | (ts == 4)).any(axis=1) | bool(ext_t & {2, 4})
        ok &= has3 | ((rsum[:, 0] - 3 * rsum[:, 2] - 6) % 18 == 0)   # rule A
        ok &= has24 | ((rsum[:, 0] - 3 * rsum[:, 2]) % 12 == 0)      # rule C
        return ok

    def find(self, ext, kmin: int, kmax: int) -> dict:
        """{k: rows}: rule-passing multisets of size k (kmin <= k <= kmax) completing ext to a
        gauge-invariant monomial."""
        tv = -sum((self.key(f.u1) for f in ext), np.zeros(24, dtype=np.int64))
        out = {}
        for k in range(kmin, kmax + 1):
            ms = self.find_k(tv, k)
            if len(ms):
                ms = ms[self.rules(ext, ms)]
                if len(ms):
                    out[k] = ms
        return out


def bitmask(row) -> int:
    m = 0
    for x in row:
        m |= 1 << int(x)
    return m


def minimal(sets) -> list[int]:
    """Inclusion-minimal bitmasks."""
    keep: list[int] = []
    for s in sorted(set(sets), key=lambda s: bin(s).count("1")):
        if not any(t & s == t for t in keep):
            keep.append(s)
    return keep


def invariant_monomials(fd: Finder, dmax: int) -> list[tuple[int, ...]]:
    """Rule-passing gauge-invariant monomials among fd.C of degree 2..dmax (sorted tuples)."""
    return [tuple(r) for ms in fd.find([], 2, dmax).values() for r in ms.tolist()]


def forbidden_family(mono, d0: int, n: int, conflicts=()) -> list[frozenset]:
    """Minimal forbidden vev sets for 'no F-source up to degree d0' (see module docstring),
    plus the conflict pairs."""
    forb = set(frozenset(p) for p in conflicts)
    for ms in mono:
        if len(ms) > d0:
            continue
        forb.add(frozenset(ms))
        for f, k in Counter(ms).items():
            if k == 1:
                rest = list(ms)
                rest.remove(f)
                forb.add(frozenset(rest))
    out = []
    for s in forb:
        if not any(frozenset(c) in forb for r in range(1, len(s))
                   for c in itertools.combinations(s, r)):
            out.append(s)
    return out


def conflict_pairs(C, broken) -> list[tuple[int, int]]:
    return [(a, b) for a, b in itertools.combinations(range(len(C)), 2)
            if not E.conflict_free([C[a], C[b]], broken)]


def edge_supports(fs, classes, fd: Finder, dmass: int) -> dict:
    """{(i, j): {degree: minimal support bitmasks}} for every entry of every mass matrix
    (i < j inside a self-conjugate class)."""
    out = {}
    for _, xs, xbs in classes:
        sc = xs is xbs
        for i in xs:
            for j in xbs:
                if sc and i >= j:
                    continue
                got = fd.find([fs[i], fs[j]], 1, dmass - 2)
                out[i, j] = {k + 2: minimal(bitmask(r) for r in ms.tolist())
                             for k, ms in got.items()}
    return out


# ------------------------------------------------------------------ the search problem

W = 2            # 64-bit words per mask (up to 128 candidates)


def _arr(bits_or_int) -> np.ndarray:
    m = np.zeros(W, dtype=np.uint64)
    if isinstance(bits_or_int, int):
        for k in range(W):
            m[k] = np.uint64((bits_or_int >> (64 * k)) & ((1 << 64) - 1))
        return m
    for b in bits_or_int:
        m[b // 64] |= np.uint64(1) << np.uint64(b % 64)
    return m


def _covered(masks: np.ndarray, S) -> np.ndarray:
    return np.all((masks & ~_arr(list(S))) == 0, axis=1)


class VacuumProblem:
    """Candidates C (Y = 0 singlets of the kept group), forbidden family, mass edges."""

    def __init__(self, C, an, forb: list[frozenset], classes, frac, edges: dict):
        assert len(C) <= 64 * W
        self.C, self.n = C, len(C)
        self.Q = np.array([[float(f.u1[j]) for f in C] for j in range(24)])
        self.a = np.array([float(x) for x in an])
        self.forb: list[frozenset] = []
        self.F = np.zeros((0, W), dtype=np.uint64)
        self.Fmem: list[list[int]] = [[] for _ in range(self.n)]
        self.add_forbidden(forb)
        self.classes, self.frac = classes, frac
        M, P, self.pairs = [], [], []
        for p, byd in edges.items():
            for ms in byd.values():
                for m in ms:
                    M.append(_arr(m))
                    P.append(len(self.pairs))
            self.pairs.append(p)
        self.M = np.array(M, dtype=np.uint64).reshape(-1, W)
        self.P = np.array(P, dtype=np.int64)
        self.pid = {p: k for k, p in enumerate(self.pairs)}
        self.required: list[int] = []
        self.excluded: set[int] = set()

    def add_forbidden(self, sets) -> None:
        new = [frozenset(s) for s in sets if s]
        base = len(self.forb)
        self.forb += new
        self.F = np.vstack([self.F, np.array([_arr(list(s)) for s in new],
                                             dtype=np.uint64).reshape(-1, W)])
        for k, s in enumerate(new):
            for y in s:
                self.Fmem[y].append(base + k)

    def violated(self, S) -> list[frozenset]:
        return [self.forb[k] for k in np.nonzero(_covered(self.F, S))[0]]

    def violated_with(self, S, x) -> list[frozenset]:
        rows = self.Fmem[x]
        if not rows:
            return []
        cov = _covered(self.F[rows], list(S) + [x])
        return [self.forb[rows[k]] for k in np.nonzero(cov)[0]]

    def flat_support(self, S) -> list[int]:
        """The fields of S with |vev|^2 > 0 in some D-flat solution (sum w q + lambda a = 0,
        w >= 0, lambda >= 1), from one LP that maximizes the number of positive weights."""
        from scipy.optimize import linprog
        S = sorted(S)
        n = len(S)
        if not n:
            return []
        c = np.concatenate([np.zeros(n), -np.ones(n), [0.0]])
        a_eq = np.hstack([self.Q[:, S], np.zeros((24, n)), self.a[:, None]])
        a_ub = np.hstack([-np.eye(n), np.eye(n), np.zeros((n, 1))])
        lp = linprog(c, A_ub=a_ub, b_ub=np.zeros(n), A_eq=a_eq, b_eq=np.zeros(24),
                     bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)], method="highs")
        if lp.status != 0:
            return []
        return [S[k] for k in range(n) if lp.x[n + k] > 0.5]

    def present(self, S) -> np.ndarray:
        cov = _covered(self.M, S)
        return np.bincount(self.P[cov], minlength=len(self.pairs)) > 0

    def ranks(self, S) -> list[tuple[int, int, bool]]:
        """[(generic rank, maximal rank, fractional)] per class."""
        import networkx as nx
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import maximum_bipartite_matching
        pr = self.present(S)
        self._pr = pr
        out = []
        for (_, xs, xbs), fr in zip(self.classes, self.frac, strict=True):
            if xs is xbs:
                g = nx.Graph()
                g.add_nodes_from(xs)
                g.add_edges_from((i, j) for i, j in itertools.combinations(sorted(xs), 2)
                                 if pr[self.pid[i, j]])
                out.append((2 * len(nx.max_weight_matching(g, maxcardinality=True)),
                            len(xs), fr))
                continue
            if not xbs:
                out.append((0, 0, fr))
                continue
            rc = [(a, b) for a, i in enumerate(xs) for b, j in enumerate(xbs)
                  if pr[self.pid[i, j]]]
            g = csr_matrix((np.ones(len(rc)), ([r for r, _ in rc], [c for _, c in rc])),
                           shape=(len(xs), len(xbs)))
            mt = maximum_bipartite_matching(g, perm_type="column")
            out.append((int((mt >= 0).sum()), min(len(xs), len(xbs)), fr))
        return out

    score_fn = None

    def score(self, S) -> tuple:
        """(fractional pairs with mass, all pairs with mass), or score_fn(self, S, ranks)."""
        rk = self.ranks(S)
        if self.score_fn is not None:
            return self.score_fn(self, S, rk)
        return (sum(r for r, _, f in rk if f), sum(r for r, _, _ in rk))

    def scalar(self, sc) -> float:
        return sum(x * 10.0 ** -k for k, x in enumerate(sc))


def greedy(pb: VacuumProblem, rng: random.Random, start=()) -> list[int]:
    S = list(start) or list(pb.required)
    order = list(range(pb.n))
    rng.shuffle(order)
    for x in order:
        if x not in S and x not in pb.excluded and not pb.violated_with(S, x):
            S.append(x)
    return S


def repair(pb: VacuumProblem, S, rng: random.Random) -> list[int]:
    """Drop one (non-required) member of every forbidden set inside S."""
    S = list(S)
    for s in pb.violated(S):
        if s <= set(S):
            S.remove(rng.choice(sorted(s - set(pb.required)) or sorted(s)))
    return S


def local_search(pb: VacuumProblem, rng: random.Random, iters: int, T0: float = 1.0,
                 tmax: float | None = None, log=None, save=None, start=None):
    """Simulated annealing; returns (best score, sorted vev set). Every visited set is allowed
    (no forbidden subset) and equal to its own D-flat support. `start`: an allowed set to
    start from (else a random greedy one)."""
    t0 = time.time()
    S = pb.flat_support(greedy(pb, rng, repair(pb, start, rng) if start else ()))
    assert not pb.violated(S)
    cur = pb.score(S)
    best = (cur, sorted(S))
    for it in range(iters):
        if tmax and time.time() - t0 > tmax:
            break
        T = T0 * (1 - it / iters) + 1e-3
        x = rng.randrange(pb.n)
        if x in pb.excluded or (x in pb.required and x in S):
            continue
        if x in S:
            if rng.random() < 0.5:
                continue
            S2 = [y for y in S if y != x]
        else:
            S2 = list(S)
            for fset in pb.violated_with(S, x):
                others = [y for y in fset if y != x and y in S2 and y not in pb.required]
                if others:
                    S2.remove(rng.choice(others))
            if pb.violated_with(S2, x):
                continue
            S2.append(x)
            if rng.random() < 0.3:
                S2 = greedy(pb, rng, S2)
        S2 = pb.flat_support(S2)
        if not set(pb.required) <= set(S2):
            continue
        sc2 = pb.score(S2)
        delta = pb.scalar(sc2) - pb.scalar(cur)
        if delta >= 0 or rng.random() < math.exp(delta / T):
            S, cur = S2, sc2
            if sc2 > best[0]:
                best = (sc2, sorted(S2))
                if log:
                    log(it, sc2, len(S2), round(time.time() - t0))
                if save:
                    save(best)
    return best


# ------------------------------------------------------------------ vev sizes from the FI term

def fi_vev_ranges(S, an, trace: float) -> list[tuple[float, float | None]]:
    """For each vev of S, the range of w_i / lambda over the D-flat cone sum w q + lambda a = 0
    (w >= 0, lambda = 1), from two LPs; None as maximum if unbounded (a D-flat direction that
    the FI term does not fix). With |phi_i|^2 = s w_i, the D-term of the anomalous U(1),
    sum_i q_i |phi_i|^2 + xi = 0 for q_i = p_i . a / |a| and xi = g^2 M_P^2 Tr Q / (192 pi^2)
    (Tr Q = trace / |a|, trace = sum over states of p . a), gives
    |phi_i|^2 / M_P^2 = g^2 (w_i / lambda) trace / (192 pi^2 |a|^2) (heuristic normalization)."""
    from scipy.optimize import linprog
    n = len(S)
    q = np.array([[float(f.u1[j]) for f in S] for j in range(24)])
    a = np.array([float(x) for x in an])
    out = []
    for i in range(n):
        lo = linprog(np.eye(n)[i], A_eq=q, b_eq=-a, bounds=[(0, None)] * n, method="highs")
        hi = linprog(-np.eye(n)[i], A_eq=q, b_eq=-a, bounds=[(0, None)] * n, method="highs")
        out.append((float(lo.fun), None if hi.status == 3 else float(-hi.fun)))
    return out


def vev_over_mp(w_over_lambda: float, trace: float, a2: float, g2: float = 0.5) -> float:
    """<phi> / M_P (reduced Planck mass) from w / lambda (see fi_vev_ranges)."""
    return math.sqrt(g2 * w_over_lambda * trace / (192 * math.pi ** 2 * a2))
