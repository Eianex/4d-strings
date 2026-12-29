# ruff: noqa: E501, E741
r"""a 17: is there a residual symmetry whose fixed set has nothing left to choose but one size?  Search by supports, no draws  (task relations-14, declared test D1)

Argument.  Let H be any residual symmetry (turns of the copies, each with a hidden gauge turn) and v a point fixed by H with D = 0.  Multiplying one neutral multiplet by a number commutes with H and with the hidden group, so the 22
scalings act on the set fixed by H.  Modulo the complexified gauge group their orbit of v has dimension
      dim = 22 - dim{scalings that a gauge element undoes on v}  <=  dimension of the fixed set modulo gauge.
The stabiliser is reductive, so after a hidden rotation those gauge elements lie in one Cartan torus and v is seen as a set S of components (multiplet, hidden weight), each an arbitrary vector of three copies:
      dim = rank(22 scalings + 6 hidden weights on S) - rank(8 charges + 6 hidden weights on S).
"At most one size" needs dim <= 1.  Two more necessary conditions: D = 0 along the Cartan torus (a positive combination of the weights of S vanishes) and the ranks of the mass matrices at a generic point of the support
(an upper bound of the rank at v): u 6, d 6, doublets 17.  Ranks grow with S and dim <= 1 is inherited by subsets.  F = 0 is not used.  Nothing depends on H, so all subgroups are covered at once.
With F = 0 imposed (3 and 4 fields) only 11 scalings survive (`FLAT`): the same count is then not decisive, see data/relations14_isolated.json, "not decisive".
Run: python relations14_isolated.py OUT.json
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from relations13_a17 import MASS, SHAPE, W, block
from relations13_vacuum import CO, O
from scipy.optimize import linprog

NAMES = list(SHAPE)
COMP = [(k, i) for k in NAMES for i in itertools.product(*[range(int(r[0])) for r in SHAPE[k]])]
IX = {c: j for j, c in enumerate(COMP)}


def tables():
    E = np.array([[t.split().count(k) for k in NAMES] for t in W], float)
    v = np.linalg.svd(E[1:] - E[0])
    s = v[2][(v[1] > 1e-9).sum():]                                     # scalings with the same weight for every term
    q = np.array([np.array(O["charges"][k]).mean(0) for k in NAMES]).T
    u = np.linalg.svd(q)
    q = u[2][:(u[1] > 1e-6).sum()]
    assert s.shape == (11, 22) and q.shape == (8, 22) and np.linalg.matrix_rank(np.vstack([s, q]), tol=1e-6) == 11
    w3 = np.array([[1, 1], [-1, 1], [0, -2.]])
    H = np.zeros((6, len(COMP)))
    for j, (k, i) in enumerate(COMP):
        for r, a in zip(SHAPE[k], i, strict=True):
            g = {"2A": 0, "2B": 1, "3A": 2, "3B": 4}[r.replace("b", "")]
            if r[0] == "2":
                H[g, j] = 1 - 2 * a
            else:
                H[g:g + 2, j] = w3[a] * (-1 if "b" in r else 1)
    m = [NAMES.index(k) for k, _ in COMP]
    return np.vstack([np.eye(22)[:, m], H]), np.vstack([s[:, m], H]), np.vstack([q[:, m], H])


BIG, FLAT, GAUGE = tables()


def rk(M):
    return np.linalg.matrix_rank(M, tol=1e-7) if M.size else 0


def orbit(S, big=None):
    S = list(S)
    return rk((BIG if big is None else big)[:, S]) - rk(GAUGE[:, S])


RNG = np.random.default_rng(0)
VAL = {c: RNG.normal(size=3) for c in COMP}  # one generic point: ranks of polynomial matrices


def vevs(S):
    x = {k: np.zeros((3, *(int(r[0]) for r in SHAPE[k])), complex) for k in NAMES}
    for j in S:
        k, i = COMP[j]
        x[k][(slice(None), *i)] = VAL[COMP[j]]
    return x


KIND = {"u": (["ubar"], ["uU", "u2", "u0"], 6), "d": (["dbar"], ["da", "db", "d1"], 6), "H": (["L0", "L2"], ["P", "Ha", "Hb", "H2"], 17)}


def rank(S, k):
    a, b, _ = KIND[k]
    return rk(block(vevs(S), CO, a, b))


def used(k):
    a, b, _ = KIND[k]
    f = {z for t in MASS if set(t.split()) & set(a) and set(t.split()) & set(b) for z in t.split()} & set(NAMES)
    return [j for j, c in enumerate(COMP) if c[0] in f]


def minimal(k):
    """Minimal supports with the full rank and orbit dimension <= 1, for u and d (17 components each)."""
    J = used(k)
    out = []
    n = len(J)
    good = {()}
    level = [()]
    want = KIND[k][2]
    while level:
        new = set()
        for S in level:
            if rank([J[i] for i in S], k) >= want:
                if not any(set(m) < set(S) for m in out):
                    out.append(S)
                continue
            for i in range(S[-1] + 1 if S else 0, n):
                T = (*S, i)
                if orbit([J[q] for q in T]) <= 1:
                    new.add(T)
        level = sorted(new)
        good |= new
    out = [S for S in out if not any(set(m) < set(S) for m in out)]
    return [tuple(J[i] for i in S) for S in out], len(good)


def hull(S, A):
    """The largest positive support inside S + A that contains S (None if there is none): maximise sum t, t <= x, t <= 1."""
    J = [*S, *A]
    n, a = len(J), len(A)
    M = np.hstack([GAUGE[:, J], np.zeros((len(GAUGE), a))])
    U = np.hstack([np.zeros((a, len(S))), -np.eye(a), np.eye(a)])
    r = linprog(np.r_[np.zeros(n), -np.ones(a)], A_ub=U if a else None, b_ub=np.zeros(a) if a else None, A_eq=M, b_eq=np.zeros(len(M)), bounds=[(1, 1e4)] * len(S) + [(0, 1e4)] * a + [(0, 1)] * a)
    return [j for j, x in zip(A, r.x[len(S):n], strict=True) if x > 1e-7] if r.status == 0 else None


def residue(M, S):
    """Which columns of M are outside the span of the columns S."""
    u, d, _ = np.linalg.svd(M[:, sorted(S)], full_matrices=False)
    u = u[:, d > 1e-7]
    return np.abs(M - u @ (u.T @ M)).max(0) > 1e-7


def closure(S):
    """S with every component that depends on it (neither rank changes), and the components that may still be added."""
    x, y = residue(BIG, S), residue(GAUGE, S)
    T = frozenset(np.flatnonzero(~x).tolist())
    o = orbit(T)
    return T, {j for j in np.flatnonzero(x).tolist() if o + 1 - y[j] <= 1}


PART = {}


def doublets(S):
    """Rank of the doublet matrix from stored pieces (products of two components, or one)."""
    if not PART:
        J = used("H")
        one = {j: block(vevs([j]), CO, *KIND["H"][:2]).real for j in J}
        I, M = [], []
        for i, j in itertools.combinations_with_replacement(J, 2):
            m = one[i] if i == j else block(vevs([i, j]), CO, *KIND["H"][:2]).real - one[i] - one[j]
            if np.abs(m).max() > 1e-12:
                I.append((i, j))
                M.append(m.ravel())
        PART["i"], PART["m"] = np.array(I).T, np.array(M)
    on = np.zeros(len(COMP), bool)
    on[list(S)] = True
    w = on[PART["i"][0]] & on[PART["i"][1]]
    d = np.linalg.svd(PART["m"][w].sum(0).reshape(21, 18), compute_uv=False)
    return int((d > 1e-7).sum())


def missing_rank(on, A):
    """A smallest set (of three tries) of components of A one of which is needed for 17 heavy doublets."""
    best = None
    for t in range(3):
        T = set(on)
        for j in np.random.default_rng(t).permutation(sorted(A)).tolist():
            if doublets(T | {j}) < 17:
                T.add(j)
        C = set(A) - T
        if best is None or len(C) < len(best):
            best = C
    return best


def missing_balance(K, on, A):
    """Components of A one of which is needed to balance D: a direction y (charges and hidden weights) in which K weighs < 0 and nothing that is on weighs > 0."""
    n, k = sorted(A), len(GAUGE)
    r = linprog(np.r_[np.zeros(k), np.ones(len(n))], A_ub=np.vstack([np.hstack([GAUGE[:, sorted(on)].T, np.zeros((len(on), len(n)))]), np.hstack([GAUGE[:, n].T, -np.eye(len(n))])]), b_ub=np.zeros(len(on) + len(n)),
                A_eq=np.r_[GAUGE[:, sorted(K)].sum(1), np.zeros(len(n))][None], b_eq=[-1.], bounds=[(None, None)] * k + [(0, None)] * len(n))
    assert r.status == 0
    return {j for j, v in zip(n, r.x[:k] @ GAUGE[:, n], strict=True) if v > 1e-8}


def extend(S, out, count, seen, past=()):
    """Every support that contains S, with orbit <= 1, D = 0 and 17 heavy doublets, lies inside one of the closed supports found here.  Each step adds one component of a set that must be touched.
    past: supports already studied; whatever contains one of them is skipped."""
    stack = [(frozenset(S), frozenset())]                              # chosen (all of them on), excluded
    while stack:
        K, X = stack.pop()
        S, A = closure(K)
        if orbit(S) > 1 or (K, X) in seen:
            continue
        seen.add((K, X))
        if any(p <= K for p in past):
            count["studied before"] += 1
            continue
        count["nodes"] += 1
        on, A = set(S - X), A - X                                      # `on`: may be switched on at no cost
        balanced = hull(sorted(K), sorted(on - K))
        if balanced is not None and doublets(K | set(balanced)) >= 17:
            out.add(S)
            continue
        if doublets(on | A) < 17 or hull(sorted(K), sorted((on | A) - K)) is None:
            count["closed"] += 1
            continue
        C = missing_rank(on, A) if doublets(on) < 17 else None
        if balanced is None:
            E = missing_balance(K, on, A)
            C = E if C is None or len(E) < len(C) else C
        if C is None:                                                  # both conditions hold, but not with the same components: any further component
            C = A
        count["branches"] += len(C)
        done = set()
        for j in sorted(C):
            stack.append((K | {j}, X | done))
            done.add(j)


def weyl():
    """Permutations of the hidden weights, as permutations of the components."""
    out = []
    for a, b, c, d in itertools.product(itertools.permutations(range(2)), itertools.permutations(range(2)), itertools.permutations(range(3)), itertools.permutations(range(3))):
        g = {"2A": a, "2B": b, "3A": c, "3B": d}
        out.append([IX[k, tuple(g[r.replace("b", "")][x] for r, x in zip(SHAPE[k], i, strict=True))] for k, i in COMP])
    return out


if __name__ == "__main__":
    print("components", len(COMP), " rank of everything", rk(BIG), rk(GAUGE), " orbit dimension with all on", orbit(range(len(COMP))), flush=True)
    U, a = minimal("u")
    D, b = minimal("d")
    print("minimal supports with orbit <= 1: u", len(U), "of", a, " d", len(D), "of", b, flush=True)
    pairs = [tuple(sorted({*u, *d})) for u in U for d in D if orbit({*u, *d}) <= 1]
    print("u and d together:", len(pairs), flush=True)
    G = weyl()
    pairs = sorted({min(tuple(sorted(g[j] for j in S)) for g in G) for S in pairs})
    print("up to hidden permutations:", len(pairs), flush=True)
    out, count, seen, past = set(), Counter(), set(), set()
    for i, S in enumerate(pairs):
        extend(S, out, count, seen, past)
        past |= {frozenset(g[j] for j in S) for g in G}
        print(i, dict(count), len(out), round(time.process_time()), flush=True)
    top = [S for S in out if not any(set(S) < set(T) for T in out)]
    print("search:", dict(count), " supports left", len(out), " maximal", len(top))
    for S in top:
        print("  ", [COMP[j][0] + "".join(map(str, COMP[j][1])) for j in S], "orbit", orbit(S), "ranks", {k: rank(S, k) for k in KIND})
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump({"u": [[COMP[j] for j in S] for S in U], "d": [[COMP[j] for j in S] for S in D], "pairs": len(pairs), "count": dict(count), "left": [[COMP[j] for j in S] for S in top]}, fh)
