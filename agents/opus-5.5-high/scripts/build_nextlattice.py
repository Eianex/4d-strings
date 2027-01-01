# ruff: noqa: E501, E731, E741, N803, N806
"""build-nextlattice: which left lattice gives the scalars that break the large force with both hands (report build-nextlattice.md)
Operation t of order twelve, right turn (1,7,4)/12 and one whole turn more, as in build_twelve.py.

ways TYPE         : every shift of order twelve of one block (E6, E7, E8, D5..D10); colour SU(3) and weak SU(2) among the forces kept;
                    is there a way out (fields neutral for both, charges adding to zero, nothing else non-abelian left) with the scalars of box 0 alone?
"""
import collections
import functools
import itertools
import sys

import numpy as np
from nosusy_z3_class import algebra
from scipy.optimize import linprog

C = collections.Counter
whole = lambda x: np.abs(np.asarray(x) - np.round(x)) < 1e-5
SCALAR = (1, 4, 7)                                                        # box 0: a root of phase x/12 is a scalar of hand + for these x (and its opposite, of hand -)


@functools.lru_cache(None)
def roots(ty):
    k, n = ty[0], int(ty[1:])
    I = np.eye(n + 1 if k == "A" else 8 if k == "E" else n)
    if k == "A":
        return np.array([I[i] - I[j] for i in range(n + 1) for j in range(n + 1) if i != j])
    d = [s * I[i] + t * I[j] for i in range(len(I)) for j in range(i) for s in (1, -1) for t in (1, -1)]
    if k == "D":
        return np.array(d)
    r = np.array(d + [np.array(s) / 2 for s in itertools.product((1, -1), repeat=8) if np.prod(s) == 1])
    for v in ([I[6] + I[7]], [I[6] + I[7], I[5] - I[6]])[7 - n] if n < 8 else []:
        r = r[np.abs(r @ v) < 1e-9]
    return r


@functools.lru_cache(None)
def frame(ty):
    """simple roots, marks, coweights"""
    (_, s), = algebra(roots(ty))
    w = np.linalg.pinv(s).T
    co = np.round(roots(ty) @ w.T).astype(int)
    return s, co[co.sum(1).argmax()], w


@functools.lru_cache(None)
def alcove(ty, n=12):
    _, m, w = frame(ty)
    out, stack = [], [((), 0)]
    for a in m:
        stack = [((*t, x), q + a * x) for t, q in stack for x in range((n - q) // a + 1)]
    out = [(n - q, *t) for t, q in stack]
    return out, np.array([np.array(t[1:]) @ w / n for t in out])


def phases(ty, v):
    return np.round(12 * roots(ty) @ v).astype(int) % 12


def sides(R):
    """(a, b, c): colour and weak force among the roots R, one of each pair of subalgebras"""
    ip, seen, out = np.round(R @ R.T).astype(int), set(), []
    code = {tuple(np.round(2 * x).astype(int).tolist()): i for i, x in enumerate(R)}
    for i in range(len(R)):
        for j in np.flatnonzero(ip[i] == -1):
            k = code[tuple(np.round(2 * (R[i] + R[j])).astype(int).tolist())]
            n = [code[tuple(np.round(-2 * R[x]).astype(int).tolist())] for x in (i, j, k)]
            key = frozenset((i, j, k, *n))
            if key in seen:
                continue
            seen.add(key)
            for c in np.flatnonzero((ip[i] == 0) & (ip[j] == 0)):
                if R[c][np.abs(R[c]) > 1e-6][0] > 0:
                    out.append((R[i], R[j], R[c]))
    return out


def live(P):
    """rows of P that can be on with sizes > 0 and sum zero"""
    left = np.arange(len(P))
    while len(left):
        A = P[left].T
        z = linprog(-np.ones(len(left)), A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1), method="highs")
        on = z.x > 1e-7
        if on.all():
            break
        if not on.any():
            return left[:0]
        # those at zero in a solution of largest sum may still be possible: one by one
        extra = [q for q in np.flatnonzero(~on) if linprog(-np.eye(len(left))[q], A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1), method="highs").fun < -1e-7]
        keep = on.copy()
        keep[extra] = True
        if keep.all():
            break
        left = left[keep]
    return left


def way(R, P, abc):
    """what is left of the kept roots R when every scalar charge of P neutral for a, b, c that can be on with sum zero is on; None if something else non-abelian stays"""
    Z = np.array(abc)
    Q = np.unique(np.round(P[np.abs(P @ Z.T).max(1) < 1e-6], 6), axis=0) if len(P) else P
    Q = Q[live(Q)] if len(Q) else Q
    k = R[np.abs(R @ Q.T).max(1) < 1e-6] if len(Q) else R
    return len(k) == 8, len(k), int(np.linalg.matrix_rank(Q, 1e-6)) if len(Q) else 0


def ways(ty):
    lab, V = alcove(ty)
    r, n, rows = roots(ty), C(), []
    for l, v in zip(lab, V, strict=True):
        x = phases(ty, v)
        R = r[x == 0]
        n["shifts"] += 1
        G = algebra(R)
        name = "+".join(sorted(a for a, _ in G))
        big = [a for a, _ in G if a != "A1"]
        if not big or len(R) < 8:
            continue
        kinds = {}
        for s in sides(R):
            key = tuple(sorted(C(tuple(np.round(6 * (R @ np.array(s).T)).astype(int).tolist()[i]) for i in range(len(R))).items())), tuple(sorted(C((int(a), *b) for a, b in zip(x.tolist(), np.abs(np.round(r @ np.array(s).T)).astype(int).tolist(), strict=True)).items()))
            kinds.setdefault(key, s)
        if not kinds:
            continue
        n["colour and weak in the block"] += 1
        P = r[np.isin(x, SCALAR)]
        good = [s for s in kinds.values() if way(R, P, s)[0] and len(R) > 8]
        if len(R) == 8:
            n["already alone"] += 1
        elif good:
            n["larger force WITH a way out in box 0"] += 1
            rows.append((name, l))
        else:
            n["larger force without it"] += 1
    print(ty, dict(n))
    print("   forces kept of those with a way out:", C(a for a, _ in rows).most_common(12))
    return rows


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
