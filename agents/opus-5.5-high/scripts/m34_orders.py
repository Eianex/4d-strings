# ruff: noqa: E501, E741
"""Which terms of W are allowed in M34, monomial by monomial, in own numbering (task m34-base).

Rule for a term of n fields: left momenta add to zero; H momenta add to 1 + (n_1, n_2, n_3), n_a >= 0 picture changes in plane a; minus the sum
of the right momenta is a sum of n_a roots of plane a (fine rule of sixth_shifts_right.py: 6, 5 and 6 roots).  Necessary; for more than four fields
the coefficient is not computed.
"""

import itertools
import pickle
from functools import lru_cache

import m30_engine as eng
import numpy as np
from m34_engine import TMP, load
from sixth_shifts_right import PLANE
from sixth_shifts_right import R as R0
from sixth_susy_engine import ST

T3, B3, S1 = (1, 0), (-1, 0), (0, 0)
SPECIES = {
    "Q": (("3", 2, 1), T3, 1), "Qd": (("3", 2, 1), T3, -1), "u": (("3b", 1, -4), B3, 0), "d": (("3b", 1, 2), B3, 0), "~d": (("3", 1, -2), T3, 0), "e": (("1", 1, 6), S1, 0), "~e": (("1", 1, -6), S1, 0),
    "L": (("1", 2, -3), S1, -1), "Hd": (("1", 2, -3), S1, 1), "Hu": (("1", 2, 3), S1, -1), "Hu+": (("1", 2, 3), S1, 1), "N": (("1", 1, 0), S1, 0), "x": (("3", 1, 1), T3, 0), "~x": (("3b", 1, -1), B3, 0)}
KEEP = (0, 3, 4)                                                       # hidden factors kept whole: SU(2) of T = 13, SU(2) of T = 18, SU(5)


def isometry():
    """Own roots of the three planes.  The stored frame has rho / 6 on the simple roots R0; the diagram isometry is the one that matches the spectrum (m34_engine.stored)."""
    from m34_engine import stored
    s, _ = load()
    M, _, perm, _ = stored(s)
    T = np.linalg.lstsq(np.array(M.k), s.q[perm], rcond=None)[0]
    assert np.abs(np.array(M.k) @ T - s.q[perm]).max() < 1e-6
    r = [R0[p] @ T for p in PLANE]
    assert all(np.abs((x * x).sum(1) - 2).max() < 1e-6 for x in r) and ST is not None
    return r


def cached(name, f):
    p = TMP / name
    if not p.exists():
        p.write_bytes(pickle.dumps(f()))
    return pickle.loads(p.read_bytes())


PL = cached("planes.pkl", isometry)


def ints(x):
    return np.round(np.asarray(x) * 72).astype(np.int64)


@lru_cache(None)
def reach(d):
    """Keys of the sums of d_a roots of plane a."""
    if not any(d):
        return {(0,) * 6: None}
    a = next(i for i in range(3) if d[i])
    low = reach(tuple(x - (i == a) for i, x in enumerate(d)))
    add = ints(PL[a] @ np.linalg.inv(eng.S6))                           # whole coordinates: no rounding of sums
    return {tuple((np.array(x) + r).tolist()): None for x in low for r in add}


class Terms:
    """Monomials of the fields `on` by degree; products up to 2 * half by joining two halves."""

    def __init__(self, s, on, half=3, drop=()):
        self.s, self.on = s, list(on)
        c = np.linalg.pinv(np.vstack(drop)) @ np.vstack(drop) if len(drop) else np.zeros((s.P.shape[1],) * 2)
        self.PX = ints(s.P - s.P @ c)
        self.nl = s.P.shape[1]
        self.X = np.hstack([self.PX, ints(s.q @ np.linalg.inv(eng.S6)), ints(s.H)])
        self.h = np.random.default_rng(0).integers(1, 2**40, size=self.nl)
        self.half, self.lev = half, []
        for n in range(half + 1):
            C = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)), dtype=np.int16).reshape(-1, n) if n else np.zeros((1, 0), np.int16)
            v = sum((self.X[self.on][C[:, i]] for i in range(n)), np.zeros((len(C), self.X.shape[1]), np.int64))
            k = v[:, :self.nl] @ self.h
            o = np.argsort(k, kind="stable")
            self.lev.append((C[o], v[o], k[o]))

    def coupled(self, F, top=6, lo=0, first=False, most=None):
        """{number of values: [monomials]}; first: stop at the least order."""
        f = self.X[list(F)].sum(0)
        out = {}
        for n in range(max(lo, 3 - len(F)), top + 1):
            a, b = n // 2, n - n // 2
            CA, vA, kA = self.lev[a]
            CB, vB, kB = self.lev[b]
            want = -(f[:self.nl] @ self.h) - kA
            l, r = np.searchsorted(kB, want, "left"), np.searchsorted(kB, want, "right")
            got = set()
            for i in np.flatnonzero(r > l):
                for j in range(l[i], r[i]):
                    if a and CA[i][-1] > CB[j][0]:
                        continue
                    v = f + vA[i] + vB[j]
                    d = v[-3:] - 72
                    if v[:self.nl].any() or (d < 0).any() or (d % 72).any():
                        continue
                    if tuple((-v[self.nl:-3]).tolist()) in reach(tuple((d // 72).tolist())):
                        got.add(tuple(self.on[x] for x in (*CA[i], *CB[j])))
                        if most and len(got) >= most:
                            break
            if got:
                out[n] = sorted(got)
                if first:
                    break
        return out

    def order(self, F, top=6):
        d = self.coupled(F, top, first=True, most=1)
        return min(d, default=99)


def fields(s, name, odd=None, par=None):
    x = s.comp(*SPECIES[name])
    return x if par is None else [i for i in x if odd[i] == par]


def neutral(s, odd, par=0):
    """Neutral fields of one parity, singlets of the kept hidden groups."""
    K = np.vstack([s.hidden[i] for i in KEEP])
    return [i for i in fields(s, "N") if odd[i] == par and np.abs(K @ s.P[i]).max() < 1e-6]


if __name__ == "__main__":
    s, odd = load()
    on = neutral(s, odd)
    T = Terms(s, on, 3)
    three = {t for t in s.triples if all(i in set(on) for i in t)}
    print("even neutral singlets", len(on), on)
    bad = [t for t in three if tuple(sorted(t)) not in {tuple(sorted((t[0], *m))) for m in T.coupled((t[0],), 2).get(2, [])}]
    print("cubic terms among them", len(three), "missed by the rule", len(bad))
    from scipy.optimize import linprog
    P = s.P[on]
    U = np.linalg.svd(P, full_matrices=False)
    q = P @ U[2][:np.linalg.matrix_rank(P, tol=1e-6)].T
    cone = [on[i] for i in range(len(on)) if -linprog(-np.eye(len(on))[i], A_eq=q.T, b_eq=np.zeros(q.shape[1]), bounds=(0, 1)).fun > 1e-6]
    print("allowed by D = 0", len(cone), "rank", q.shape[1], "not:", sorted(set(on) - set(cone)))
    tab = lambda A, B, x=(): [[T.order((a, b, *x)) for b in B] for a in A]    # noqa: E731
    f = lambda n, p: fields(s, n, odd, p)                                 # noqa: E731
    show = lambda n, A, B, x=(): print(n, x, "rows", A, "cols", B, *tab(A, B, x), sep="\n    ")   # noqa: E731
    show("mu", f("Hu", 0), f("Hd", 0))
    show("d pairs even", f("d", 0), f("~d", 0))
    show("d pairs odd", f("d", 1), f("~d", 1))
    show("e pairs even", f("e", 0), f("~e", 0))
    show("x pairs", fields(s, "x"), fields(s, "~x"))
    for h in f("Hu", 0):
        show("up", f("Q", 1), f("u", 1), (h,))
    for h in f("Hd", 0):
        show("down", f("Qd", 1), f("d", 1), (h,))
    for h in f("Hd", 0):
        show("lepton", f("L", 1), f("e", 1), (h,))
    W = {n: 0 for n in range(3, 7)}
    for n in W:
        W[n] = len({tuple(sorted((k, *m))) for k in on for m in T.coupled((k,), n - 1, lo=n - 1).get(n - 1, [])}) if n < 6 else None
    print("terms of W with every even field on", W)
