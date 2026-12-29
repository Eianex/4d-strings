# ruff: noqa: E501, E741
r"""Baryon triality as an element of order 9: its cube may act on extra fields only (colour and hidden centres)  (task low-ky-2, step 1)

Completes low_ky2_triality.py, which lists elements of order 3 up to hypercharge.  A discrete character with the action 3B - 9L (mod 18) on the known matter has a 3-part that is baryon triality there; on extra fields it may have order 9.  Its 2-part is a matter parity (sixth_susy_parity.py).
h = h0 + 3 h1 (coordinates mod 9): h0 is any balanced character of order 3, trivial on the known matter; h1 is listed in full.
A character of order 6 or 18 needs one of these, so none here means none at all of that action.
Run: python low_ky2_nine.py TAG PASS.json OUT.json KMAX
"""
import json
import sys
import time

import low_ky2_triality as T
import numpy as np
from low_ky_pass import left
from sixth_lattices_tests import model
from sixth_susy_parity import Even, species


def whole_lattice(M):
    """Rows W (integers, mod 9) with charge W.z, and the rows of the roots."""
    X, R = T.lattice(M, 9)
    y6 = 6 * M.P @ M.Y
    q0 = next(s for s in species(M) if s[:2] == ("(3,2)", 1.))[2][0]
    w = np.abs(y6 - np.round(y6)) < 2e-2
    W = X.copy()
    W[w] = (X[w] - np.round(y6[w]).astype(int)[:, None] * X[q0]) % 9
    return W, R


def rank_basis(rows):
    c = T.Affine(rows.shape[1])
    for k in rows:
        c = c.add(k, 0)
    return c


def elements(M):
    keep = dict(T.B3)
    T.B3 = {k: (0, n) for k, (_, n) in keep.items()}
    try:
        _, H0, _ = T.trialities(M)
    finally:
        T.B3 = keep
    W, R = whole_lattice(M)
    S = [(*s, *keep.get(s[:2], (0, 0))) for s in species(M)]
    fixed = [(f, c if n > 0 else -c) for _, _, I, J, c, n in S if n and not len(J if n > 0 else I) for f in (I if n > 0 else J)]
    A = np.vstack([R, W[[f for f, _ in fixed]]])
    N = M.at["N"]
    S.sort(key=lambda s: (not s[5], len(s[2]) + len(s[3])))             # known matter first
    space = T.Affine(W.shape[1])
    for a in A % 3:
        space = space.add(a, 0)
    F, steps, last = [np.r_[s[2], s[3]].astype(int) for s in S], [], space.all()[1]
    for f in F:                                                        # directions of h1 that species i sees and the species before do not
        for x in f:
            space = space.add(W[x] % 3, 0)
        inner = space.all()[1]
        c, new = rank_basis(inner), []
        for k in last:
            if c.reduce(k, 0)[0].any():
                c = c.add(k, 0)
                new.append(k)
        steps.append(np.array(new, int).reshape(-1, W.shape[1]))
        last = inner
    lists = [((np.arange(3**len(K))[:, None] // 3**np.arange(len(K))) % 3) @ K for K in steps]
    good = {}                                                          # neutral fields allowed by h0: is D = 0 possible?
    out = {}
    listed = dead = 0
    for h in H0:
        t0 = W @ h % 9
        k = tuple((t0[N] % 3 == 0).tolist())
        if k not in good:
            v = Even(M, t0 % 3 != 0, [])
            good[k] = bool(len(v.p) and v.solvable())
        if not good[k]:
            dead += 1
            continue
        rhs = np.r_[-(R @ h) % 9, [(3 * c - W[f] @ h) % 9 for f, c in fixed]]
        if (rhs % 3).any():
            continue
        Z = zero_with(A % 3, rhs // 3)
        if Z is None:
            continue
        listed += 1
        z = Z[None]
        for (_, _, I, J, c, n), L in zip(S, lists, strict=True):
            z = (z[:, None] + L[None]).reshape(-1, len(Z)) % 3
            ti, tj = ((t0[f] + 3 * (z @ W[f].T % 3)) % 9 for f in (I, J))
            g = np.ones(len(z), bool)
            for j in range(9):
                g &= (ti == j).sum(1) - (-tj % 9 == j).sum(1) == (n if n and j == 3 * c % 9 else 0)
            z = z[g]
            if not len(z):
                break
        for x in z:
            t = (t0 + 3 * (W @ x % 3)) % 9
            out.setdefault(tuple(np.flatnonzero(t[N] == 0).tolist()), t)
    return list(out.values()), {"cubes listed": len(H0), "without D = 0": dead, "with lifts": listed}


def zero_with(A, b):
    z = T.Affine(A.shape[1])
    for a, x in zip(A, b, strict=True):
        z = z.add(a, int(x))
        if z is None:
            return None
    return z.all()[0]


if __name__ == "__main__":
    res = []
    for o in json.load(open(sys.argv[2])):
        if not o["D = 0"] or o["kY"] > float(sys.argv[4]):
            continue
        t0 = time.time()
        M = model(sys.argv[1], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        E, c = elements(M)
        ok, lost = 0, []
        for t in E:
            v = Even(M, t != 0, [])
            if len(v.p) and v.solvable():
                ok += 1
                v.prepare()
                lost.append((float(sum(x[3] for x in T.pairs(v, t, 9))), left(v)[1], [x[:4] for x in T.pairs(v, t, 9) if x[3]]))
        lost.sort(key=lambda x: x[0])
        r = {"V": o["V"], "w": o["w"], "kY": o["kY"], **c, "sets of neutral fields": len(E), "with D = 0": ok, "least number of pairs without mass, U(1) on known matter, which": lost[:1]}
        res.append(r)
        json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
        print(r, round(time.time() - t0), "s", flush=True)
