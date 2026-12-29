# ruff: noqa: E501, E741
r"""Exact gauge parities of order 2 that act as matter parity, complete list for one string  (task sixth-susy, step 3)

A parity is an element of order 2 of the torus: z in F2^r on the lattice of all massless charges.  It must commute with colour and weak.  Conditions, by counting with exact signs:
  Q, u, d, e: odd fields minus odd mirrors = 3, even fields minus even mirrors = 0;   doublets: odd L minus odd H_u = 3, even H_d minus even H_u = 0 with at least one even pair;   every exotic pair balanced.
Then: D = 0 with even neutral fields only (all of them allowed on), and every extra pair massive to all orders inside the parity.  udd, QLd, LLe, L H_u are then forbidden to all orders by a gauge symmetry.
Run: python FILE E8_OR_E6 VACUUM.json OUT.json
"""
import json
import sys
import time

import numpy as np
from asym_planes_scan import basis
from sixth_susy_vacuum import Vac, centre, forces
from sixth_susy_yukawa import Model


def coordinates(P, extra):
    E = basis(np.vstack([P, extra]))
    inv = np.linalg.pinv(E)
    f = lambda x: np.round(x @ inv).astype(int)                         # noqa: E731
    assert np.abs(P @ inv - f(P)).max() < 1e-4
    return E, f


def solve2(A, r):
    """Basis of the kernel of the rows A in F2^r."""
    A, piv = A.copy() % 2, []
    k = 0
    for c in range(r):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] ^= A[k]
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in [c for c in range(r) if c not in piv]:
        z = np.zeros(r, int)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = A[i, c]
        out.append(z)
    return np.array(out).reshape(-1, r)


def species(M):
    """Lists of components: (name, fields, mirrors) of every charged kind."""
    P = M.P
    y6 = np.round(6 * P @ M.Y, 2) + 0.
    a, b = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    out = []
    for nm, x, zs in (("(3,2)", (1, 0), (1, 1)), ("(3,1)", (1, 0), (0, 0)), ("(1,2)", (0, 0), (1, 1)), ("(1,1)", (0, 0), (0, 0))):
        I, J = (a == x).all(1) & (b == zs[0]), (a == (-x[0], 0)).all(1) & (b == zs[1])
        for y in sorted({*y6[I], *(-y6[J])}):
            if nm.startswith("(1") and y <= 0:
                continue
            out.append((nm, y, np.flatnonzero(I & (np.abs(y6 - y) < .02)), np.flatnonzero(J & (np.abs(y6 + y) < .02))))
    return out


WANT = {("(3,2)", 1.): 3, ("(3,1)", 4.): -3, ("(3,1)", -2.): -3, ("(1,2)", 3.): -3, ("(1,1)", 6.): 3}


def parities(M, chunk=1 << 14):
    """(basis lattice, coordinates, list of z, set of the odd fields) that pass the counts; one z for every set of odd fields up to the element of the centre of the Standard Model."""
    E, f = coordinates(M.P, np.vstack([M.c, M.w]))
    X, r = f(M.P) % 2, len(E)
    K = solve2(f(np.vstack([M.c, M.w])) % 2, r)
    S = species(M)
    n = len(K)
    good = []
    KX = (K @ X.T) % 2                                                  # n x fields
    for s in range(0, 1 << n, chunk):
        m = np.arange(s, min(s + chunk, 1 << n))
        B = ((m[:, None] >> np.arange(n)) & 1).astype(np.float32)
        ok = np.ones(len(m), bool)
        for nm, y, I, J in S:
            i = np.flatnonzero(ok)
            if not len(i):
                break
            od = lambda U: (np.rint(B[i] @ KX[:, U].astype(np.float32)).astype(np.int64) & 1).sum(1)   # noqa: E731, B023
            a, b = od(I), od(J)
            w = WANT.get((nm, y), 0)
            t = (a - b == w) & ((len(I) - a) - (len(J) - b) == 0)
            if (nm, y) == ("(1,2)", 3.):
                t &= (len(I) - a) > 0
            ok[i[~t]] = False
        for i in np.flatnonzero(ok):
            good.append(B[i].astype(int) @ K % 2)
    return E, X, np.array(good).reshape(-1, r)


class Even(Vac):
    """Vacuum with the neutral fields of one parity only."""

    def __init__(self, M, odd, confined=()):
        at = M.at["N"]
        M.at["N"] = at[~odd[at]]
        try:
            super().__init__(M, confined)
        finally:
            M.at["N"] = at


def higgs(v, odd):
    """Counts of even doublets: kinds, and pairs never massive."""
    M = v.M
    H, L = (M.at[k][~odd[M.at[k]]] for k in ("Hu-", "L+"))
    return len(H), len(L), v.match(v.table(H, L))


def pairs(v, odd):
    """Pairs beyond the families that never get a mass, parity by parity."""
    out = []
    for nm, y, I, J in species(v.M):
        J = J if nm != "(1,2)" else np.array([i for i in np.flatnonzero((np.abs(6 * v.M.P @ v.M.Y + y) < .02) & (np.round(v.M.P @ v.M.w[0]) == -1) & (np.abs(v.M.P @ v.M.c.T) < .1).all(1))])
        if nm == "(3,2)":
            J = np.flatnonzero((np.abs(6 * v.M.P @ v.M.Y + y) < .02) & (np.round(v.M.P @ v.M.w[0]) == -1) & (np.round(v.M.P @ v.M.c.T) == (-1, 0)).all(1))
        n = lost = 0
        for q in (True, False):
            A, B = I[odd[I] == q], J[odd[J] == q]
            k = min(len(A), len(B))
            n, lost = n + k, lost + k - v.match(v.table(A, B))
        if (nm, y) == ("(1,2)", 3.):
            n, lost = n - 1, max(lost - 1, 0)
        out.append((nm, float(y), n, lost))
    return out


def study(tag, o, most=400):
    M = Model(tag, o["V"], o["c"], o["w"], o["Y"])
    E, X, Z = parities(M)
    conf = o["confining"]
    res, seen, tried = [], set(), 0
    N = M.at["N"]
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        ch = M.P[:, 0] * 0 + odd
        key = (tuple(odd[N].tolist()), tuple(odd[np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])].tolist()))
        if key in seen:
            continue
        seen.add(key)
        res.append((int((~odd[N]).sum()), odd, ch, z))
    res.sort(key=lambda t: -t[0])
    out = {"parities": len(Z), "different": len(res), "models": []}
    for n, odd, _, z in res[:most]:
        tried += 1
        v = Even(M, odd, conf)
        if not len(v.p) or not v.solvable():
            continue
        v.prepare()
        p = pairs(v, odd)
        out["models"].append({"z": z.tolist(), "even neutral": n, "on": len(v.i), "never massive": sum(x[3] for x in p), "pairs": p, "even doublets": higgs(v, odd), "forces": forces(o["kY"], p, grid=np.arange(1, 30, 1.))})
    out["tried"] = tried
    return out


if __name__ == "__main__":
    t0, res = time.time(), []
    D = [o for o in json.load(open(sys.argv[2])) if o.get("D = 0") and o["forces"]["range"]]
    for n, o in enumerate(D):
        r = study(sys.argv[1], o)
        res.append({k: o[k] for k in ("V", "c", "w", "kY", "Y", "algebra", "charges", "confining", "cubic")} | r)
        b = [m for m in r["models"] if not m["never massive"]]
        print(n, len(D), o["V"], o["kY"], o["cubic"], "parities", r["parities"], r["different"], "D = 0", len(r["models"]), "all pairs massive", len(b), round(time.time() - t0), "s", flush=True)
        json.dump(res, open(sys.argv[3], "w"))
