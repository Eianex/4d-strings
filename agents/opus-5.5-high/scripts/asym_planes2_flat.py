# ruff: noqa: E501, E741
r"""F = 0 term by term with the exact 3- and 4-field couplings, D = 0, in the frame where every vev sits in single copies  (task asym-planes-2, part 5)

W3 = eps_abc T T' T'' (one class), W4 = U_i T_a T'_(a+i) T''_(a+2i) (three classes), and UUU.  A vacuum is "clean" when every monomial of every derivative of W3 + W4 with respect to a neutral field has a factor that is off:
no coefficient is needed, no cancellation is used.  Mixed-integer program: on(k, a) for each neutral kind k and copy a, positive sizes with sum c q = -A.
Then the mass matrices of the extra pairs with the same exact tensors, and the least order allowed by charges for what is left.
Run: python FILE SCAN.json PROTON.json OUT.json case kind kY [seconds]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_strings import MIRROR, NAME, String, matrix, tensor
from asym_planes_flat import flat
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix

PATS = {"Z2 (h, l) = (1, 0)": (2, 1, 0), "Z3 (1, 1)": (3, 1, 1), "Z3 (1, 2)": (3, 1, 2), "Z3 (1, 0)": (3, 1, 0), "Z4 (1, 2)": (4, 1, 2), "Z4 (1, 3)": (4, 1, 3), "Z4 (2, 1)": (4, 2, 1)}


def singlets(s):
    """All neutral fields X whose F-term counts (also those that must stay off), with the index of those allowed on."""
    return s.st["N"]


def monomials(X, live, parallel=()):
    """Monomials of dW/dX with 3 and 4 fields: sets of (kind, copy) of live fields.  parallel: pairs of kinds of one class whose vevs point in the same direction, so that eps v v = 0 without any factor off."""
    q = np.array([X[k][1] for k in live])
    look = {}
    for j, v in enumerate(q):
        look.setdefault(tuple(np.round(v, 4) + 0.), []).append(live[j])
    out = set()
    pairs = [(a, b) for i, a in enumerate(live) for b in live[i:]]
    for x in X:
        for a, b in pairs:
            r = -(x[1] + X[a][1] + X[b][1])
            if np.abs(r).max() < 1e-6 and (a, b) not in parallel:
                F = tensor([x[2], X[a][2], X[b][2]])
                for i in np.argwhere(np.abs(F) > .5):
                    out.add(frozenset({(a, int(i[1])), (b, int(i[2]))}))
            for c in look.get(tuple(np.round(r, 4) + 0.), []):
                if c < b:
                    continue
                F = tensor([x[2], X[a][2], X[b][2], X[c][2]])
                for i in np.argwhere(np.abs(F) > .5):
                    out.add(frozenset({(a, int(i[1])), (b, int(i[2])), (c, int(i[3]))}))
    return [m for m in out if not any(o < m for o in out if len(o) < len(m))] if len(out) < 4000 else list(out)


def solve(X, live, mono, A, seconds=60, need=(), weight=None, forbid=(), cover=()):
    """Largest clean support.  need: list of lists of (kind, copy) of which one at least must be on; forbid: supports already found.  cover: list of lists of monomials, at least one of each list must be on."""
    n = 3 * len(live)
    pos = {k: i for i, k in enumerate(live)}
    def ix(f):
        return 3 * pos[f[0]] + f[1]
    q = np.array([X[k][1] for k in live])
    _, sv, vt = np.linalg.svd(np.vstack([q, A[None]]), full_matrices=False)
    B = vt[sv > 1e-6]
    q3 = np.repeat(q @ B.T, 3, axis=0)
    a = A @ B.T
    s = 1 / np.abs(a).max()
    R, Cc, V, lo, hi, row = [], [], [], [], [], 0
    for j in range(q3.shape[1]):
        i = np.flatnonzero(np.abs(q3[:, j]) > 1e-9)
        R += [row] * len(i)
        Cc += (n + i).tolist()
        V += q3[i, j].tolist()
        lo.append(-a[j] * s)
        hi.append(-a[j] * s)
        row += 1
    for i in range(n):                                                 # 1e-3 on <= c <= 3 on
        R += [row, row, row + 1, row + 1]
        Cc += [n + i, i, n + i, i]
        V += [1, -3, 1, -1e-3]
        lo += [-np.inf, 0]
        hi += [0, np.inf]
        row += 2
    for m in mono:
        R += [row] * len(m)
        Cc += [ix(f) for f in m]
        V += [1] * len(m)
        lo.append(0)
        hi.append(len(m) - 1)
        row += 1
    for m in need:
        R += [row] * len(m)
        Cc += [ix(f) for f in m]
        V += [1] * len(m)
        lo.append(1)
        hi.append(np.inf)
        row += 1
    for m in forbid:                                                   # at least one field outside
        o = [i for i in range(n) if i not in m]
        R += [row] * len(o)
        Cc += o
        V += [1] * len(o)
        lo.append(1)
        hi.append(np.inf)
        row += 1
    aux = sorted({f for c in cover for f in c}, key=sorted)             # one binary per monomial, at most each of its factors
    where = {f: 2 * n + i for i, f in enumerate(aux)}
    for f in aux:
        for x in f:
            R += [row, row]
            Cc += [where[f], ix(x)]
            V += [1, -1]
            lo.append(-np.inf)
            hi.append(0)
            row += 1
    for c in cover:
        R += [row] * len(c)
        Cc += [where[f] for f in c]
        V += [1] * len(c)
        lo.append(1)
        hi.append(np.inf)
        row += 1
    e = len(aux)
    M = coo_matrix((V, (R, Cc)), shape=(row, 2 * n + e)).tocsr()
    w = np.ones(n) if weight is None else weight
    r = milp(-np.r_[w, np.zeros(n + e)], constraints=LinearConstraint(M, lo, hi), integrality=np.r_[np.ones(n), np.zeros(n), np.ones(e)], bounds=Bounds(0, np.r_[np.ones(n), np.full(n, 3), np.ones(e)]), options={"time_limit": seconds})
    if r.x is None:
        return r.status, None
    return r.status, [(live[i // 3], i % 3) for i in range(n) if r.x[i] > .5]


def masses(s, X, on, h=None):
    """Exact-tensor masses with the support `on`, sizes fixed by position (generic), one copy axis each."""
    kinds = sorted({k for k, _ in on})
    f = [X[k] for k in kinds]
    vev = np.zeros((len(kinds), 3), complex)
    for j, (k, a) in enumerate(on):
        vev[kinds.index(k), a] = 1 + .37 * np.cos(2.1 * j) + .2j * np.sin(3.3 * j)
    out, M = {}, {}
    for a, b in MIRROR:
        if a in s.st and b in s.st:
            r = []
            for top in (1, 2):
                M[a], T = matrix(s.st, f, vev, a, b, top)
                r.append(3 * len(s.st[b]) - int(np.linalg.matrix_rank(M[a], tol=1e-7)))
            out[a] = r
    return out, M, f, vev


def look(s, chi, N, seconds=60):
    X = s.st["N"]
    ok = {id(v) for v in s.N if v[0] @ chi % N == 0}
    live = [i for i, v in enumerate(X) if id(v) in ok]
    yes, sup = flat(np.array([X[i][1] for i in live]), s.A)
    if not yes:
        return None
    live = [live[i] for i in sup]
    m = monomials(X, live)
    st, on = solve(X, live, m, s.A, seconds)
    return X, live, m, st, on


if __name__ == "__main__":
    scan, pro = (json.loads(open(f).read()) for f in sys.argv[1:3])
    case, kind, kY = sys.argv[4], int(sys.argv[5]), float(sys.argv[6])
    sec = float(sys.argv[7]) if len(sys.argv) > 7 else 60
    res = []
    for p in pro:
        if p["case"] != case or p["kind"] != kind or abs(p["kY"] - kY) > .01:
            continue
        s = String(case, scan[case][kind]["x"], p["w"])
        for a, v in p["patterns"].items():
            if not v["best"] or v["best"][0]:
                continue
            chi, (N, h, l) = np.array(v["best"][2]), next(z for k, z in PATS.items() if a.startswith(k))
            o = look(s, chi, N, sec)
            if o is None:
                continue
            X, live, m, st, on = o
            line = {"w": p["w"], "pattern": a, "delta": chi.tolist(), "live kinds": len(live), "F monomials": len(m), "status": st, "on": on}
            if on:
                line["rank"] = int(np.linalg.matrix_rank(np.array([X[k][1] for k, _ in on]), tol=1e-6))
                line["light"] = masses(s, X, on)[0]
            res.append(line)
            print(case, kind, kY, a[:20], s.confine, {k: x for k, x in line.items() if k not in ("w", "delta", "on", "pattern")}, "on", on and len(on), Counter(NAME[X[k][2]] for k, _ in on or []), flush=True)
    with open(sys.argv[3], "w") as fh:
        json.dump(res, fh)
    assert itertools and linprog
