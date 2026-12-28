"""Fit the universal coefficients of the one-loop masses (data/nosusy_htypes_coef.json).

Three kinds of equations, all linear in the light-vector counts of `nosusy_htypes_mass.matrix`:
  * exact slopes of closed triples on E6E6E6A2A2 (1500 strings, fixed seed) and E8E8E6;
  * every scalar mass of a supersymmetric string is zero;
  * FINE: six fields integrated one by one with a finer rule (error about 0.03), only for the
    directions of count space that the exact equations leave free.

    python nosusy_htypes_fit.py CL6.json CL8.json OUT.json     (CL* from nosusy_htypes_classes.py)
"""
import json
import sys
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left
from nosusy_htypes_classes import Vectors, algebra, parents, whole
from nosusy_htypes_flat import scalars
from nosusy_htypes_mass import matrix, name, table

FINE = json.loads((Path(__file__).parent / "../data/nosusy_htypes_fine.json").read_text())


def triple(A):
    """Indices of three weights that add up to zero, or None."""
    pos = {tuple(x): i for i, x in enumerate(np.round(3 * A).astype(int))}
    for i in range(len(A)):
        for j in range(i, len(A)):
            c = pos.get(tuple(np.round(-3 * (A[i] + A[j])).astype(int)))
            if c is not None:
                return [i, j, c]
    return None


def slopes(L, o):
    """Equations (counts averaged over a triple, exact slope) of one string."""
    V = tuple(o["V"])
    X = Vectors(L, V)
    ps, d = parents(L, V, X)
    T, eq = table(X), []
    for i, p in enumerate(ps):
        out = p["outer"][whole(p["outer"] @ d)] if len(p["outer"]) else p["outer"]
        if not len(out):
            continue
        roots = np.vstack([p["inner"][whole(p["inner"] @ d)], out, -out])
        rows = iter([r for r in o["rows"] if r[0] == i])
        for nm, H in algebra(roots):
            if len(H) < 2:
                continue
            A = out[np.abs(out @ np.linalg.pinv(H) @ H - out).max(1) < 1e-5]
            if not len(A):
                continue
            r = next(rows)
            assert r[1] == nm
            t = triple(A) if r[2] else None
            if t is not None:
                k, M = matrix(T, i, A[t])
                eq.append((dict(zip(k, M.mean(0), strict=True)), r[3]))
    return eq


def zeros(L, o):
    """Counts of every scalar of a supersymmetric string (its masses vanish)."""
    try:
        W, C, X, _ = scalars(L, o["V"])
    except (ValueError, IndexError):   # no scalars
        return []
    T, out = table(X), []
    for i in set(C.tolist()):
        k, A = matrix(T, i, W[C == i])
        out += [(dict(zip(k, a, strict=True)), 0.0) for a in np.unique(A, axis=0)]
    return out


def collect(kind, path, sample=None):
    L, full = Left(kind), json.loads(Path(path).read_text())
    ok = [o for o in full if o["rows"] and o["rows"] != "susy" and o["rows"][0][0] != 9]
    if sample:
        ok = [ok[i] for i in np.random.default_rng(0).permutation(len(ok))[:sample]]
    eq = [e for o in ok if any(r[2] for r in o["rows"]) for e in slopes(L, o)]
    return eq + [e for o in full if o["rows"] == "susy" for e in zeros(L, o)]


def main(six, eight, out):
    exact = collect("E6E6E6A2A2", six, 1500) + collect("E8E8E6", eight)
    L, fine = Left("E6E6E6A2A2"), []
    for f in FINE:
        T = table(Vectors(L, tuple(f["V"])))
        k, M = matrix(T, f["class"], np.array([f["weight"]]))
        fine.append((dict(zip(k, M[0], strict=True)), f["mass"]))
    keys = sorted({k for e in exact + fine for k in e[0]})
    M = np.array([[1.0, *[e[0].get(k, 0) for k in keys]] for e in exact + fine])
    y, n = np.array([e[1] for e in exact + fine]), len(exact)
    c = np.linalg.lstsq(M, y, rcond=1e-9)[0]
    rank = np.linalg.matrix_rank(M, tol=1e-6)
    left = np.linalg.matrix_rank(M[:n], tol=1e-6)
    print(f"equations {n} + {len(fine)}, rank {left} -> {rank}")
    res = np.abs(M @ c - y)
    print(f"largest residual: exact {res[:n].max():.1e}, integrated {res[n:].max():.1e}")
    span = np.linalg.svd(M, full_matrices=False)[2][:rank]
    old = json.loads((Path(__file__).parent / "../data/nosusy_htypes_coef.json").read_text())
    labels = ["one", *map(str, keys)]
    if old["keys"] == labels:
        print(f"largest difference with the stored file {np.abs(c - old['coef']).max():.1e}")
    new = {"keys": labels, "names": ["one", *[name(k) for k in keys]]}
    Path(out).write_text(json.dumps(new | {"coef": c.tolist(), "span": span.tolist()}))


if __name__ == "__main__":
    main(*sys.argv[1:])
