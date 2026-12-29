# ruff: noqa: E501, E741
"""Exact least orders (number of neutral values) of masses and couplings for one set of fields of M34 with B + L unbroken (task m34-base).

Orders are a necessary condition; the size of a term is not computed here.  Families: rank reached with at most n values (matching).
Run: python m34_score.py i,j,k,...        (field numbers that are on)
"""

import sys

import numpy as np
from m34_bl import PAIR
from m34_engine import load
from m34_orders import KEEP, Terms, fields, neutral
from scipy.optimize import linear_sum_assignment as lsa


def assign(T):
    i, j = lsa(np.where(T > 98, 1e4, T))
    return sorted(int(x) for x in T[i, j])


def cheapest(T, k):
    """Least total order of k entries in different rows and columns; None if there are not k."""
    n, m = T.shape
    B = 1e4
    C = np.block([[np.where(T > 98, B, T).astype(float), np.zeros((n, n - k))], [np.zeros((m - k, m)), np.full((m - k, n - k), B)]])
    i, j = lsa(C)
    t = C[i, j].sum()
    return None if t >= B else int(t)


def ladder(Y, Mx=None):
    """Orders of the masses of the light families: rows of Y, then the mirror rows Mx on the same columns (three light columns are left)."""
    k0 = 0 if Mx is None else len(Mx)
    base = 0 if Mx is None else cheapest(Mx, k0)
    if base is None:
        return "mirrors not massive"
    out = [0]
    for k in (1, 2, 3):
        T = Y if Mx is None else np.vstack([Y, Mx])
        best = None
        if Mx is None:
            best = cheapest(T, k)
        else:                                                           # all mirror rows used and k rows of Y
            import itertools
            for r in itertools.combinations(range(len(Y)), k):
                c = cheapest(np.vstack([Y[list(r)], Mx]), k + k0)
                best = c if best is None or (c is not None and c < best) else best
        if best is None:
            out.append(None)
            break
        out.append(best - base)
    return [out[i + 1] - out[i] if out[i + 1] is not None else None for i in range(len(out) - 1)]


def study(s, odd, on, half=5, top=10, ops=True, verbose=True):
    drop = [s.colour, s.weak]
    T = Terms(s, on, half, drop)
    f = lambda n, p: fields(s, n, odd, p)                                 # noqa: E731
    tab = lambda A, B, x=(), top=top: np.array([[T.order((a, b, *x), top) for b in B] for a in A])   # noqa: E731
    K = np.vstack([s.colour, s.weak, *[s.hidden[i] for i in KEEP], s.Y[None]])
    full = np.linalg.matrix_rank(np.vstack([s.P, s.gauge]), tol=1e-6)
    r = {"on": on, "U(1) left besides B + L": int(full - np.linalg.matrix_rank(np.vstack([K, s.P[on]]), tol=1e-6)) - 1}
    r["F"] = {n: sum(1 for k in neutral(s, odd) if T.order((k,), 7) == n) for n in range(2, 8)}
    mu = tab(f("Hu", 0), f("Hd", 0))
    r["mu"] = mu.tolist()
    r["e even"], r["d even"], r["x"] = (tab(a, b).tolist() for a, b in ((f("e", 0), f("~e", 0)), (f("d", 0), f("~d", 0)), (fields(s, "x"), fields(s, "~x"))))
    Md = tab(f("~d", 1), f("d", 1))
    r["d odd"] = assign(Md)
    for h in f("Hu", 0):
        r[f"up {h}"] = ladder(tab(f("Q", 1), f("u", 1), (h,), 7))
    for h in f("Hd", 0):
        r[f"down {h}"] = ladder(tab(f("Qd", 1), f("d", 1), (h,), 7), Md)
        r[f"lepton {h}"] = ladder(tab(f("L", 1), f("e", 1), (h,), 7))
    if verbose:
        for k, v in r.items():
            print("  ", k, v)
    return r


if __name__ == "__main__":
    s, odd = load()
    for a in sys.argv[1:]:
        study(s, odd, [i for i in map(int, a.split(",")) if i not in PAIR])
