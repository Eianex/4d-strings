"""Loop over the integer program of det192_28_684_cov.py with cuts that never lose a solution.

For a solution (y, S): S is enlarged to every class with y.s >= 0. If the charges alone do not allow
the masses with this larger set (entry (a, b) is allowed iff -(a + b) is in the cone of S; needed
matching), every subset fails too, and the program goes on with "something outside S is on".
A set that passes is reduced to the face of the cone that holds -T (what D = 0 lets be on) and
tested again; survivors are written to local/h/sets_<mode>_<h>.json.
Run: ... python FILE {su5|sm} H WANTED MAXITER [SEED]
"""

import json
import sys
import time

import det192_28_684_cov as cov
import det192_28_684_lib as lib
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog


def in_cone(S, t):
    r = linprog(np.zeros(len(S)), A_eq=S.T, b_eq=t, bounds=(0, None), method="highs")
    return r.status == 0


def matching(p, h, S):
    """{type: size of the best matching allowed by the charges} and the types that fall short."""
    ch, out, memo = p.iq / p.den, {}, {}
    for t, (a, b, need) in cov.NEED.items():
        ia, ib = p.of(a), p.of(b)
        m = np.zeros((len(ia), len(ib)))
        for i, x in enumerate(ia):
            for j, z in enumerate(ib):
                w = ch[x] + ch[z]
                key = tuple(np.round(w * p.den).astype(int))
                if key not in memo:
                    memo[key] = in_cone(S, -w)
                m[i, j] = memo[key]
        if t == "L" and m[:, list(ib).index(h)].any():
            out["mu"] = 1
        if t in "Qu":
            m = np.delete(m, list(ia).index(cov.TOP[h][t == "u"][0]), 0)
        r, c = linear_sum_assignment(-m)
        out[t] = int(m[r, c].sum())
    bad = [t for t, (_, _, n) in cov.NEED.items() if out[t] < n]
    return out, bad


def face(S, t):
    """Rows of S that can be positive in S^T x = -t, x >= 0."""
    n, on = len(S), set()
    for i in range(n):
        if i in on:
            continue
        c = np.zeros(n)
        c[i] = -1
        r = linprog(c, A_eq=S.T, b_eq=-t, bounds=(0, 1e4), method="highs")
        if r.status == 0:
            on |= set(np.flatnonzero(r.x > 1e-7).tolist())
    return sorted(on)


def main(mode, h, wanted, itmax, seed=0):
    f, _, _ = lib.load()
    p, rng = lib.Pieces(f), np.random.default_rng(seed)
    grow, got, t0 = [], [], time.time()
    path = lib.WORK / f"sets_{mode}_{h}.json"
    for it in range(itmax):
        co = None if it % 2 else rng.normal(size=80)[:cov_size(p, mode)] - .5
        r, on, y, s = cov.program(p, h, mode == "su5", limit=60, grow=grow, cost_on=co)
        if on is None:
            print(it, "program:", r.status, r.message, f"cuts {len(grow)}", flush=True)
            if r.status == 2:
                return
            continue
        C = np.array([x for x, _ in s])
        big = [i for i in range(len(s)) if C[i] @ y >= -1e-5]
        out, bad = matching(p, h, C[big])
        if "mu" in out:
            big = on
            out, bad = matching(p, h, C[big])
        if not bad:
            small = [big[i] for i in face(C[big], p.it / p.den)]
            out, bad2 = matching(p, h, C[small])
            rk = np.linalg.matrix_rank(C[small])
            print(it, "PASS" if not bad2 else "face fails", bad2, len(big), len(small), "rank", rk,
                  out, f"{time.time() - t0:.0f} s", flush=True)
            if not bad2:
                got.append({"y": y.tolist(), "pieces": [s[i][1] for i in small], "match": out,
                            "rank": int(rk)})
                path.write_text(json.dumps(got))
                if len(got) >= wanted:
                    return
            grow.append(set(small))
        else:
            grow.append(set(big))
            print(it, "cut", len(big), bad, out, flush=True)


def cov_size(p, mode):
    c5 = p.su5()
    return len(cov.classes(p, [i for i in p.of("1") if not (mode == "su5" and c5[i])]))


if __name__ == "__main__":
    a = sys.argv
    main(a[1], int(a[2]), int(a[3]), int(a[4]), int(a[5]) if len(a) > 5 else 0)
