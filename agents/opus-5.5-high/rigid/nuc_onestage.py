# ruff: noqa  -- scratch (nuc-escape): one-stage SM-targeted sampler
"""Sample D-flat FI vacua whose vevs all sit on SU(3) x SU(2)_L singlet weights of a fixed
regular embedding E (so SU(3) x SU(2)_L is unbroken by construction), with no two vev weights
differing by a root. Tally the unbroken group; for vacua whose colour and weak factors are exactly
SU(3) and SU(2) and that keep a U(1), run the exact hypercharge search of test_rigid_vi_u1.
Usage: nuc_onestage.py CLASS EMB SEED DRAWS"""
import random
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))
import test_rigid_block_rules as br  # noqa: E402
import test_rigid_vi_u1 as u  # noqa: E402

CLASSES = {"V": br.A_CLASS_V, "VI": br.A_CLASS_VI, "VII": u.A_CLASS_VII}


def exact_weights(S, L):
    """Unique exact solution of sum w q = -L on independent rows S (None if not unique/positive)."""
    import sympy as sp
    M = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in S]).T
    b = -sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in L])
    if M.rank() != len(S):
        return None
    sol = (M.T * M).inv() * M.T * b
    if M * sol != b:
        return None
    return [Fr(str(x)) for x in sol]


def main(cls, embkey, seed, draws, kmin=400, kmax=400):
    rng = random.Random(seed)
    qs = u._model(CLASSES[cls])[0]
    roots = u._model(CLASSES[cls])[3]
    G = u._vac_of(qs, ())
    col, lr = u._embeddings(G)[embkey]
    T3 = tuple(sum(r[i] for r in lr) for i in range(22))
    W = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0]
    L = tuple(sum(q[i] for q in qs) for i in range(22))
    Lf = np.array([float(x) for x in L])
    print(cls, embkey, "|W_E|", len(W), flush=True)
    seen, tally, hits = set(), Counter(), []
    t0 = time.time()
    for _ in range(draws):
        order = W[:]
        rng.shuffle(order)
        k = rng.randint(kmin, kmax)
        pool = []
        for q in order:
            if all(u._sub(q, p) not in roots for p in pool):
                pool.append(q)
            if len(pool) >= k:
                break
        M = np.array([[float(x) for x in q] for q in pool]).T
        res = linprog(np.array([rng.random() for _ in pool]), A_eq=M, b_eq=-Lf,
                      bounds=[(0, None)] * len(pool), method="highs")
        if res.status != 0:
            tally["infeasible"] += 1
            continue
        S = tuple(sorted(pool[i] for i in range(len(pool)) if res.x[i] > 1e-9))
        if S in seen:
            continue
        seen.add(S)
        w = exact_weights(list(S), L)
        if w is None or min(w) <= 0:
            tally["inexact"] += 1
            continue
        V = u._vac_of(qs, [qs.index(q) for q in S])
        cf = next(len(c) for c in V["comps"] if col[0] in c)
        lf = next(len(c) for c in V["comps"] if lr[0] in c)
        nonab = sum(len(u._chain(c)) for c in V["comps"])
        nu1 = V["rank"] - nonab
        key = (cf, lf, nu1, tuple(sorted(len(c) for c in V["comps"])))
        tally[key] += 1
        if cf == 6 and lf == 2 and nu1 >= 1 and V["rank"] <= 10:
            sols = u._hypercharges(V, col, lr)
            if sols:
                hits.append((S, sols))
                print("  HIT", key, [(n, s) for n, s, _ in sols][:5], flush=True)
            else:
                tally["sm-group, no Y"] += 1
    print("distinct supports", len(seen), "time", round(time.time() - t0), flush=True)
    for k, v in sorted(tally.items(), key=lambda kv: -kv[1])[:25]:
        print("  ", v, k)
    return hits


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
