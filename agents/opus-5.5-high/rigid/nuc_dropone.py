# ruff: noqa  -- scratch (nuc-escape): vary Y out of the stage-one torus, one vev direction at a time
"""For a stage-one vacuum S and embedding E, drop one vev weight q_k at a time: the hypercharges
Y in the commutant of SU(3) x SU(2)_L and of S minus q_k (exact search of test_rigid_vi_u1).
For every new Y (not orthogonal to q_k), evaluate it at ONE stage: candidates C(Y) = all fields
that are SM singlets with Y = 0; maximal FI support S*(Y) (LP); its stabiliser (lower bound on
the unbroken group of every D-flat vacuum with this Y, any stages, any vev shapes).
Usage: nuc_dropone.py VACUUM EMB"""
import signal
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))
import test_rigid_block_rules as br  # noqa: E402
import test_rigid_vi_u1 as u  # noqa: E402

VAC = {**{k: (br.A_CLASS_VI, v) for k, v in u.U1_VACUA.items()},
       **{k: (br.A_CLASS_VI, v) for k, v in u.SU5_VACUA.items()},
       **{k: (br.A_CLASS_VI, v) for k, v in u.SU6SQ_VACUA.items()},
       **{k: (br.A_CLASS_VI, v) for k, v in br._VI_SUPPORTS.items()}}


def evaluate(qs, col, lr, y):
    roots = u._model_vi()[3]
    T3 = tuple(sum(r[i] for r in lr) for i in range(22))
    C = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0
         and u._ip(q, y) == 0]
    L = np.array([float(sum(q[i] for q in qs)) for i in range(22)])
    M = np.array([[float(x) for x in q] for q in C]).T
    n = len(C)
    res = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]),
                  b_ub=np.zeros(n), A_eq=np.hstack([M, np.zeros_like(M)]), b_eq=-L,
                  bounds=[(0, 1e4)] * n + [(0, 1)] * n, method="highs")
    if res.status != 0:
        return ("noFI", len(C))
    S = [C[i] for i in range(n) if res.x[n + i] > 0.5]
    st = frozenset(r for r in roots if all(u._ip(r, q) == 0 for q in S))
    comps = u.vi._factors(st)
    cf = next(len(c) for c in comps if col[0] in c)
    lf = next(len(c) for c in comps if lr[0] in c)
    rk = 22 - np.linalg.matrix_rank(np.array([[float(x) for x in q] for q in S]))
    return (cf, lf, rk, tuple(sorted(len(c) for c in comps)))


LIMIT = 150


def _alarm(*_):
    raise TimeoutError


signal.signal(signal.SIGALRM, _alarm)


def main(name, embkey):
    a, sup = VAC[name]
    qs = u._model(a)[0]
    V0 = u._vac_of(qs, sup)
    col, lr = u._embeddings(V0)[embkey]
    print(name, embkey, flush=True)
    base = u._hypercharges(V0, col, lr)
    print("  stage-one Y:", len(base), Counter(evaluate(qs, col, lr, y) + (n,) for n, s, y in base), flush=True)
    tally = Counter()
    for k in range(len(sup)):
        t = time.time()
        sub = sup[:k] + sup[k + 1:]
        V = u._vac_of(qs, sub)
        qk = qs[sup[k]]
        signal.alarm(LIMIT)
        try:
            sols = [x for x in u._hypercharges(V, col, lr) if u._ip(x[2], qk) != 0]
        except TimeoutError:
            print(f"  drop {k}: timeout after {LIMIT} s", flush=True)
            tally["timeout"] += 1
            continue
        finally:
            signal.alarm(0)
        res = Counter(evaluate(qs, col, lr, y) + (n,) for n, s, y in sols)
        print(f"  drop {k}: {len(sols)} new Y, {round(time.time() - t)} s", dict(res), flush=True)
        tally.update(res)
    print("TOTAL", dict(tally), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
