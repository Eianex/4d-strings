# ruff: noqa  -- scratch (nuc-escape)
"""Max-support FI cone S*_E for every embedding E of SU(3) x SU(2)_L: Y- and stage-independent
lower bound on the unbroken group (scratch, nuc-escape)."""
import itertools
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tests"))
import test_rigid_block_rules as br  # noqa: E402
import test_rigid_vi_u1 as u  # noqa: E402

CLASSES = {"V": br.A_CLASS_V, "VI": br.A_CLASS_VI, "VII": u.A_CLASS_VII}


def sstar(qs, W):
    L = np.array([float(sum(q[i] for q in qs)) for i in range(22)])
    M = np.array([[float(x) for x in q] for q in W]).T
    n = len(W)
    if n == 0:
        return None
    res = linprog(np.r_[np.zeros(n), -np.ones(n)],
                  A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n),
                  A_eq=np.hstack([M, np.zeros_like(M)]), b_eq=-L,
                  bounds=[(0, 1e4)] * n + [(0, 1)] * n, method="highs")
    if res.status != 0:
        return None
    return [W[i] for i in range(n) if res.x[n + i] > 0.5]


def run(cls):
    t = time.time()
    qs = u._model(CLASSES[cls])[0]
    G = u._vac_of(qs, ())
    chains = G["chains"]
    sizes = [len(c) + 1 for c in chains]
    print(cls, len(qs), "factors SU(n):", sizes, flush=True)
    embs = {}
    for fc, ch in enumerate(chains):
        if len(ch) < 2:
            continue
        col = (ch[0], ch[1])
        weak_opts = []
        if len(ch) >= 4:
            weak_opts.append((f"{fc}w", ch[3]))
        for g, ch2 in enumerate(chains):
            if g != fc:
                weak_opts.append((str(g), ch2[0]))
        for k in (1, 2, 3):
            for combo in itertools.combinations(weak_opts, k):
                embs[f"c{fc}-L" + "+".join(c[0] for c in combo)] = (col, [c[1] for c in combo])
    out = {}
    for name, (col, lr) in embs.items():
        T3 = tuple(sum(r[i] for r in lr) for i in range(22))
        W = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0]
        S = sstar(qs, W)
        if S is None:
            out[name] = "infeasible"
            print(f"  {name:20s} |W|={len(W):3d} FI infeasible", flush=True)
            continue
        st = frozenset(r for r in u._model(CLASSES[cls])[3] if all(u._ip(r, q) == 0 for q in S))
        comps = u.vi._factors(st)
        cf = next(len(c) for c in comps if col[0] in c)
        lf = [next((len(c) for c in comps if r in c), 0) for r in lr]
        rk = 22 - np.linalg.matrix_rank(np.array([[float(x) for x in q] for q in S]))
        out[name] = (cf, lf, sorted(len(c) for c in comps), rk)
        print(f"  {name:20s} |W|={len(W):3d} |S*|={len(S):3d} colour-factor roots={cf:3d} "
              f"weak-root factors={lf} unbroken {sorted(len(c) for c in comps)} rank {rk}", flush=True)
    print(cls, "done", round(time.time() - t), "s", flush=True)
    return out


if __name__ == "__main__":
    for c in sys.argv[1:]:
        run(c)
