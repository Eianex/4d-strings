# ruff: noqa: E501, E731, E741
r"""The string A7^2 D5^2, number 48: content, D = 0 with the half turn and baryon triality, masses and couplings by charges and classes  (task asym-planes, part 6)

Couplings: gauge charge zero (all 22 directions), number of point states a multiple of 3 (follows from the charges), class of g equal to 1, class of B3 zero (follows).
Least number of vevs k of every term by an integer program.  No coefficient is computed and F = 0 is only counted.
Run: python FILE MODEL.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import state_table
from asym_planes_flat import flat
from scipy.optimize import Bounds, LinearConstraint, milp


class Monomials:
    """Least number of neutral fields that cancel a charge."""

    def __init__(self, q):
        D = next(d for d in range(1, 5000) if np.abs(np.round(d * q) - d * q).max() < 1e-4)
        self.q = np.round(D * q).astype(int)
        assert np.abs(self.q / D - q).max() < 1e-6
        _, sv, vt = np.linalg.svd(q, full_matrices=False)
        self.D, self.B = D, vt[sv > 1e-6]
        self.memo = {}

    def __call__(self, p, top=40):
        """k such that some monomial of degree k has charge -p; None if there is none up to `top`."""
        k = tuple(np.round(p, 5) + 0.)
        if k not in self.memo:
            self.memo[k] = None
            r = p - (p @ self.B.T) @ self.B
            if np.abs(r).max() < 1e-6:
                A, b = self.q @ self.B.T / self.D, -p @ self.B.T
                s = milp(np.ones(len(A)), constraints=[LinearConstraint(A.T, b - 1e-6, b + 1e-6), LinearConstraint(np.ones((1, len(A))), 0, top)], integrality=np.ones(len(A)), bounds=Bounds(0, top), options={"time_limit": 60})
                if s.status == 0:
                    n = np.round(s.x)
                    assert np.abs(n @ self.q / self.D + p).max() < 1e-5
                    self.memo[k] = int(n.sum())
        return self.memo[k]


def mass(st, a, b, mono, seed=0):
    """Mass matrix between two species: least degrees by charges, and its rank with independent coefficients that respect W -> -W.  (rank, masses with one common size of the vevs, degree matrix)"""
    (P, G, _), (R, H, _) = st[a], st[b]
    K = np.array([[-1 if (k := mono(p + r)) is None else k for r in R] for p in P])
    M = np.random.default_rng(seed).normal(size=K.shape) * (K >= 0)
    M = M - G @ M @ H.T
    return int(np.linalg.matrix_rank(M, tol=1e-8)), K, M


if __name__ == "__main__":
    m = json.loads(open(sys.argv[1]).read())
    st, A, on = state_table(m)
    q = np.array(sorted({tuple(np.round(v, 9) + 0.) for v in on}))
    yes, sup = flat(q, A)
    assert yes
    q = q[sup]
    print("states", {k: len(v[0]) for k, v in st.items()})
    print("neutral charge vectors on", len(q), "rank", np.linalg.matrix_rank(q, tol=1e-6))
    mono = Monomials(q)
    out = {"on": len(q)}
    for a, b in (("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u")):
        if b not in st:
            continue
        r, K, _ = mass(st, a, b, mono)
        out[a] = {"numbers": K.shape, "rank": r, "degrees": dict(Counter(K.ravel().tolist()))}
        print(a, out[a], flush=True)
    P, G, _ = st["N"]
    eq = Counter(str(mono(p)) for p in P)
    print("neutral states, degree of a monomial with the opposite charge", dict(eq))
    out["F"] = dict(eq)
    for nm, three in (("Q u H_u", ("Q", "u", "H_u")), ("Q d H_d", ("Q", "d", "L or H_d")), ("e L H_d", ("e", "L or H_d", "L or H_d")), ("u d d", ("u", "d", "d")), ("Q Q Q L", ("Q", "Q", "Q", "L or H_d")), ("u u d e", ("u", "u", "d", "e"))):
        best = Counter()
        sets = [sorted({(*np.round(p, 9) + 0., x) for p, x in zip(st[n][0], st[n][2], strict=True)}) for n in three]
        for c in itertools.product(*sets):
            best[mono(sum(np.array(x[:-1], float) for x in c)), "".join(x[-1] for x in c)] += 1
        out[nm] = {str(k): v for k, v in best.items()}
        print(nm, out[nm], flush=True)
    with open(sys.argv[2], "w") as fh:
        json.dump(out, fh, indent=1)
