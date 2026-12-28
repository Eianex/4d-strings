# ruff: noqa: E501, E741
r"""String (13, 24, 137, 0, 23): its only falling direction needs one field of each class, where W = a b c x may stop it  (task nosusy-class).  HEURISTIC: one common size kappa for every allowed quartic coupling.

V = m.t + |W^T t|^2 / 2 + e sum (t_b t_c t_x + ...), t = |phi|^2 96 pi^2 / (2 M_s^2), e = 4 kappa^2 g^2 / (96 pi^2).  Roots, copies and the other F terms are left out: they only add squares.
Run: python FILE SCAN.json [V]
"""
import json
import sys

import numpy as np
from higgs_zero_list import COEF
from nosusy_e6_engine import Left
from nosusy_half_order3 import gens, solutions
from nosusy_htypes_flat import Mass
from nosusy_nine_model import String, key
from scipy.optimize import minimize


def quads(s):
    at = {(int(c), key(w)): i for i, (c, w) in enumerate(zip(s.C, s.W, strict=True))}
    I = s.idx
    return np.array([(a, b, c, at[3, key(-s.W[a] - s.W[b] - s.W[c])]) for a in I[0] for b in I[1] if s.W[a] @ s.W[b] < 1 for c in I[2] if (3, key(-s.W[a] - s.W[b] - s.W[c])) in at])


def lowest(s, Q, e, starts=6):
    def f(y):
        t = y * y
        D = s.W.T @ t
        g = s.m + s.W @ D
        x = t[Q]
        p = np.stack([np.prod(np.delete(x, i, 1), 1) for i in range(4)], 1)
        for i in range(4):
            for j in range(4):
                if i != j:
                    k = [z for z in range(4) if z not in (i, j)]
                    np.add.at(g, Q[:, j], e * x[:, k[0]] * x[:, k[1]])
        return s.m @ t + D @ D / 2 + e * p.sum(), 2 * y * g
    r = [minimize(f, np.random.default_rng(i).uniform(.5, 4, len(s.W)), jac=True, method="L-BFGS-B", options={"maxiter": 50000, "maxfun": 100000, "ftol": 1e-15, "gtol": 1e-8}) for i in range(starts)]
    return min(r, key=lambda z: z.fun), sorted(round(float(z.fun), 3) for z in r)


if __name__ == "__main__":
    V = tuple(int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "13,24,137,0,23").split(","))
    o = next(o for o in json.loads(open(sys.argv[1]).read()) if tuple(o["V"]) == V)
    s = String(Left("E6E6E6A2A2"), V, Mass(COEF))
    Q = quads(s)
    print("scalar weights", len(s.W), "negative", int((s.m < 0).sum()), "allowed quartic terms", len(Q))
    for kg in (1., .5, .1):                                               # kappa^2 g^2
        r, v = lowest(s, Q, 4 * kg / (96 * np.pi**2))
        t = r.x**2
        on = t > 1e-3
        print("kappa^2 g^2", kg, "lowest values", v, "on", int(on.sum()), "largest |phi| / M_s", round(float(np.sqrt(2 * t.max() / (96 * np.pi**2))), 3), "rank broken", np.linalg.matrix_rank(s.W[on], tol=1e-4))
        seen = set()
        for q in solutions(o):
            c, a, Y = gens(s.st, *q)
            z = [bool(np.abs(s.W[on] @ g).max() > 1e-3) for g in (c[0], c[1], a, a / 2 + Y)]
            k = (q[0], q[1], q[2]["kY"], tuple(z))
            if k not in seen:
                seen.add(k)
                print("    colour", q[0], "weak", q[1], "k_Y", q[2]["kY"], "| colour broken", z[0] or z[1], "weak broken", z[2], "electromagnetism broken", z[3])
