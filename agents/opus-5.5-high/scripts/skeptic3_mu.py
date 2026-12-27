# ruff: noqa: E501
"""What the covector of `parity_light_higgs_31` does not cover (skeptic-3). Own code.

(a) K terms H_u L v...v vbar...vbar: least number of vevs with charges and sectors conserved (necessary conditions).
(b) which further neutral components, switched on (by the F equations, say), destroy every covector.
(c) terms with exp(-n S): least n for which H_u L v... can be neutral. The shift of S is fixed by Tr q.
Run: python FILE F28.json FLAT_SETS.json
"""

import json
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def least(a, g, b, gb):
    """Least number of factors with a.T n = b and sectors g.T n = gb mod (6, 3), n >= 0 integer."""
    n = len(a)
    m = np.vstack([np.hstack([a.T, np.zeros((a.shape[1], 2))]), np.hstack([g.T, -np.diag([6, 3])])])
    r = np.r_[b, gb]
    s = milp(np.r_[np.ones(n), 0, 0], constraints=LinearConstraint(m, r, r), integrality=np.ones(n + 2),
             bounds=Bounds(np.r_[np.zeros(n), -99, -99], np.r_[np.full(n, 40), 99, 99]), options={"time_limit": 20})
    return (None, s.status) if s.x is None else (round(s.fun), [(i, int(v)) for i, v in enumerate(np.round(s.x[:n])) if v])


def main(path, sets):
    f = json.load(open(path, encoding="utf8"))["fields"]
    on = json.load(open(sets, encoding="utf8"))["sets"]["parity_light_higgs_31"]["index"]
    x, g = np.array([a["x"] for a in f]), np.array([a["g"] for a in f])
    lab, y6 = np.array([a["lab"] for a in f]), np.array([a["6Y"] for a in f])
    h = next(i for i in range(len(f)) if tuple(g[i]) == (3, 0) and lab[i, 2] == 1 and y6[i] == 3)
    ls = [i for i in range(len(f)) if lab[i, 2] == -1 and y6[i] == -3]
    print("H_u", h, "L", ls)
    scale = np.gcd.reduce(np.abs(x), axis=0)
    z = x // np.where(scale, scale, 1)
    print("(a) K terms, least number of vevs and conjugate vevs:")
    a, ga = np.vstack([z[on], -z[on]]), np.vstack([g[on], -g[on]])
    for j in ls:
        print("   L", j, tuple(map(int, g[j])), least(a, ga, -(z[h] + z[j]), -(g[h] + g[j])))
    pair = z[[h] * len(ls)] + z[ls]

    def covector(s):
        r = linprog(np.zeros(15), A_ub=-np.vstack([z[s], pair]), b_ub=np.r_[np.zeros(len(s)), -np.ones(len(ls))], bounds=(None, None), method="highs")
        return r.status == 0

    neutral = [i for i in range(len(f)) if not lab[i, :3].any() and not y6[i] and i not in on and not any(
        (x[i] + s * w == x[k]).all() and tuple(g[i]) == tuple(g[k]) and lab[k, 2] for w in [2 * x[h] * 0] for s in (1,) for k in range(len(f)))]
    print("(b) covector for the set itself:", covector(on))
    ok = [i for i in neutral if covector([*on, i])]
    print("   further neutral components", len(neutral), "| can be added alone keeping a covector", len(ok), ok)
    t = x.sum(0) / scale.clip(1)
    print("(c) H_u L v... with exp(-n S): least n in units of Tr q / 12 (one level-1 unit)")
    for j in ls:
        # sum k v + H + L = - n Tr q / 12 ; k >= 0, n >= 0
        m = np.hstack([z[on].T, (t / 12)[:, None]])
        r = linprog(np.r_[np.zeros(len(on)), 1], A_eq=m, b_eq=-(z[h] + z[j]), bounds=(0, None), method="highs")
        print("   L", j, None if r.x is None else round(r.fun, 4))


if __name__ == "__main__":
    main(*sys.argv[1:])
