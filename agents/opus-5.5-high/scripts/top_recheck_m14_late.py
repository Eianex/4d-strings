# ruff: noqa: E501
"""M14 with B + L - 2Y and every field it allows on: least number of vevs of every entry of the d and e mass matrices (task top-recheck).

Integer programme per entry: charges, sectors and H-momentum exact, least number of vevs. Each solution is then put through the complete rule (whole left and
right momentum); if it fails, other numbers of vevs and objectives are tried, so 'complete' is an upper bound and 'charges' a lower bound of the true order.
Run: python FILE M14Z3.json OUT.json [most vevs]
"""

import json
import sys
import time

import numpy as np
import top_recheck_second as se
import top_recheck_vacua as tv
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def orders(s, i, j, most, rng, tries=6):
    c, on, D = s.c, s.on, se.D
    k = len(on)
    q, g, r = c.q[on].astype(float), c.g[on].astype(float), c.r[on][:, 1:].astype(float)
    qb, gb, rb = (c.q[i] + c.q[j]).astype(float), (c.g[i] + c.g[j]).astype(float), (c.r[i] + c.r[j])[1:].astype(float)
    # unknowns: numbers n, three whole numbers of the sectors, three m
    A = [np.r_[row, np.zeros(6)] for row in q.T]
    b = list(-qb)
    for t, mod in enumerate((2, 3, 3)):
        e = np.zeros(6)
        e[t] = -mod
        A.append(np.r_[g[:, t], e])
        b.append(-gb[t])
    for t in range(3):                                             # m_t D = (N - 2) D / 2 - sum r, N = n + 2
        e = np.zeros(6)
        e[3 + t] = D
        A.append(np.r_[r[:, t] - D / 2, e])
        b.append(-rb[t])
    A, b = np.array(A), np.array(b)
    lo, hi = np.r_[np.zeros(k), -np.full(3, 99.0), np.zeros(3)], np.r_[np.full(k, 9.0), np.full(6, 99.0)]
    first, least = None, 1
    while least <= most:
        z = milp(np.r_[np.ones(k), np.zeros(6)], constraints=[LinearConstraint(A, b, b), LinearConstraint(np.r_[np.ones(k), np.zeros(6)][None], least, most)], bounds=Bounds(lo, hi), integrality=np.ones(k + 6), options={"time_limit": 20})
        if z.status == 2 or z.x is None:
            return first, None, None if z.status == 2 else "time"
        n = round(z.fun)
        first = first or n
        for t in range(tries):
            if t:
                z = milp(np.r_[rng.random(k), np.zeros(6)], constraints=[LinearConstraint(A, b, b), LinearConstraint(np.r_[np.ones(k), np.zeros(6)][None], n, n)], bounds=Bounds(lo, hi), integrality=np.ones(k + 6), options={"time_limit": 20})
                if z.x is None:
                    continue
            x = np.rint(z.x[:k]).astype(int)
            ids = [i, j, *(on[a] for a in range(k) for _ in range(x[a]))]
            assert c.term(ids, True), "the programme and the rules disagree"
            if c.term(ids):
                return first, n, " ".join(s.name[on[a]] + (f"^{x[a]}" if x[a] > 1 else "") for a in range(k) if x[a])
        least = n + 1
    return first, None, None


def never(s, i, j):
    """True: no non-negative (even fractional) numbers of vevs cancel the charges and leave m >= 0, so the entry vanishes at every order."""
    c, on, D = s.c, s.on, se.D
    A = np.r_[c.q[on].T, D / 2 - c.r[on][:, 1:].T].astype(float)    # charges = 0; sum over n of (D/2 - r_t) + base = m_t D >= 0
    q0, r0 = -(c.q[i] + c.q[j]).astype(float), (c.r[i] + c.r[j])[1:].astype(float)
    z = linprog(np.zeros(len(on)), A_eq=A[:22], b_eq=q0, A_ub=-A[22:], b_ub=-r0, bounds=(0, None), method="highs")
    return z.status == 2


def main(src, out, most="16"):
    r = next(x for x in json.load(open(src)) if x["kind"] == "B+L-2Y")
    tv.KEY["ALL"], tv.support = "40658D881442", lambda name: r["names"]
    s, rng, res = tv.Set("ALL"), np.random.default_rng(3), {}
    lab, sg = s.c.c.lab.tolist(), s.c.c.sign
    for t in ("e", "d"):
        a, b = ([i for i, x in enumerate(lab) if x == [sg * v for v in w]] for w in tv.PAIRS[t])
        t0 = time.time()
        z = [[orders(s, i, j, int(most), rng) for j in b] for i in a]
        res[t] = {"charges, sectors, H": [[v[0] for v in w] for w in z], "complete": [[v[1] for v in w] for w in z], "terms": [[v[2] for v in w] for w in z], "seconds": round(time.time() - t0)}
        res[t]["never, at any order (1 = yes)"] = no = [[int(never(s, i, j)) for j in b] for i in a]
        res[t]["largest rank at any order"] = int(np.linalg.matrix_rank(np.where(np.array(no) == 1, 0, rng.uniform(0.5, 1.5, (len(a), len(b))))))
        cap = [n for w in z for _, n, _ in w if n]
        # rank with random sizes of every entry of at most n vevs
        res[t]["rank by order"] = {n: int(np.linalg.matrix_rank(np.array([[rng.uniform(0.5, 1.5) if v[1] and v[1] <= n else 0 for v in w] for w in z]))) for n in sorted(set(cap))}
        print(t, json.dumps({k: v for k, v in res[t].items() if k != "terms"}), flush=True)
        with open(out, "w") as f:
            f.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
