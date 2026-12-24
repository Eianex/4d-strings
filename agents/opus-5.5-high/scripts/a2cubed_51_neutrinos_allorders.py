# ruff: noqa: E501
"""Orders beyond the tables of a2cubed_51_neutrinos_search.py for stored sets: integer programme on the labels.

For an operator O the least number of vevs n >= 0 with charge(O) + sum n_i q_i = 0, sectors 0 mod (6, 3), and r_i sums allowed
(rules G, S, H, P); no solution = forbidden at every order of W. Rules N and I can only raise the order. The same with conjugate
vevs allowed gives the order in the Kaehler potential (L H_u N with one spurion of supersymmetry breaking).
Run: python FILE SETS.jsonl OUT.jsonl [number of sets]
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_51_neutrinos_search as se
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

CAP = 40


class Orders:
    def __init__(self, t, s):
        self.t, c = t, t.c
        self.on = [t.ids[b] for b in range(50) if s >> b & 1]
        q = np.vstack([c.q, *[c.roots]]).astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
        u, sv, _ = np.linalg.svd(q[: len(c.q)].T, full_matrices=False)
        self.q = q[: len(c.q)] @ u[:, sv > 1e-8 * sv[0]]
        self.memo = {}

    def order(self, ex, kahler=False):
        """Least number of vevs, or se.BIG if none. ex: component indices of the operator."""
        c, on = self.t.c, self.on
        b = -self.q[ex].sum(0)
        key = (tuple(np.round(b, 6)), tuple(c.n[ex].sum(0) % (6, 3)), tuple(c.r[ex].sum(0)), tuple(c.pr[ex].sum(0)), kahler)
        if key in self.memo:
            return self.memo[key]
        a, n = self.q[on].T, len(on)
        if kahler:
            a = np.hstack([a, -a])
        k = a.shape[1]
        z = linprog(np.ones(k), A_eq=a, b_eq=b, bounds=(0, None), method="highs")
        if z.status or z.fun > CAP:
            self.memo[key] = se.BIG
            return se.BIG
        if kahler:
            cons = [LinearConstraint(a, b - 1e-7, b + 1e-7)]
            r = milp(np.ones(k), integrality=np.ones(k), bounds=Bounds(0, CAP), constraints=cons, options={"time_limit": 10})
        else:                                                         # more integers: sectors (2), roots of the picture changes (9)
            nn, rr, pp = c.n[on].T, c.r[on].T, c.pr[on].T
            ro = np.array([e for z in c.steps for e, _ in z]).T        # 6 x 9, plane by plane
            pic = np.kron(np.eye(3), np.ones(3))
            one = np.block([[a, np.zeros((len(a), 11))], [nn, np.diag([-6, -3]), np.zeros((2, 9))],
                            [rr, np.zeros((3, 2)), -6 * pic], [pp, np.zeros((6, 2)), ro]])
            rhs = np.r_[b, -c.n[ex].sum(0), 6 - c.r[ex].sum(0), -c.pr[ex].sum(0)]
            r = milp(np.r_[np.ones(k), np.zeros(11)], integrality=np.ones(k + 11), bounds=Bounds(np.r_[np.zeros(k), -99, -99, np.zeros(9)], np.r_[np.full(k, CAP), np.full(11, 99)]),
                     constraints=[LinearConstraint(one, rhs - 1e-6, rhs + 1e-6)], options={"time_limit": 20})
        v = se.BIG if r.x is None else round(r.fun)
        self.memo[key] = v
        return v


def study(t, s):
    o, g, c = Orders(t, s), t.g, t.c
    hu = c.comp((se.HU, 0), 0, 0, -1)
    hl = np.array([[o.order([i, j]) if (t.x[p] + t.x[q]) % 3 == 0 else se.BIG for q, j in g["H L"][1]] for p, i in g["H L"][0]])
    nu = np.array([[o.order([c.comp(q, 0, 0, 1), hu, j]) for _, j in t.nn] for q, _ in (g["H L"][1][k] for k in t.lx[2])])
    nn = np.array([[o.order([i, j]) for _, j in t.nn] for _, i in t.nb])
    p = [i for i in t.hx[2] if g["H L"][0][i][0][0] != se.HU]
    r = {"mu: direct entries": {g["H L"][1][j][0][0]: int(hl[t.top_h, j]) for j in t.lx[1]}}
    five = hl[np.ix_([*p, t.top_h], t.lx[1])]
    r["mu effective"] = se.weight(five) - se.weight(five[:4])
    r["neutrino, W"] = se.neutrino(nn, hl[np.ix_(t.hx[1], t.lx[2])], nu)
    r["neutrino, least direct entry by L"] = {g["H L"][1][k][0][0]: int(nu[a].min()) for a, k in enumerate(t.lx[2])}
    ka = np.array([[o.order([c.comp(q, 0, 0, 1), hu, j], True) for _, j in t.nn] for q, _ in (g["H L"][1][k] for k in t.lx[2])])
    r["neutrino, Kaehler"] = se.neutrino(nn, hl[np.ix_(t.hx[1], t.lx[2])], ka)
    return r


def main(sets, out, most=99):
    t = se.Tables(6)
    t.top_h = next(i for i, (q, _) in enumerate(t.g["H L"][0]) if q[0] == se.HU)
    rows = [json.loads(x) for x in Path(sets).read_text().splitlines()]
    seen = set()
    with open(out, "w", encoding="utf8") as fo:
        for x in sorted(rows, key=lambda x: x["cost"])[: int(most)]:
            s = sum(1 << t.keys.index(tuple(q)) for q in x["set"])
            if s in seen:
                continue
            seen.add(s)
            t0 = time.time()
            r = {"set": x["set"], "low orders": {k: v for k, v in x.items() if k not in ("set", "seed")}, **study(t, s)}
            print({k: v for k, v in r.items() if k != "set"}, f"{time.time() - t0:.0f} s", flush=True)
            fo.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
