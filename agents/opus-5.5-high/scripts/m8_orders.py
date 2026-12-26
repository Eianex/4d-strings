# ruff: noqa: E501
"""28:666: least number of vevs of every mass term, Yukawa entry and neutrino operator on a given set of vevs, exactly (integer programmes).

Set: "N" (all singlets neutral under the triality) or a row of the file written by m8_supports.py. Terms neutral modulo the half roots.
Octet: W term O O S; Kaehler term O O S S* (gives the fermion a mass of the order of the gravitino mass times the vevs); mixing with
the gluino through the gauge kinetic function (O S neutral).
Run: PYTHONPATH=<repo>/src:. python FILE N | FILE SUPPORTS.json ROW
"""

import json
import sys

import numpy as np
from det192_filters_fields import KIND, bar
from det192_filters_masses import rank
from m8_common import M8
from scipy.optimize import Bounds, LinearConstraint, milp

NM = {v: k for k, v in KIND.items()}
INF = 999


class Least:
    def __init__(self, m, s, top=40):
        self.a, self.top, self.memo = m.x[s].astype(float), top, {}
        # quick lattice test: residues of the target modulo the span are left to the programme
        self.p = np.linalg.pinv(self.a[:, 1:].T)

    def __call__(self, t, conj=False):
        """Least number of vevs (and conjugate vevs) whose labels add up to t; 999 when no number does."""
        k = (int(t[0]) % 3, *map(int, t[1:]), conj)
        if k in self.memo:
            return self.memo[k]
        b = np.array(k[1:17], float)
        out = INF
        if np.abs(self.a[:, 1:].T @ (self.p @ b) - b).max() < 1e-6:
            a = np.vstack([self.a, -self.a]) if conj else self.a
            n = len(a)
            eq = np.zeros((17, n + 1))
            eq[:16, :n], eq[16, :n], eq[16, n] = a[:, 1:].T, a[:, 0], -3
            r = np.r_[b, k[0]]
            z = milp(np.r_[np.ones(n), 0], constraints=LinearConstraint(eq, r, r), integrality=np.ones(n + 1),
                     bounds=Bounds(np.r_[np.zeros(n), -200], np.r_[np.full(n, self.top), 200]), options={"time_limit": 30})
            if z.x is not None:
                v = np.round(z.x).astype(int)
                assert (eq.astype(int) @ v == r.astype(int)).all()
                out = int(v[:n].sum())
            elif z.status != 2:
                out = -1                                                        # not decided
        self.memo[k] = out
        return out


    def fields(self, t):
        """Positions of the vevs of a shortest product with label t, [] when there is none (cap: `top` of each)."""
        n = len(self.a)
        eq = np.zeros((17, n + 1))
        eq[:16, :n], eq[16, :n], eq[16, n] = self.a[:, 1:].T, self.a[:, 0], -3
        r = np.r_[np.array(t[1:], float), int(t[0]) % 3]
        z = milp(np.r_[np.ones(n), 0], constraints=LinearConstraint(eq, r, r), integrality=np.ones(n + 1),
                 bounds=Bounds(np.r_[np.zeros(n), -200], np.r_[np.full(n, self.top), 200]), options={"time_limit": 30})
        assert z.x is not None or z.status == 2, z.message
        return [] if z.x is None else np.flatnonzero(np.round(z.x[:n]) > 0).tolist()


def steps(a, light):
    """{number of vevs: rank up to there}; `light`: rows that stay light."""
    a = np.array(a)
    v = sorted(set(a[(a < INF) & (a >= 0)].tolist()))
    return {n: rank((a <= n) & (a >= 0)) for n in v}, int((a < 0).sum())


def main(m, s):
    g, least = m.g, Least(m, s)
    x, w = m.x, m.w
    print("vevs", len(s))
    for t, need in (("Q", 1), ("u", 2), ("d", 6), ("e", 5), ("L", 17)):
        a, b = m.ids(t), m.ids(bar(NM[t]))
        mat = [[least(w - x[i] - x[j]) for j in b] for i in a]
        eat = sum(1 for q in g.et if q == NM[t])
        print(t, "pairs", len(b), "eaten", eat, "| rank by number of vevs", *steps(mat, 3), "" if t != "L" else "(17 = mu included)", flush=True)
    o = m.ids((1, 1, 0, 0))
    for i, j in ((21, 21), (21, 23), (23, 23)):
        assert i in o and j in o
        print("octets", i, j, "| W:", least(w - x[i] - x[j]), "| Kaehler:", least(-x[i] - x[j], True), "| gluino mixing:", least(-x[i]) if i == j else "")
    for n, a, b, h in (("up", "Q", "u", bar(NM["L"])), ("down", "Q", "d", "L"), ("lepton", "L", "e", "L")):
        a, b, h = m.ids(a), m.ids(b), m.ids(h)
        t = np.array([[min(((q := least(w - x[i] - x[j] - x[k])) if q_ok(least, w - x[i] - x[j] - x[k]) else INF) for k in h) for j in b] for i in a])
        print(n, "matrix of least orders (rows", a, "columns", b, ")")
        print(t, "rank", steps(t, 0)[0], flush=True)


def q_ok(least, t):
    return least(t) >= 0


if __name__ == "__main__":
    m = M8()
    if sys.argv[1] == "N":
        main(m, m.neutral(m.kept[0]))
    else:
        r = json.load(open(sys.argv[1]))[int(sys.argv[2])]
        main(m, [v[0] for v in r["vevs"]])
