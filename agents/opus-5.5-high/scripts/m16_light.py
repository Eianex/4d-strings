# ruff: noqa: E501
r"""Extra Q pair, neutrinos and late F equations at zeros with ALL class-0 fields on (task m16): the tools of M15 (m15_physics_sizes.one, m15_physics_light.neutrinos), only the largest product of each coupling, coefficients 1/2 to 2 with drawn phases.  ORDERS OF MAGNITUDE.
Run: python FILE LABELS.pkl OUT.json DRAWS POINTS.json@START ...      (points of m16_joint.py or m16_whole.py: x and m_S are taken from them)
"""

import json
import sys
from unittest import mock

import numpy as np
from generic_count_lib import Model, inside
from m15_physics_light import neutral, neutrinos
from m15_physics_sizes import Point, one


class Point16(Point):
    """The extra Q pair may be a mixture: Q of class 0, less the combinations that a Qbar of class t makes heavy."""

    def __init__(self, labels, on, logs):
        m = Model(labels)
        k = [m.c.name.index(v) for v in on]
        b, st = m.lattice(k), {}
        for j, t in enumerate(m.type):
            if t in ("Q", "Qb"):
                st.setdefault(t, []).append(j)
        pair = [(i, j) for i in st["Q"] for j in st["Qb"] if inside(b, m.x[i] + m.x[j]) and sum(inside(b, m.x[i] - m.x[k]) for k in st["Q"]) < 3]
        q0 = sorted({i for i, _ in pair})
        assert len({j for _, j in pair}) == 1
        self.x_bar = pair[0][1]
        self.x_fields, self.x_heavy = q0, [j for j in st["Qb"] if inside(b, m.t - m.x[q0[0]] - m.x[j])]
        for j in q0[1:]:                                                     # the parent class wants one field in the class: the others are added below
            m.type[j] = "Q, mixture"
        with mock.patch("m15_physics_sizes.Model", lambda _: m):
            super().__init__(labels, on, logs)
        assert self.g["X"] == q0[:1]
        self.g["X"], self.g["Xb"] = q0, [self.x_bar]
        self.mix = None

    def tensor(self, kinds, rng, kah=False):
        t = super().tensor(kinds, rng, kah)
        if kinds[0] != "X" or len(self.x_fields) == 1:
            return t
        if self.mix is None:
            a = np.array([[0 if (v := self.size([i, j])) is None else np.exp(v[0]) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random()) for j in self.x_heavy] for i in self.x_fields])
            u, _, _ = np.linalg.svd(a)
            self.mix = u[:, len(self.x_heavy) :].conj()
            assert self.mix.shape[1] == 1
        return np.tensordot(self.mix[:, 0], t, 1)[None]


def main(labels, out, draws, *points):
    res = []
    for f in points:
        a, start = f.split("@")
        q = json.load(open(a))
        z = next(o for o in q.pop("points") if o["start"] == int(start))
        q, x, ms = q | {"start": int(start), "y": z["y"]}, z["x"], z["m_S"]
        n = len(q["on"])
        p = Point16(labels, q["on"], q["y"][:n])
        cl = neutral(p)
        late = sorted((v[1] - 1, p.m.c.name[j], float(f"{np.exp(v[0]):.1e}")) for j in cl[2] if (v := p.size([j])))
        o = {"point": {k: q[k] for k in q if k not in ("y", "on")}, "largest vev": float(np.exp(max(q["y"][:n]))), "F equations whose largest term comes at the degree of the zero or later (vevs, field, size)": [z for z in late if z[0] >= q["degree"]], "neutral fields of class 0, theta, t": [len(cl[k]) for k in (0, 1, 2)]}
        o["extra Q pair"] = [one(p, s, x, ms) for s in range(int(draws))]
        o["neutrinos"] = neutrinos(p, cl[1], int(draws), 5.27e17 * np.sqrt(4 * np.pi / x))
        print({k: v for k, v in o.items() if k != "neutrinos"}, flush=True)
        res.append(o)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
