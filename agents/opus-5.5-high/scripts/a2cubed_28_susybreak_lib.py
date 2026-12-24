# ruff: noqa: E501
"""Common data for the F term of high order in content 28 (a2cubed-28-susybreak).

Q = charges under the 11 broken directions, orthonormal in the metric of the gauge kinetic terms; the auxiliary
fields D of the broken group have no part along SU(3) x SU(2) x U(1)_Y because neutral vevs and Tr q have none.
`xi`: D = 0 is sum_i |v_i|^2 Q_i = xi in units 1/sqrt(alpha'), xi = - Tr q / 48 pi^2.
"""

import json
from collections import defaultdict

import a2cubed_joint as jo
import a2cubed_orders as ao
import a2cubed_symmetries as sy
import numpy as np

DATA = ao.ru.DATA


class Base:
    def __init__(self, half=3, ids=None):
        m = self.m = ao.Model()
        self.s = sy.Symmetries(m)
        self.even, chi = jo.parity(self.s)
        self.even = [m.s[i] for i in self.even]
        self.x = self.s.values(chi, 2)[0]
        self.odd = [i for i in m.s if i not in set(self.even)]
        a = np.linalg.cholesky(m.fl.lat.gram)
        q = m.q / 432 @ a
        u = np.linalg.svd(q[m.s], full_matrices=False)
        k = int((u[1] > 1e-8 * u[1][0]).sum())
        assert k == 11
        self.Q = q @ u[2][:k].T
        self.tr = q.sum(0)
        assert abs(np.linalg.norm(self.tr @ u[2][:k].T) - np.linalg.norm(self.tr)) < 1e-6
        self.xi = -self.tr @ u[2][:k].T / 48 / np.pi**2
        self.mo = ao.Monomials(m, half, self.even if ids is None else ids)
        self.pos = {int(f): k for k, f in enumerate(self.mo.ids)}

    def flat_set(self, name):
        """Field numbers of a set of a2cubed_flat_sets.json, by charge, sector and R."""
        d = json.loads((DATA / "a2cubed_check_fields.json").read_text())["content 28"]["fields"]
        by = defaultdict(list)
        for i, f in enumerate(self.m.f):
            by[f.n, f.charge, tuple(f.r.tolist())].append(i)
        out, x = [], json.loads((DATA / "a2cubed_flat_sets.json").read_text())["sets"][name]
        for key in x["|v|^2"]:
            a, c = map(int, key.split("."))
            f = next(z for z in d if z["id"] == a) if "id" in d[0] else d[a]
            k = tuple(f["sector"]), tuple(f["components"][c]), tuple(-v for v in f["6 r_B"][1:])
            j = next(i for i in by[k] if i not in out)
            out.append(j)
        return out
