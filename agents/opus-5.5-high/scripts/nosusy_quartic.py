# ruff: noqa: E501
r"""Model 610 inside its tachyon-free region: tree-level quartic of g^2 |A|^2 |B|^2 between scalars that keep different supersymmetries  (task nosusy-cubic).

A in theta^-1 (or theta^-1 h), B in theta^3 h (or theta^3).  Exchange of the massive scalars H of theta^2 h: method and formulas of e6_mixed_quartic and
e6_valley_p_quartic (model P), only the lattice changes.  `flat`: smallest sum_B lambda_AB |B|^2 over the D-flat |B|^2 with sum 1 (estimate with the light H), and then
the complete lambda of the pairs of that direction.  Negative: the origin is a saddle at quartic order.
Points: planes OPPOSITE + n CUSP of e6_region_610 (n = 20 is stored; larger n = lighter gravitino, m_3/2^2 = 2 y_n^2 M_s^2, y_n^2 about 1/n).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ORB5 [n ...]
"""
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_mixed_quartic as mq
import e6_region_610 as rg
import e6_region_masses as em
import e6_valley_p_quartic as vq
import numpy as np
import verify_610_hamiltonian as vh

from strings4d import front_a3 as fa


class Shell:
    """What `vq.Exchange` reads from a model, for 610."""
    odd = 0

    def __init__(self, orb5):
        import e6_vacuum_2532 as vc
        self.orb = pickle.loads(Path(orb5).read_bytes())["orb"]
        _, u, k = fa._int_row_reduce((self.orb.A + vc.vm.sp.eye(28)).tolist())
        b = vc.vm.sp.Matrix(u[k:])
        self.basis = vc.vm.sp.Matrix(fa._lll(vc.vm.num(b * (self.orb.gram_l + self.orb.gram_r) * b.T)).tolist()) * b
        g = vc.vm.num(self.basis * (self.orb.gram_l - self.orb.gram_r) * self.basis.T)
        c, o, t = rg.CUSP, rg.OPPOSITE, rg.THIRD
        assert abs(c @ g @ c) < 1e-9 and abs(o @ g @ c + 2) < 1e-9 and abs(t @ g @ t + 12) < 1e-9
        self.form = g
        self.x = {m["index"]: m for m in json.loads(rg.no.DATA.read_text())["models"]}[610]

    def model(self, w):
        m = vh.Model(rg.moved(self.orb, self.basis, w), self.x["d"], self.x["eps"])
        m.seen = Counter()
        return m


class Ex(vq.Exchange):
    def __init__(self, orb5, point, n=20):
        sh = Shell(orb5)
        w = rg.PLANES[point].copy()
        w[0] += (n - 20) * rg.CUSP
        self.y2 = self._light(sh, w)
        vq.mp.get, keep = (lambda _: (sh, {point: w})), vq.mp.get
        old, vq.mp.model = vq.mp.model, lambda _: em.example(610, None, point)
        try:
            super().__init__(None, point)
        finally:
            vq.mp.get, vq.mp.model = keep, old

    def winding(self, top=2.0):
        return super().winding(top)

    def quartic(self, i, j, eps=.2, n=16, bound=18., s_bound=8., al=1 / 6):
        """(lambda, q_A.q_B).  Fixed points as in e6_cubics_2532.Quartic.channels: eta = 1 if 2 q_A.q_B is an integer."""
        a, b = self.states.S[i], self.states.S[j]
        qa, qb = (np.round(6 * s["q"]).astype(int) for s in (a, b))
        dot = float(a["q"] @ self.states.gi @ b["q"])
        whole = abs(2 * dot - round(2 * dot)) < 1e-6
        out = []
        for z in (1, -1):
            hs, ns = self.exchange(qa - z * qb, 3 if whole else 5 if z > 0 else 1, bound, s_bound)
            out.append(mq.Mixed(z * dot, hs, z, al, ns, z if whole else -z))
        return float(mq.quartic(*out, eps, n)), dot

    @staticmethod
    def _light(sh, w):
        """y_n^2 of the null vector: minus the norm of its part along the negative plane."""
        v = w @ sh.form @ rg.CUSP
        return float(-v @ np.linalg.inv(w @ sh.form @ w.T) @ v)


if __name__ == "__main__":
    for point in ("gauge", "sm"):
        for n in map(int, sys.argv[2:] or ["20"]):
            e = Ex(sys.argv[1], point, n)
            low = min((m2 for z in e.winding().values() for m2, _, _ in z), default=9.)
            print(point, "n", n, "y_n^2", round(e.y2, 5), "m_3/2/M_s", round((2 * e.y2) ** .5, 4), "lightest H of theta^2 h, alpha' m^2", round(low, 3), flush=True)
            for ka, kb in (((5, 0), (3, 1)), ((5, 1), (3, 0))):
                r = e.flat(ka, kb, False)
                if not r:
                    print("  ", ka, kb, "no D-flat direction")
                    continue
                est, i, on = r[0]
                lam = [e.quartic(i, j)[0] for j, _ in on]
                s = e.states
                print("  ", ka, kb, "A", i, i in s.neutral, "B", [(j, round(x, 3), j in s.neutral) for j, x in on], "estimate", round(est, 4), "lambda", np.round(lam, 4),
                      "sum", round(sum(a * x for a, (_, x) in zip(lam, on, strict=True)), 4), flush=True)
