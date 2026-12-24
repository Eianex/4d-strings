"""Second check of the spectrum of a Z6-I model without supersymmetry (e6_z6i_su4.py build ROW):
Hamiltonian enumeration as in verify_610_hamiltonian (R6051), with the fixed-point degeneracies of
the right twist Z6-I (verify_z6i_hamiltonian). Eight sectors theta^a h^al, a = 0..3, massless states
and level-matched tachyons, for both signs of the discrete torsion.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW
"""

import itertools
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import verify_610_hamiltonian as vh

EPS = vh.EPS


class Model(vh.Model):
    def states(self, a, al, below=False):
        rs = self.right(a, al, -EPS * 10 if below else 0.)
        out = defaultdict(complex)
        if not rs:
            return {}
        p, l2, r2 = self.momenta(a, al, -2 * self.el[a], -2 * min(x for _, x in rs))
        fixed = {b: np.abs(p @ np.linalg.matrix_power(self.act, b) - p).max(1) < EPS
                 for b in range(1, 4)}
        q = p @ self.g @ self.ib.T
        ph_h = p @ self.g @ self.delta - al * (self.ip(self.delta, self.delta) - 1) / 2
        ph_t = (p - al * self.delta) @ self.g @ self.h
        gauss = self.gauss(a, p - a * self.h - al * self.delta) if a in (2, 3) else None
        # right oscillators of the sector theta (planes 1 and 2 at 1/6, plane 3 at 1/3); the other
        # sectors have none below or at the massless level: r^2/2 + E_R >= 0 for O and C, or no
        # oscillator is needed for V and S
        osc = ((0, 1), (1 / 6, 2), (1 / 3, 4)) if a == 1 else ((0, 1),)
        for (r, e0), (lev, many) in itertools.product(rs, osc):
            er = e0 + lev
            if er > EPS:
                continue
            nr = er + r2 / 2
            nl = nr - l2 / 2 - self.el[a]
            good = (nr < -10 * EPS) if below else (np.abs(nr) < EPS)
            for i in np.flatnonzero(good):
                for n, sg in self.left_osc(a, nl[i]):
                    hv = self.s**a * vh.e(ph_h[i] - r @ vh.W)
                    assert abs(abs(hv.real) - 1) < 1e-5
                    if hv.real < 0:
                        continue
                    th = self.s**al * vh.e(ph_t[i] - r @ self.v)
                    if a == 0:
                        tr = sum((th * sg)**b for b in range(6)
                                 if b == 0 or vh.fixed_power(fixed, b)[i]) / 6
                    elif a == 1:
                        tr = round(self.deg[1]) * many
                    else:
                        t = self.k[a] * gauss[i] * th * sg if fixed[1][i] else 0
                        tr = (self.deg[a] + (t if a == 2 else 2 * np.real(t))) / a
                    out[tuple(np.round(q[i] * 36).astype(int)),
                        tuple(np.round(r * 6).astype(int))] += n * tr
        res = {}
        for k, c in out.items():
            n = round(c.real)
            assert abs(c - n) < 1e-5 and n >= 0, (a, al, k, c)
            if n:
                res[k] = n
        return res


def main(row):
    d = pickle.loads(Path(f"/tmp/z6i-su4/spec{row}.pkl").read_bytes())
    for s in (1, -1):
        mod = Model(d["orb"], d["d"], s)
        print("torsion", s, "degeneracies", {a: round(x, 4) for a, x in mod.deg.items()})
        for a, al in itertools.product(range(4), (0, 1)):
            mine, tach = mod.states(a, al), mod.states(a, al, True)
            diff = []
            for sign in (1, -1):
                ref = Counter()
                for (x, _, r), m in d["states"][a, al].items():
                    ref[tuple(int(36 * Fr(y)) for y in x), tuple(int(6 * sign * y) for y in r)
                        ] += m
                diff.append(sum(abs(ref[k] - mine.get(k, 0)) for k in {*ref, *mine}))
            print("  sector", a, al, "states", sum(mine.values()), "tachyons", sum(tach.values()),
                  "differences with the engine, r and -r", diff, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]))
