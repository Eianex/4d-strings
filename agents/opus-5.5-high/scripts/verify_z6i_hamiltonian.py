"""Second check of the exact engine for the right twist Z6-I with two exchanged E6 blocks.

Same Hamiltonian enumeration as verify_610_hamiltonian (R6051), without the extra (-1)^F shift: left
momenta p in I_a* + a h, right H-momenta, oscillators, and the action of theta on the fixed points
from the Poisson sum of the theta sector. Here the degeneracies are D_2 = 3 and D_3 = 1, 2, ...:
the projector is (D_2 + t)/2 for a = 2 and (D_3 + 2 Re t)/3 for a = 3, t = trace of theta.
Then the Green-Schwarz relation in exact fractions (front_b25.green_schwarz).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [number of models]
"""

import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_next_class as nc
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh

from strings4d import front_a3 as fa
from strings4d.front_b25 import green_schwarz

DATA = Path(__file__).parents[1] / "data/e6_next_class.json"


class Check(vh.Model):
    def __init__(self, orb):
        self.seen = Counter()
        super().__init__(orb, [0] * orb.I.r, 1)

    def sector(self, a, below=False):
        rs = self.right(a, 0, -EPS10 if below else 0.)
        out, self.raw = defaultdict(complex), 0
        if not rs:
            return {}
        p, l2, r2 = self.momenta(a, 0, -2 * self.el[a], -2 * min(x for _, x in rs))
        fixed = {b: np.abs(p @ np.linalg.matrix_power(self.act, b) - p).max(1) < vh.EPS
                 for b in range(1, 4)}
        q = p @ self.g @ self.ib.T
        ph = p @ self.g @ self.h
        gauss = self.gauss(a, p - a * self.h) if a > 1 else None
        for r, er in rs:
            nr = er + r2 / 2
            nl = nr - l2 / 2 - self.el[a]
            good = (nr < -EPS10) if below else (np.abs(nr) < vh.EPS)
            for i in np.flatnonzero(good):
                for num, sg in self.left_osc(a, nl[i]):
                    self.raw += num * round(self.deg[a])
                    th = vh.e(ph[i] - r @ self.v)
                    if a == 0:
                        tr = sum((th * sg) ** b for b in range(6)
                                 if b == 0 or vh.fixed_power(fixed, b)[i]) / 6
                    elif a == 1:
                        tr = round(self.deg[1])
                    else:
                        t = self.k[a] * gauss[i] * th * sg if fixed[1][i] else 0
                        self.seen[a, complex(np.round(t, 6))] += num
                        tr = (self.deg[a] + (t if a == 2 else 2 * np.real(t))) / a
                    out[tuple(np.round(q[i] * 18).astype(int)),
                        tuple(np.round(r * 6).astype(int))] += num * tr
        res = {}
        for k, c in out.items():
            n = round(c.real)
            assert abs(c - n) < 1e-5 and n >= 0, (a, k, c)
            if n:
                res[k] = n
        return res


EPS10 = 1e-5


def stored(st, sign):
    out = Counter()
    for (x, r, _), m in st.items():
        out[tuple(int(18 * y) for y in x), tuple(int(6 * sign * y) for y in r)] += m
    return out


def check(orb, name):
    t0 = time.time()
    spec = fa.spectrum(orb)
    t1 = time.time()
    c = Check(orb)
    row = {"model": name, "degeneracies": {a: round(x, 6) for a, x in c.deg.items()}}
    for sign in (1, -1):
        row[f"differences, r sign {sign:+d}"] = [
            sum(abs(a - b) for a, b in ((ref.get(k, 0), mine.get(k, 0)) for k in {*ref, *mine}))
            for ref, mine in ((stored(spec[a], sign), c.sector(a)) for a in range(4))]
    row["states"] = [sum(spec[a].values()) for a in range(4)]
    row["tachyon candidates"] = [sum(c.sector(a, True).values()) for a in range(4)]
    row["traces of theta"] = {str(k): v for k, v in c.seen.items()}
    row["N"] = str(fa.supersymmetries(orb, spec))
    row["Green-Schwarz"] = [str(x) for x in green_schwarz(orb, spec)]
    print(json.dumps(row), round(t1 - t0), round(time.time() - t1), "s", flush=True)
    return spec


def main(count):
    d = json.loads(DATA.read_text())
    todo = [r for r in d["direct"] if r["twist"] == "Z6-I" and r["U(1) anomaly"]][:count]
    todo += [r for r in d["order-2 quotients"] if r["group"].endswith("A3_1")][:count]
    for r in todo:
        m = nc.model(r["case"])
        h = [sp.Rational(x, 18) for x in r["18 h"]]
        if "18 delta" in r:
            m = nc.Quotient(m, np.array([Fr(x, 18) for x in r["18 delta"]], float))
        check(nc.orbifold(m, h), (r["case"], r["group"]))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
