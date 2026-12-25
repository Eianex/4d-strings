# ruff: noqa: E501
"""Orders of magnitude of vevs for which W_0 != 0 is possible with small vevs (task 551d-su3, step 3).

At F = 0 every field must have at least two terms of W of comparable size among those that contain it (a single dominant term cannot cancel). With L_i = -log |v_i| this is linear in L
apart from the choice of the two terms: an integer programme. D = 0 is asked with |v|^2 split in large (y between Y0 and VMAX^2) and small (below Y0) fields; the small ones enter
the D equations between 0 and Y0. A field may leave the game (L = LMAX) only if every term that contains it is below the floor E = -FLOOR (then its F is zero to that size, not exactly).
At least one term that breaks the common weight of the terms of the lowest degrees is asked among the balanced ones. Each solution is a start for su3_551d_walk.Log, which solves the exact equations.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl OUT.json DEGREE SECONDS TRIES VMAX [DRAWS]
"""

import json
import sys
import time
from math import log, pi
from pathlib import Path

import numpy as np
import su3_551d_walk as sw
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Balance:
    def __init__(self, m, k, vmax, lmax=16.0, y0=1e-3, window=log(4)):
        n = np.asarray(m.x)
        self.m, self.n, self.k = m, n[n.sum(1) <= k], k
        h, t = m.n, len(self.n)
        self.h, self.t = h, t
        inc = [(a, i) for a, r in enumerate(self.n) for i in np.flatnonzero(r)]
        self.inc = inc
        # variables: L (h), M_i (h, log of the largest term of field i), b (incidences), g (h, large), y (h)
        o = {"L": 0, "M": h, "b": 2 * h, "g": 2 * h + len(inc), "y": 3 * h + len(inc)}
        nv = 4 * h + len(inc)
        self.o, self.nv = o, nv
        r, c, v, lo, hi, q = [], [], [], [], [], 0

        def add(e, a, b):
            nonlocal q
            for j, x in e:
                r.append(q)
                c.append(j)
                v.append(x)
            lo.append(a)
            hi.append(b)
            q += 1
        big = 200.0
        for j, (a, i) in enumerate(inc):
            size = [(o["L"] + z, -float(self.n[a, z])) for z in np.flatnonzero(self.n[a])]
            ln = log(self.n[a, i])
            add([*size, (o["M"] + i, -1.0)], -np.inf, -ln)               # term below the maximum of the field
            add([*size, (o["M"] + i, -1.0), (o["b"] + j, -big)], -window - ln - big, np.inf)   # active: within the window of it
        for i in range(h):
            e = [(o["b"] + j, 1.0) for j, (_, z) in enumerate(inc) if z == i]
            add(e, 2, np.inf)
            add([(o["L"] + i, 1.0), (o["g"] + i, lmax)], -0.5 * log(y0) - 1e-9, np.inf)      # not large: |v|^2 <= y0
            add([(o["L"] + i, 1.0), (o["g"] + i, lmax)], -np.inf, lmax - 0.5 * log(y0) - 0.0)     # large: |v|^2 >= y0
            add([(o["y"] + i, 1.0), (o["g"] + i, -(vmax**2 - y0))], -np.inf, y0)
            # large: y within the chord and the tangents of exp(-2 L)
            l0, l1 = -log(vmax), -0.5 * log(y0)
            s = (y0 - vmax**2) / (l1 - l0)
            add([(o["y"] + i, 1.0), (o["L"] + i, -s), (o["g"] + i, 10.0)], -np.inf, vmax**2 - s * l0 + 10.0)
            for l in (l0, l0 + 0.4, l0 + 0.9):  # noqa: E741
                f = np.exp(-2 * l)
                add([(o["y"] + i, 1.0), (o["L"] + i, 2 * f), (o["g"] + i, -10.0)], f + 2 * f * l - 10.0, np.inf)
        for a in range(m.Q.shape[1]):
            add([(o["y"] + i, float(m.Q[i, a])) for i in range(h)], float(m.xi[a]), float(m.xi[a]))
        self.con = LinearConstraint(coo_matrix((v, (r, c)), shape=(q, nv)).tocsc(), lo, hi)
        self.integ = np.zeros(nv)
        self.integ[o["b"]: o["b"] + len(inc)] = 1
        self.integ[o["g"]: o["g"] + h] = 1
        self.bounds = Bounds(np.r_[np.full(h, -log(vmax)), np.full(h, -big), np.zeros(len(inc) + 2 * h)], np.r_[np.full(h, lmax), np.full(h, 0.0), np.ones(len(inc) + h), np.full(h, vmax**2)])

    def solve(self, rng, seconds):
        w = np.zeros(self.nv)
        w[: self.h] = rng.random(self.h) * 0.1
        s = milp(w, constraints=self.con, integrality=self.integ, bounds=self.bounds, options={"time_limit": seconds, "mip_rel_gap": 0.9})
        return s.message, None if s.x is None else s.x


def main(path, out, k, seconds, tries, vmax, draws=3):
    d, m, p = sw.setup(path, int(k))
    m.draw(np.random.default_rng(1))
    b, rec = Balance(m, int(k), float(vmax)), []
    print("class", d["line"], "degree", k, "terms", b.t, "fields", b.h, "largest vev allowed", vmax, flush=True)
    for s in range(int(tries)):
        rng, t0 = np.random.default_rng(s), time.time()
        msg, x = b.solve(rng, float(seconds))
        row = {"class": d["line"], "degree": int(k), "largest vev allowed": float(vmax), "try": s, "result": msg.split("(")[0].strip(), "seconds": round(time.time() - t0)}
        if x is not None:
            row["log10 |v|"] = [round(-z / log(10), 2) for z in x[: b.h]]
            size = -b.n @ x[: b.h] / log(10)
            row["log10 of the largest terms"] = {int(j): round(float(size[b.n.sum(1) == j].max()), 1) for j in np.unique(b.n.sum(1))}
            row["solved"] = []
            for seed in range(1, int(draws) + 1):
                m.draw(np.random.default_rng(seed))
                q, best = sw.Log(m, m.k), None
                for _ in range(6):
                    z, c = q.solve(-x[: b.h] + 2j * pi * rng.random(b.h))
                    if best is None or c < best[1]:
                        best = z, c
                v = best[0]
                e = {"seed": seed, "residual": best[1], "largest vev": float(np.abs(v).max())}
                if best[1] < 1e-22:
                    e |= sw.look(p, m, v) | {"v": [[float(a.real), float(a.imag)] for a in v]}
                    print("     ", sw.line(e), flush=True)
                row["solved"].append(e)
        rec.append(row)
        print("  ", {a: z for a, z in row.items() if a not in ("solved", "log10 |v|")}, [(z["residual"], round(z["largest vev"], 2)) for z in row.get("solved", [])], flush=True)
    f = Path(out)
    old = json.loads(f.read_text()) if f.exists() else []
    f.write_text(json.dumps(old + rec, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
