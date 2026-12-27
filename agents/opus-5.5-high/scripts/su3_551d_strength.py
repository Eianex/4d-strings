# ruff: noqa: E501
"""How much stronger the high terms of W must be for W_0 != 0 with small vevs (task 551d-su3, step 3).

A coefficient of degree d times s^(d - 3) is the same as the plain coefficients with vevs u = s v and Fayet-Iliopoulos term s^2 xi: W(v) = s^-3 W1(u), masses m(v) = m1(u) / s.
The solutions of su3_551d_walk.py generic are followed from s = 1 in small steps. s = 1 is the assumption of all other files (coefficients of order one in string units).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl GEN.json OUT.json [SMAX]
"""

import json
import sys
from pathlib import Path

import numpy as np
import su3_551d_walk as sw


def main(path, gen, out, smax=8):
    res = []
    for name, r in json.loads(Path(gen).read_text()).items():
        d, m, p = sw.setup(path, int(name.split("degree ")[1]))
        if not name.startswith(f"class {d['line']},"):
            continue
        xi = np.array(m.xi)
        for i, z in enumerate(r["vacua"]):
            m.draw(np.random.default_rng(int(name.split("seed ")[1].split(",")[0])))
            q, v, s, ds, rows = sw.Log(m, m.k), np.array([complex(*a) for a in z["v"]]), 1.0, 0.05, []
            nxt = 1.0
            while s <= float(smax) and ds > 1e-4:
                m.xi = xi * s**2
                u, c = q.solve(np.log(v), 100)
                if c > 1e-22 or np.abs(np.abs(u) - np.abs(v)).max() > 0.5 * s:
                    s, ds = s - ds / 2, ds / 2
                    continue
                v = u
                if s >= nxt - 1e-9:
                    w = sw.w0(m, v)
                    P = []
                    for t in range(100, 105):
                        p.draw(np.random.default_rng(t))
                        P.append(p.numbers(v)["P"])
                    W, P = w["|W| (string units)"] / s**3, float(np.median(P)) / s ** (7 / 3)
                    rows.append({"s": s, "largest vev": float(np.abs(v).max()) / s, "smallest": float(np.abs(v).min()) / s, "|W_0|": W, "P": P, "V": w["V"], "S": sw.dilaton(W, P)})
                    nxt = s * 1.25
                ds = min(ds * 1.3, 0.1)
                s += ds
            m.xi = xi
            res.append({"vacuum": f"{name}, {i}", "followed to s": s, "steps": rows})
            print(name, i, "to s =", round(s, 2), *(f"\n    s {a['s']:.2f} vevs {a['smallest']:.1e} to {a['largest vev']:.2f} W0 {a['|W_0|']:.1e} P {a['P']:.1e} V {a['V']:.0e} x {a['S']['x']}" for a in rows), flush=True)
    Path(out).write_text(json.dumps(res, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
