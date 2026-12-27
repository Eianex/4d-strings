# ruff: noqa: E501
r"""Along the zeros of hidden_su3_zero.py towards the three forces, m_S = m_3/2 of the hidden SU(3) at every step (task hidden-su3, question 3).

Damped Gauss-Newton in the tangent space of F = D = 0 (exact gradients), Newton back to the zeros after every step; largest vev below ROOF, least above 1e-5.  The point is CHOSEN by this; the miss is what the forces cannot give.
Run: M13_SIZES=KEY python FILE LABELS.pkl ZEROS.json OUT.json STEPS ROOF VEVS_IN_MASSES VEVS_IN_COUPLINGS
"""

import json
import sys
import time

import numpy as np
from hidden_su3_zero import Hidden
from m16_fit import Fit
from m16_point import B


def walk(h, y, steps, roof):
    f, n = h.f, h.n

    def ev(y):
        r, j = h.physics(y)
        over = np.maximum(y[:n] - np.log(roof), 0)
        return np.r_[r * h.force, over], np.vstack([j * h.force, np.c_[np.diag((over > 0).astype(float)), np.zeros((n, n + 1))]])

    k, why, lams = 0, "steps", (1e-3, 1e-2, 1e-1, 1.0, 10.0)
    for k in range(steps):  # noqa: B007
        r, j = ev(y)
        _, s, w = np.linalg.svd(f.p.every(y[:-1])[1])
        t = w[int((s > 1e-8 * s[0]).sum()) :].T
        a, best = np.c_[j[:, :-1] @ t, j[:, -1]], None
        for lam in lams:
            q = np.linalg.solve(a.T @ a + lam * np.eye(a.shape[1]), -a.T @ r)
            d = np.r_[t @ q[:-1], q[-1]]
            for size in (0.4, 0.1, 0.02):
                e = d * min(1.0, size / np.abs(d).max())
                u = f.p.newton(y[:-1] + e[:-1])
                if u is None or u[:n].min() < np.log(1e-5) or not 1.5 < y[-1] + e[-1] < 15.9:
                    continue
                z = np.r_[u, y[-1] + e[-1]]
                c = float(np.linalg.norm(ev(z)[0]))
                if best is None or c < best[0]:
                    best = c, z
                break
        if best is None or best[0] > np.linalg.norm(r) - 1e-5:
            why = "no better step"
            break
        y = best[1]
    return y, k, why


def main(labels, zeros, out, steps, roof, nm, ny):
    t0, q = time.time(), json.load(open(zeros))
    f = Fit(labels, q, int(nm), int(ny), float(roof), 1e12)
    f.a_q = B["Q"]
    h = Hidden(f, float(roof), q["c"])
    h.B, h.only, n = B, True, f.n
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    res = {k: v for k, v in q.items() if k != "points"} | {"points": []}
    for o in q["points"]:
        if "y" not in o:
            continue
        for a, b in zip(arrays, base, strict=True):
            a.i, a.c, a.e = b
        y = np.array(o["y"])
        f.a.late(y[:n] + 1j * y[n:])
        y, k, why = walk(h, np.r_[y, o["x"]], int(steps), float(roof))
        z = y[:n] + 1j * y[n:-1]
        e, x, m, p, err = h.best(z)
        _, life = h.soft(z, x)
        g = {"start": o["start"], "steps": k, "stopped by": why, "y": y[:-1].tolist(), "F and D": float(np.abs(f.p.every(y[:-1])[0]).max()), "error of 1/alpha": e, "errors 3 2 Y": err, "x": x, "m_S": m, "P": p, "hidden triplet masses": h.triplets(z).tolist(), "log10 life / limit": [round(float(v), 2) for v in life],
             "forces with m_S free (chosen)": {f"{v:.0e}": round(f.a.forces(f.a.values(z), v)[0], 2) for v in (3e3, 1e5, 1e7, 1e9)}, "report": f.a.report(z, (3e3, 1e6, m))}
        r = g["report"]
        print(o["start"], f"from {o['error of 1/alpha']:.2f} to {e:.2f} in {k} ({why}) x {x:.2f} m_S {m:.1e} P {p:.1e} F, D {g['F and D']:.0e} life {g['log10 life / limit']} vev {r['largest vev']:.2f}", json.dumps(r["masses"]), json.dumps(r["yukawas"]), g["forces with m_S free (chosen)"], f"{time.time() - t0:.0f} s", flush=True)
        res["points"].append(g)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
