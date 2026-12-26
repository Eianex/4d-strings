# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): the best point of a support where F vanishes identically (every W monomial of the table has two or more fields off).
On such a support F = 0 for ANY coefficients of W to degree 10, so the whole D-flat set is allowed: no W is drawn and nothing is solved. The walk moves |v|^2 inside the
polytope Q^T |v|^2 = xi (steps projected in the relative metric) and the phases, and keeps a step if the cost of 551d-chosen (chosen_551d_descent.cost: the thirteen
checks at consistent order, degree 10: masses to 8 vevs, Yukawas to 7; octet and W3 chosen in the forces) goes down, with a slowly falling temperature.
walk X.pkl SUPPORTS.json INDEX POINTS.jsonl SECONDS [SEED]     writes a line that real_551d_mp.py cert reads
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE walk ...
"""

import json
import os
import sys
import time

import chosen_551d_descent as cd
import numpy as np
import real_551d as rl
import rsym_551d as rs
from scipy.optimize import least_squares

FLOOR = float(os.environ.get("FLOOR", "1e-5"))                             # least |v|^2 kept on every field of the support


def walk(path, supports, index, out, seconds, seed=1):
    seconds, seed = float(seconds), int(seed)
    lb = rs.Labels(path)
    dt = rs.Dterms(lb)
    f = json.load(open(supports))["found"][int(index)]
    on = lb.mask(f["on"])
    x = lb.x
    assert (x[:, ~on].sum(1) >= 2).all(), "F is not identically zero on this support"
    d, m, p = rl.build(path, "Z0", "A0", 10, show=False)
    cd.K = 10
    ids = np.flatnonzero(on)
    q = np.asarray(d["Q"])[ids]
    ok, _, s = dt.cone(on, 0.2)
    assert ok
    rng = np.random.default_rng(seed)
    s = s[ids] * dt.kappa
    ph = 2 * np.pi * rng.random(len(ids))

    def vec(s, ph):
        v = np.zeros(lb.n, complex)
        v[ids] = np.sqrt(s) * np.exp(1j * ph)
        return v

    # the hidden root: sum_ab conj(v_a) O_ab v_b = 0 (its D terms), besides D = 0 for the U(1) directions
    ops = [np.asarray(o[0])[np.ix_(ids, ids)] for o in d["ops"]]
    xi = np.asarray(d["xi"])

    def flat(s, ph):
        """The nearest point (relative steps of |v|^2, phases) with every D term zero, by Gauss-Newton; None if it does not converge or a field falls under FLOOR."""
        n = len(ids)
        for _ in range(12):
            z = np.sqrt(s) * np.exp(1j * ph)
            g, J = [q.T @ s - xi], [np.c_[(q * s[:, None]).T, np.zeros((q.shape[1], n))]]
            for o in ops:
                w = np.conj(z) @ o @ z
                da, db = np.conj(z) * (o @ z), (np.conj(z) @ o) * z          # derivative by the exponents of conj(z_i) and z_i
                g.append([w.real, w.imag])
                dl, dp = (da + db) / 2, 1j * (db - da)
                J.append(np.r_[[np.r_[dl.real, dp.real]], [np.r_[dl.imag, dp.imag]]])
            g, J = np.concatenate(g), np.vstack(J)
            if np.abs(g).max() < 1e-15:
                return s, ph
            r = -np.linalg.lstsq(J, g, rcond=1e-12)[0]
            if not np.isfinite(r).all() or np.abs(r).max() > 5:
                return None
            s, ph = s * np.exp(r[:n]), ph + r[n:]
            if s.min() < FLOOR or s.max() > 0.3:
                return None
        return (s, ph) if np.abs(g).max() < 1e-13 else None

    def start():
        """A first point by bounded least squares from a point of the linear program with random phases."""
        n = len(ids)

        def g(u):
            z = np.exp(u[:n] / 2 + 1j * u[n:])
            w = [np.conj(z) @ o @ z for o in ops]
            return 100 * np.concatenate([q.T @ np.exp(u[:n]) - xi, np.real(w), np.imag(w)])

        lo, hi = np.r_[np.full(n, np.log(FLOOR)), np.full(n, -20.0)], np.r_[np.full(n, np.log(0.3)), np.full(n, 20.0)]
        for _ in range(40):
            u = np.r_[np.log(np.maximum(s, 2 * FLOOR)) + 0.4 * rng.normal(size=n), 2 * np.pi * rng.random(n)]
            r = least_squares(g, np.clip(u, lo + 1e-3, hi - 1e-3), bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
            z = flat(np.exp(r.x[:n]), r.x[n:])
            if z is not None:
                return z
        return None

    st0 = start()
    assert st0 is not None, "no point with every D term zero found on this support"
    s, ph = st0
    seeds = cd.SEEDS[:5]
    c = cd.cost(d, p, vec(s, ph), seeds)
    t0, n, best = time.time(), 0, (c[0], s.copy(), ph.copy(), c)
    cur, last = c[0], t0
    print("start cost", round(c[0], 2), c[1], json.dumps(cd.brief(c[2])), flush=True)
    while time.time() - t0 < seconds:
        frac = (time.time() - t0) / seconds
        size = np.exp(rng.uniform(np.log(0.02), np.log(3.0)))
        g = rng.normal(size=len(ids))
        if rng.random() < 0.6:                                           # move few fields, the others follow to keep D = 0
            g *= rng.random(len(ids)) < 0.2
        A = (q * s[:, None]).T                                           # Q^T (s (1 + r)) = xi: r in the null space of A
        r = g - A.T @ np.linalg.lstsq(A @ A.T + 1e-300, A @ g, rcond=None)[0]
        nr = np.abs(r).max()
        n += 1
        if nr < 1e-12:
            continue
        r *= min(size, 0.98) / nr if rng.random() < 0.5 else min(size / nr, 0.98 / max(-r.min(), 1e-12))
        s2 = s * (1 + r)
        s2 = s2 - s * (A.T @ np.linalg.lstsq(A @ A.T, q.T @ s2 - q.T @ s, rcond=None)[0])
        if s2.min() < FLOOR or s2.max() > 0.3:
            continue
        ph2 = ph + rng.normal(size=len(ids)) * 0.3 * (rng.random(len(ids)) < 0.2)
        st0 = flat(s2, ph2)
        if st0 is None:
            continue
        s2, ph2 = st0
        c2 = cd.cost(d, p, vec(s2, ph2), seeds)
        if np.isfinite(c2[0]) and (c2[0] < cur or rng.random() < np.exp((cur - c2[0]) / max(0.8 * (1 - frac), 1e-3))):
            s, ph, cur = s2, ph2, c2[0]
            if cur < best[0]:
                best = (cur, s.copy(), ph.copy(), c2)
        if time.time() - last > 60:
            last = time.time()
            print(f"{last - t0:.0f} s steps {n} cost now {cur:.2f} best {best[0]:.2f} {best[3][1]}", flush=True)
    v = vec(best[1], best[2])
    c = cd.cost(d, p, v)
    b = cd.brief(c[2])
    print("end cost", round(c[0], 2), c[1], json.dumps(b), "D misfit", float(np.abs(q.T @ best[1] - np.asarray(d["xi"])).max()), flush=True)
    rec = {"tag": f"support {f['name']}, walk seed {seed}", "degree": 10, "variant": "Z0", "wdraw": "A0", "solved": True, "start": "F identically zero to degree 10 on the support; walk on the D-flat set", "cost": c[0], "parts": c[1], "brief": b, "steps": n, "real flat directions": int(2 * len(ids) - 2 * np.linalg.matrix_rank(q)),
           "v": [[z.real, z.imag] for z in v.tolist()]}
    with open(out, "a") as h:
        h.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    {"walk": walk}[a[0]](*a[1:])
