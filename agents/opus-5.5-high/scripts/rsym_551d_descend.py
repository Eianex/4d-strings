# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): the best point of a support where F vanishes identically (every W monomial of the table has two or more fields off).
On such a support F = 0 for ANY coefficients of W to degree 10, so the whole D-flat set is allowed: no W is drawn and nothing is solved. The walk moves |v|^2 inside the
polytope Q^T |v|^2 = xi (steps projected in the relative metric) and the phases, and keeps a step if the cost of 551d-chosen (chosen_551d_descent.cost: the thirteen
checks at consistent order, degree 10: masses to 8 vevs, Yukawas to 7; octet and W3 chosen in the forces) goes down, with a slowly falling temperature.
walk X.pkl SUPPORTS.json INDEX POINTS.jsonl SECONDS [SEED]     writes a line that real_551d_mp.py cert reads
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE walk ...
"""

import json
import sys
import time

import chosen_551d_descent as cd
import numpy as np
import real_551d as rl
import rsym_551d as rs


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
        if s2.min() < 1e-14 or s2.max() > 0.3:
            continue
        ph2 = ph + rng.normal(size=len(ids)) * 0.3 * (rng.random(len(ids)) < 0.2)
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
