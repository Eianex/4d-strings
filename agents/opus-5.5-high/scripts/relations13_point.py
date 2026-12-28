# ruff: noqa: E501, E741
r"""a 17, declared tests A1 and A2: the rank of (y_t/g, ln m_c/m_t, |V_cb|) on the set of vacua with one Higgs pair, and a vacuum with asked values  (task relations-13)

Start: relations13_a17_points.json, "start" (a vacuum found once from a support of the mixed-integer programme; every later point follows from it by exact steps).
Run: python relations13_point.py rank | aim | check | signs     (signs, not declared: rank with random signs of the mass terms, seeds 0 to 3)
"""
import json
import pathlib
import sys

import numpy as np
from relations13_a17 import MASS
from relations13_rank import observables, vector
from relations13_vacuum import CO, unpack
from relations13_walk import correct, exact, join, null, slope, split, walk

FILE = pathlib.Path(__file__).parents[1] / "data" / "relations13_a17_points.json"


def load(k):
    z = json.loads(FILE.read_text())[k]
    return join(np.array(z["v"][0]) + 1j * np.array(z["v"][1]), np.array(z["h"][0]) + 1j * np.array(z["h"][1]))


def save(k, r, **more):
    d = json.loads(FILE.read_text()) if FILE.exists() else {}
    v, h = split(r)
    d[k] = {"v": [v.real.tolist(), v.imag.tolist()], "h": [h.real.tolist(), h.imag.tolist()], **more}
    FILE.write_text(json.dumps(d) + "\n")


def rank(r, step=1e-5):
    """Central differences along every direction of the exact set, each end corrected back to it."""
    T, s, _ = null(slope(r))
    out, worst = [], 0
    for t in T:
        a, ea = correct(r + step * t)
        b, eb = correct(r - step * t)
        worst = max(worst, ea, eb)
        out.append((vector(observables(split(a)[0])) - vector(observables(split(b)[0]))) / (2 * step))
    s = s[s > 1e-9 * s[0]]
    return np.array(out), {"directions": len(T), "worst residual": worst, "least non-zero singular value over largest": float(s[-1] / s[0])}


def low(r):
    return np.log(np.array(observables(split(r)[0])["lightest heavy u, d, H"]))


def aim(r, goal, floor=-9.21, steps=80, size=.05, say=print):
    """Gauss-Newton inside the exact set; a heavy mass that would fall below the floor is pushed up."""
    f = lambda r: np.r_[(vector(observables(split(r)[0])) - goal) * [1, .3, 2], .2 * np.minimum(low(r) - floor, 0)]  # noqa: E731
    c = f(r)
    for k in range(steps):
        T, _, _ = null(slope(r))
        J = np.array([(f(r + 1e-6 * t) - f(r - 1e-6 * t)) / 2e-6 for t in T]).T
        d = T.T @ np.linalg.lstsq(J, -c, rcond=1e-6)[0]
        while size > 1e-6:
            n, e = correct(r + d * min(1, size / np.linalg.norm(d)), steps=15)
            q = f(n) if e < 1e-11 else np.full(6, np.inf)
            if q @ q < c @ c:
                r, c, size = n, q, min(size * 1.6, .2)
                break
            size /= 3
        else:
            break
        if k % 5 == 0 or c @ c < 1e-14:
            o = observables(split(r)[0])
            say(k, f"{c @ c:.2e}", f"{size:.1e}", len(T), [round(o[z], 5) for z in ("y_t/g", "c/t", "V_cb")], np.exp(low(r)).round(6).tolist(), flush=True)
        if c @ c < 1e-14:
            break
    return r


if __name__ == "__main__":
    np.set_printoptions(precision=6, suppress=True, linewidth=150)
    if sys.argv[1] == "rank":
        for k in sys.argv[2:] or ["start"]:
            m, info = rank(load(k))
            s = np.linalg.svd(m)[1]
            print(k, info, "singular values", s, "ratio", s[-1] / s[0], flush=True)
    if sys.argv[1] == "aim":
        r = load("start")
        way = [(.95, .5, .3), (.95, .2, .044), (.8, .05, .044), *[(.8, .05 * .06**(i / 4), .044) for i in range(1, 5)], (.785, .003, .044), (.77, .003, .044)]
        for y, c, V in way:                                              # steps on the way: exact vacua too, no other use
            r = aim(r, np.array([y, np.log(c), V]), steps=20, say=lambda *a, **k: None)
            o = observables(split(r)[0])
            print("asked", [y, round(c, 5), V], "got", [round(float(o[z]), 7) for z in ("y_t/g", "c/t", "V_cb")], "residual", np.abs(exact(r)).max(), "least heavy masses", np.exp(low(r)).round(6).tolist(), flush=True)
        save("asked", r)
    if sys.argv[1] == "check":
        for k in ("start", "asked"):
            r = load(k)
            print(k, "residual", np.abs(exact(r)).max())
            for a, b in observables(split(r)[0]).items():
                print("  ", a, np.round(b, 6).tolist())
    if sys.argv[1] == "signs":
        base = dict(CO)
        for seed in range(4):
            for t, x in zip(MASS, np.random.default_rng(seed).choice([1, -1], len(MASS)), strict=True):
                CO[t] = base[t] * x
            r = correct(load("start"), steps=60)[0]
            r = walk(r, lambda r: max(0, np.log(.12 / np.linalg.norm(unpack(split(r)[0])["E1"]))), 20)[0]
            s = np.linalg.svd(rank(r)[0])[1]
            print(seed, "residual", np.abs(exact(r)).max(), "singular values", s, "ratio", s[-1] / s[0], flush=True)
