# ruff: noqa: E501
"""From a set of vevs to a full vacuum of content 28: F = D = 0 in all 67 even neutral directions (a2cubed-28-joint).

1. F = D = 0 on the set, for the equations it can solve (a2cubed_28_joint.solve). 2. V = sum |F|^2 + sum D^2 / 2 is minimised in all
67 fields, with every term of W up to degree K (a2cubed_28_susybreak_full.py): fields outside the set take small vevs that cancel
the F terms left. The point counts if V < 1e-24. 3. All numbers of the twelve points, with these vevs.
The coefficients of W in 1 and 2 are the same draw; those of masses and Yukawas are new draws (cubic ones exact).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl POOL.json NUMBER K DRAWS OUT.json NAME
     POOL.json: [cost, set, points, |v|^2] of the search, or - for the named old sets (NUMBER = V24 or S20)
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_28_joint as jt
import a2cubed_28_susybreak_full as fu
import numpy as np

OLD = {"V24": ([1, 4, 6, 8, 10, 12, 13, 15, 16, 17, 18, 24, 27, 28, 29, 31, 32, 33, 35, 44, 45, 52, 55, 57, 59, 60, 62, 63, 65], 6),
       "S20": ([0, 3, 6, 12, 16, 17, 18, 19, 23, 28, 29, 33, 35, 46, 52, 57, 58, 59, 60, 66], 7)}


def numbers(J, v, seeds=(0,), cut=1e-12):
    """Penalties, record and points with the vevs v of all 67 fields, for some draws of the unknown coefficients."""
    a = np.abs(v) > cut
    act, out = J.active(a), []
    w = np.append(np.where(a, v, 0), 1)
    for s in seeds:
        J.draw(np.random.default_rng(s))
        c, r = jt.judge(J.physics(J.tensors(act, w)))
        out.append((c, r))
    return out


def relax(J, m, on, y, top, k, draws, seed=1, tries=5, nfev=3000, masses=5, show=True):
    """m: fu.Full(k). [record of every draw]"""
    t0, rng, rows = time.time(), np.random.default_rng(seed), []
    small = jt.Vacuum(m.e, on, 3)
    small.top = top
    off = np.setdiff1d(np.arange(m.n), on)
    for d in range(draws):
        x, c = m.draw(rng)
        ok = x[:, off].sum(1) <= 1
        v0 = small.near(rng, np.sqrt(y), (x[ok], c[ok]), tries)
        f0 = m.f(v0, k)[0]
        names, num, co, ex = small.equations(x[ok], c[ok])
        t = co * np.prod(v0[on] ** ex, axis=1)
        res = max((float(abs(t[num == j].sum()) / np.abs(t[num == j]).max()) for j in range(len(names))), default=0.0)
        r = rng.normal(size=m.n) + 1j * rng.normal(size=m.n)
        v, V, nf, grad = m.solve(v0 + 1e-7 * r, k, None, nfev)
        a = np.abs(v)
        rec = {"residual on the set": res, "largest F before": float(np.abs(f0).max()), "V": V, "gradient": grad, "|v| of the set": [float(a[on].min()), float(a[on].max())],
               "largest other vev": float(a[off].max()), "rank": int(np.linalg.matrix_rank(m.Q[a > 1e-6], 1e-6)), "v": [[float(z.real), float(z.imag)] for z in v]}
        num = numbers(J, v, range(10 * d, 10 * d + masses))
        rec["draws of masses"] = [{**r1, "points": pts(r1)} for _, r1 in num]
        rows.append(rec)
        if show:
            print(d, f"residual {res:.0e} F before {np.abs(f0).max():.0e} V {V:.0e} grad {grad:.0e} |v| {a[on].min():.4f} {a[on].max():.2f} others {a[off].max():.0e}", round(time.time() - t0), "s", flush=True)
            for r1 in rec["draws of masses"][:2]:
                print("    ", r1["points"], {q: r1[q] for q in ("light", "mu", "six, W3", "need", "p5, p6", "forces", "forces at", "yu", "yd", "ye", "top weight")}, flush=True)
    return rows


def pts(r):
    """Points 3 to 12 as in a2cubed_28_joint.points (1 and 2 need the orders of the set)."""
    return jt.points(None, r | {"n_F": 99, "mu order": 99})[2:]


def main(table, pool, number, k=8, draws=5, out="", name=""):
    J, k = jt.Joint(table), int(k)
    jt.so.invariants = jt.blocks_of_invariants
    if pool == "-":
        on, top = OLD[number]
        y = np.full(len(on), 0.012)
    else:
        q = json.loads(Path(pool).read_text())[int(number)]
        on, y = q[1], np.array(q[3])
        top = jt.gates(J, np.isin(np.arange(J.n), on))[1]["n_F"]
    m = fu.Full(k)
    print("set", on, "F solved on it below", top, "vevs; W to degree", k, flush=True)
    rows = relax(J, m, on, y, min(top, k - 1), k, int(draws))
    if out:
        p = Path(out)
        old = json.loads(p.read_text()) if p.exists() else {}
        old[name or number] = {"set": on, "degree of W": k, "draws": rows}
        p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
