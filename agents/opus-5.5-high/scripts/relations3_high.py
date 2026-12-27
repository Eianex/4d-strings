# ruff: noqa: E501
r"""The zero of data/relations3_zero.json at higher degree: solved again from the old point with noise when the continuation is lost, degree by degree (task relations-3).

Run: M13_SIZES=KEY python FILE LABELS.pkl ZEROS.json DRAW FIRST LAST ROOF TRIES OUT.json      [ALIGN] [FACTOR]
ZEROS: output of m13_zero.py; ALIGN such as 15.1=15.0+35.1-35.0: hidden doublets made parallel in the start;
FACTOR such as '55.3:15.0 35.1=15.1 35.0': the equation of that field is a square of the bracket at this degree, and the bracket is solved in its place (the full equation is checked afterwards)
"""

import json
import sys
import time
from fractions import Fraction

import controlled_sets_zero as cz
import m13_zero
import mpmath as mp
import numpy as np


def bracket(p, on, factor):
    """The equation of one field replaced by  a b - c d = 0."""
    f, w = factor.split(":")
    i = [p.t.c.name[j] for j in p.rows].index(f)
    ix = np.flatnonzero(p.r == i)
    for n, k in enumerate(ix):
        p.e[k] = 0
        p.c[k] = [(0j, Fraction(0))]
        if n < 2:
            for v in w.split("=")[n].split():
                p.e[k][on.index(v)] = 1
            p.c[k] = [((1 - 2 * n) + 0j, Fraction(1))]
        p.val[k] = 1 - 2 * n if n < 2 else 0
    p.sum_ = None
    return p


def main(labels, zeros, draw, first, last, roof, tries, out, align="", factor=""):
    z = json.load(open(zeros))
    d, t0 = z["draws"][int(draw)], time.time()
    at = [t for t in d.get("then", []) if "vevs" in t][-1]
    y, res, rng = np.array(at["vevs"]).T.ravel(), {"key": z["key"], "on": z["on"], "seed": 1 + int(draw), "steps": []}, np.random.default_rng(5)
    for k in range(int(first), int(last) + 1):
        p = m13_zero.Zero(labels, z["on"], k, 1 + int(draw), use=False)
        whole = p
        if factor and k == int(first):
            p = bracket(m13_zero.Zero(labels, z["on"], k, 1 + int(draw), use=False), z["on"], factor)
        n, cost = p.t.n, []
        alone = int((np.bincount(p.r, minlength=p.ne) == 1).sum())
        print("degree", k, "equations", p.ne, "terms", len(p.k), "equations with one term", alone, f"{time.time() - t0:.0f} s", flush=True)
        for s in range(int(tries)):
            size = 0.1 * (s % 8)
            g = np.r_[np.clip(y[:n] + size * rng.normal(size=n), -7, np.log(float(roof)) - 0.01), np.angle(np.exp(1j * (y[n:] + size * rng.normal(size=n))))]
            if align and k == int(first):
                a, (b, c1, c2) = align.split("=")[0], align.split("=")[1].replace("-", "+").split("+")
                a, b, c1, c2 = (z["on"].index(v) for v in (a, b, c1, c2))
                for q in (0, n):
                    g[q + a] = g[q + b] + g[q + c1] - g[q + c2]
                g[a] = min(g[a], np.log(float(roof)) - 0.01)
            ok, c, u = cz.start(p, float(roof), 0, 500, g)
            cost.append(float(f"{c:.1e}"))
            f, a = p.every(u)[0], p.ne
            r = np.hypot(f[:a], f[a : 2 * a])
            print("   try", s, f"{c:.1e}", {p.t.c.name[p.rows[i]]: float(f"{r[i]:.1e}") for i in np.argsort(-r)[:3]}, f"D {np.abs(p.d(u)[0]).max():.1e}", {z["on"][i]: float(f"{np.exp(u[i]):.1e}") for i in np.argsort(u[:n])[:5]}, f"vevs {np.exp(u[:n].min()):.1e} {np.exp(u[:n].max()):.2f}", f"{time.time() - t0:.0f} s", flush=True)
            if ok:
                break
        res["steps"].append({"degree": k, "equations": p.ne, "terms": len(p.k), "equations with one term": alone, "costs": cost})
        if ok:
            V, y = p.sharp(p.small(u, 40))
            res["steps"][-1] |= {"V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "median": float(np.median(np.exp(y[:n]))), "plain sum of |F|^2 and |D|^2, every equation": float(np.sum(np.abs(np.bincount(whole.r, (w := np.exp(whole.e @ (y[:n] + 1j * y[n:])) * whole.val).real, whole.ne) + 1j * np.bincount(whole.r, w.imag, whole.ne)) ** 2) + np.sum(np.abs(whole.d(y)[0]) ** 2)), "series": cz.series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}
            print("   ZERO", {a: b for a, b in res["steps"][-1].items() if a != "vevs"}, flush=True)
        json.dump(res, open(out, "w"))
        if not ok:
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
