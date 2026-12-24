"""Steepest free neutral direction with one H-momentum r for the 198 Z6-I spectra, with masses from
the count of massless states (task z6i-stability).

A = S + 2 q^2 - 1.36 is the exact limit tau_2 -> infinity of the torus two-point function (S of
e6_z6i_massless.Count, q the charge of the scalar). Estimate: smooth mass = FIT[a][0] A + FIT[a][1],
one straight line for theta^0, theta^1, theta^2, theta^3, fitted to the computed masses (rms RMS).
If all the fields of a D-flat direction have one r, the D-term part of the masses adds up to zero.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT [ROW ...]
"""

import json
import sys
import time
from pathlib import Path

import e6_z6i_free as fr
import e6_z6i_massless as ml
import e6_z6i_rank as rk
import e6_z6i_su4 as su
import numpy as np

FIT = [(.823, 4.057), (1.236, 2.208), (1.581, -3.236), (1.574, 2.309)]
RMS = [5.3, 3.3, 7.3, 2.9]


def study(row):
    c = ml.Count(row)
    m, full = c.m, c.s
    roots = rk.roots_of(m)
    s = fr.chiral(m)
    mult = fr.multiplets(s["q"], roots)
    memo, out, known = {}, [], set()

    def value(i):
        """(A, estimate), mean over the states with this charge, sector and r."""
        key = tuple(np.round(np.r_[s["q"][i], s["r"][i], s["a"][i]], 3) + 0.)
        if key not in memo:
            j = np.flatnonzero((c.r0 == 0) & (full["a"] == s["a"][i]) & (full["k"] == 0) & (
                np.abs(full["q"] - s["q"][i]).max(1) < 1e-4) & (
                np.abs(full["r"] - s["r"][i]).max(1) < 1e-3))
            a = np.mean([c(x) for x in j]) + 2 * s["q"][i] @ s["q"][i] - 1.36
            u, v = FIT[min(s["a"][i], 6 - s["a"][i])]
            memo[key] = float(a), float(u * a + v)
        return memo[key]

    for (a, b, w, f), _ in rk.frames(m, roots):
        y = f - (4 * a + 2 * b) / 3 - w
        sel = np.flatnonzero(np.abs(s["q"] @ np.stack([a, b, w, y], 1)).max(1) < 1e-4)
        if tuple(sel) in known:
            continue
        known.add(tuple(sel))
        cub, rays = fr.cubics(s, sel), []
        for r in np.unique(np.round(s["r"][sel], 4), axis=0):
            on = np.flatnonzero(np.abs(s["r"][sel] - r).max(1) < 1e-3)
            _, u = np.unique(np.round(s["q"][sel[on]], 4), axis=0, return_index=True)
            on = on[u]
            back = {int(i): j for j, i in enumerate(on)}
            cb = {tuple(back[i] for i in t) for t in cub if all(i in back for i in t)}
            v = np.array([value(i) for i in sel[on]])
            x, _ = fr.ray(s["q"][sel[on]], mult[sel[on]], cb, cost=v[:, 1])
            if x is not None:
                k = np.flatnonzero(x)
                rays.append({"a": int(s["a"][sel[on[0]]]), "r": np.round(r, 3).tolist(),
                             "slope": round(float(x @ v[:, 1]), 2),
                             "A": round(float(x @ v[:, 0]), 2),
                             "fields": [(round(float(x[i]), 3), *np.round(v[i], 1).tolist(),
                                         np.round(s["q"][sel[on[i]]], 6).tolist()) for i in k]})
        out.append(sorted(rays, key=lambda t: t["slope"]))
    return out


def main(out, rows):
    models = json.loads(fr.DATA.read_text())["models"]
    out = Path(out)
    res, t = json.loads(out.read_text()) if out.exists() else {}, time.time()
    good = [i for i, m in enumerate(models) if any(x["pass"] for x in m["readings"])]
    for i in rows or good + [i for i in range(len(models)) if i not in good]:
        if str(i) in res:
            continue
        res[str(i)] = study(su.row_of(f"Y{i}"))
        print(i, "PASS" if i in good else "", round(time.time() - t), "s", *[
            [(x["a"], x["slope"], x["A"], len(x["fields"])) for x in fr_] for fr_ in res[str(i)]],
            flush=True)
        out.write_text(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
