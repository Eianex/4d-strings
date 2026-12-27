# ruff: noqa: E501
r"""Zeros of F and D whose size is fixed by the calculated terms: the test of a set of vevs of C14C91A0588D or 551D40AD725A (task m4-exact).
For every draw of what is not calculated: zeros of W to degree 8, the sum of |terms of F| of degree 3 and 4 against the higher ones; then the first zero is followed to the degrees 9 to TOP and with the drawn numbers times 0.1, 0.3, 3, 10.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json SET.json DRAWS STARTS TOP OUT.json [BASE]      BASE: degree of W to start with (8), 10 when equations appear at 9 or 10
"""

import json
import sys
import time

import m1_m4_vacuum as mv
import m4_exact_zero as ez
import mpmath as mp
import numpy as np


def point(p, starts, seed=7):
    z = p.solve(starts, seed, log=False, up=1.0)
    if not z:
        return 0, None, None
    V, y = p.sharp(p.small(z[0][1], steps=250))
    if V > mp.mpf("1e-60"):                                        # a zero where the equations are nearly dependent: Newton is slow there
        V, y = p.sharp(y, steps=60)
    return len(z), V, y


def facts(p, V, y):
    n, s = p.t.n, ez.series(p, y)
    size = np.exp(y[:n])
    return {"V": mp.nstr(V, 4), "largest vev": float(size.max()), "least vev": float(size.min()), "sum of |terms of F| by degree": s,
            "degree 5 and more over degree 3 and 4": round(sum(v for k, v in s.items() if k > 4) / max(sum(v for k, v in s.items() if k < 5), 1e-300), 4), "real flat": p.flat(y)[0], "equations": p.ne}


def main(labels, fields, cache, names, draws, starts, top, out, base=8):
    t0, n = time.time(), json.load(open(names))["names"]
    base = int(base)
    make = lambda seed, top=base: ez.problem(labels, n, seed, fields, cache, top)  # noqa: E731
    res, first = {"names": n, "draws": []}, None
    for s in range(1, int(draws) + 1):
        p = make(s)
        k, V, y = point(p, int(starts))
        r = {"draw": s, "zeros": k, "of": int(starts)} | (facts(p, V, y) if k else {})
        res["draws"].append(r)
        print(r, flush=True)
        if k and (first is None or (base > 8 and r["degree 5 and more over degree 3 and 4"] < first[2])):   # above degree 8: the draw with the least high terms
            res["terms"] = {f"{a} {b}": v for (a, b), v in sorted(p.stat.items())}
            res["misfit of the known coefficients to hidden invariants"] = p.worst
            res["vevs"] = [[float(y[i]), float(y[p.t.n + i])] for i in range(p.t.n)]
            res["points"], res["check"], first = [{"vevs": res["vevs"]}], mv.export(p, p.last), (p, y, r["degree 5 and more over degree 3 and 4"], s)
    if "check" in res:
        p, y, _, s = first
        res["draw kept"] = s
        res["drawn numbers scaled"], res["next degrees"] = [], []
        for x in (0.1, 0.3, 3, 10):
            q = make(s)
            q.val = np.where(np.array(q.known), q.val, q.val * x)
            q.c = [r if k else [(a * x, b) for a, b in r] for r, k in zip(q.c, q.known, strict=True)]
            k, V, z = point(q, int(starts))
            res["drawn numbers scaled"].append({"times": x, "zeros": k} | (facts(q, V, z) if k else {}))
            print(res["drawn numbers scaled"][-1], flush=True)
        for t in range(base + 1, int(top) + 1):
            q = make(s, t)
            z, new = q.newton(y), sorted({q.t.c.name[f] for f in q.f} - {p.t.c.name[f] for f in p.f})
            z = z[0] if isinstance(z, tuple) else z
            if z is None:                                          # the zero does not follow: search again from random starts
                k, V, z = point(q, 5 * int(starts))
                res["next degrees"].append({"degree": t, "followed": False, "new equations": new, "zeros from random starts": k} | (facts(q, V, z) if k else {}))
                print(res["next degrees"][-1], flush=True)
                continue
            V, z = q.sharp(z)
            res["next degrees"].append({"degree": t, "new equations": new, "fields that can ever have an equation": len(q.off), "largest change of a vev": float(np.abs(np.exp(z[: q.t.n]) - np.exp(y[: q.t.n])).max())} | facts(q, V, z))
            print(res["next degrees"][-1], f"{time.time() - t0:.0f} s", flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
