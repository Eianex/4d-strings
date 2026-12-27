# ruff: noqa: E501
"""Is the series of W under control at the zeros of a list of sets? (task m1-m4-lists)

For each set: zeros at its degree from a few starts, moved along the zeros to the smallest largest vev, then the sum of the moduli of the terms of F by degree, up to two degrees more.
control = (sum of the last three degrees) / (sum of degrees 3 and 4): well under 1 means that the truncation makes sense.
Run: python FILE LABELS.pkl DETAIL.json OUT.json STARTS [SECONDS] [ZEROS: FIELDS.pkl,CACHE.json,MOST]
"""

import json
import sys
import time

import m1_m4_vacuum as mv
import numpy as np


def series(p, y):
    w = np.abs(np.exp(p.e @ (y[: len(y) // 2] + 1j * y[len(y) // 2 :])) * p.val)
    return {int(k): float(w[p.k == k].sum()) for k in sorted(set(p.k.tolist()))}


def look(labels, names, top, starts, zero=None):
    p = mv.Zero(labels, names, top + 2, 1, zero=zero)
    p.w = (p.k <= top).astype(float)
    n, out = p.t.n, []
    for _, y in p.solve(starts, 7, log=False)[:4]:
        y = p.small(y, steps=150)
        s = series(p, y)
        a, b = sum(v for k, v in s.items() if k <= 4), sum(v for k, v in s.items() if k >= top)
        out.append({"largest": float(np.exp(y[:n].max())), "median": float(np.exp(np.median(y[:n]))), "control": b / a, "series": {k: round(v, 5) for k, v in s.items()}, "real flat": p.flat(y)[0], "F": float(np.abs(p.every(y)[0]).max())})
    return sorted(out, key=lambda r: r["control"])


def main(labels, detail, out, starts, seconds=1e9, zeros=None):
    t0, res = time.time(), {}
    d = json.load(open(detail))
    order = sorted(d, key=lambda k: min((sum(x["extra without mass"].values()) + abs(x["doublet pairs without mass"] - 1) + 3 * (not x.get("up")) for x in d[k]["options"]), default=99))
    zero = None
    if zeros:
        from generic_count_lib import Model
        from generic_count_zeros import Rule

        f, c, most = zeros.split(",")
        rule, q = Rule(f, c), Model(labels).c.q
        zero = lambda fl: 4 < len(fl) <= int(most) and rule([tuple(q[j].tolist()) for j in fl]) == "zero"  # noqa: E731
    for k in order:
        if time.time() - t0 > float(seconds):
            print("stopped by the clock", len(res), "of", len(order))
            break
        r = d[k]
        try:
            res[k] = look(labels, k.split(), r["solvable from"], int(starts), zero)
        except (np.linalg.LinAlgError, ValueError) as e:
            res[k] = []
            print("failed", e)
        x = min(r["options"], key=lambda x: sum(x["extra without mass"].values()) + 3 * (not x.get("up")), default={})
        b = res[k][0] if res[k] else {}
        print(len(k.split()), "vevs, degree", r["solvable from"], "Z2", r["Z2"], "| extra", x.get("extra without mass"), "doublet", x.get("doublet pairs without mass"), "up", x.get("up"), "down", x.get("down"), "lep", x.get("leptons"), "| zeros", len(res[k]), "largest vev", b.get("largest"), "control", b.get("control"), b.get("series"), "flat", b.get("real flat"), flush=True)
        json.dump(res, open(out, "w"))
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
