# ruff: noqa: E501
"""Coefficients of any degree with zero or two twist fields by repeated star-triangle steps (task m2-redo, section 5): every point with at most three neighbours is integrated exactly
until five are left (m2_redo_six.last). Extends m2_redo_six.closed, which takes one step.

mc LABELS TERMS FIELDS MAP OUT.jsonl SAMPLES SEEDS "NAMES" [...]    Monte Carlo of higher_couplings_mc (two-sheeted cover included), one ordering of largest margin for each seed
star LABELS TERMS FIELDS MAP OUT.json SECONDS "NAMES" [...]      for each monomial: value in up to three assignments of the pictures, or the assignment that came closest (points left)
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE ...
"""

import json
import sys
import time

import numpy as np


def reduce(a, b, memo):
    """(value, points left at the best attempt)."""
    import m2_redo_six as ms

    key = a.tobytes(), b.tobytes()
    if key in memo:
        return memo[key]
    n = len(a)
    if n == 5:
        try:
            z, e = ms.last(a, b)
            out = (z, 5) if np.isfinite(z) and e < 1e-3 * max(1, abs(z)) else (None, 5)
        except (ZeroDivisionError, ValueError, AssertionError, OverflowError):
            out = None, 5
    else:
        out = None, n
        for v in range(n):
            try:
                r = ms.star(a, b, v)
            except (ZeroDivisionError, ValueError, AssertionError):
                continue
            if r is None:
                continue
            if r[0] == 0:
                out = 0j, 0
                break
            z, left = reduce(r[1], r[2], memo)
            if z is not None:
                out = r[0] * z, 5
                break
            out = None, min(out[1], left)
    memo[key] = out
    return out


def value(amp, k, seconds, most=3):
    import coefficient_rule as cr
    import coefficient_rule_pictures as cp
    import coefficient_rule_zero as cz

    t0, got, best, tried, memo = time.time(), [], 99, 0, {}
    for o in cp.assignments(amp, k):
        if time.time() - t0 > seconds or len(got) >= most:
            break
        try:
            f, n = cz.forms(amp, o)
        except AssertionError:
            continue
        tried += 1
        if any(len(q) == 3 or q[1] == cz.ORIGIN for _, x, y in f for q in (*x, *y)):
            continue
        tot, worst = 0, 0
        for w, x, y in f:
            try:
                a, b, s = cp.full(x, y, n)
            except AssertionError:
                tot = None
                break
            z, left = reduce(a, b, memo)
            worst = max(worst, left)
            if z is None:
                tot = None
                break
            tot += w * s * z
        best = min(best, worst)
        if tot is not None:
            mu = complex(tot) / (2 * np.pi) ** (len(k) - 3)
            got.append((mu.real, abs(mu.imag), abs(mu) / float(cr.lam()) ** (len(k) - 3)))
    return got, best, tried


def main(labels, terms, fields, mapp, out, seconds, *names):
    import m2_redo_w as mw
    import real_w as rw

    p, ex = mw.setup(labels, terms, mapp)
    amp, *_ = rw.load(fields)
    res = []
    for m in names:
        f = [p.c.name.index(x) for x in m.split()]
        import m2_redo_matter as mm

        for s in mm.states(ex, f):
            got, best, tried = value(amp, s, float(seconds))
            res.append({"monomial": m, "states": s, "twist fields": sum(ex.tw[i] for i in s), "values (mu, imaginary part, r)": got, "assignments tried": tried, "points left at best": None if got else best})
            print({k: v for k, v in res[-1].items() if k != "states"}, flush=True)
    json.dump(res, open(out, "w"), indent=0)


def carlo(labels, terms, fields, mapp, out, samples, seeds, *names):
    import coefficient_rule as cr
    import higher_couplings_mc as mc
    import m2_redo_matter as mm
    import m2_redo_w as mw
    import real_w as rw

    p, ex = mw.setup(labels, terms, mapp)
    amp, *_ = rw.load(fields)
    for m in names:
        f = [p.c.name.index(x) for x in m.split()]
        for s in mm.states(ex, f):
            for seed in range(int(seeds)):
                t0 = time.time()
                o, mg = mc.best(amp, s, seed=seed)
                r = {"monomial": m, "ordering": [int(i) for i in o], "margin": None if mg is None else float(mg)}
                if mg is not None and mg > 0:
                    x, e, k, _ = mc.amplitude(amp, o, int(float(samples)), seed=seed + 1)
                    u = float(cr.lam()) ** (len(s) - 3)
                    r |= {"mu": complex(x).real, "imaginary": complex(x).imag, "error": float(e), "pieces": k, "r": abs(complex(x)) / u, "error of r": float(e) / u, "samples": int(float(samples))}
                r["seconds"] = round(time.time() - t0)
                print(r, flush=True)
                with open(out, "a") as h:
                    h.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    {"star": main, "mc": carlo}[sys.argv[1]](*sys.argv[2:])
