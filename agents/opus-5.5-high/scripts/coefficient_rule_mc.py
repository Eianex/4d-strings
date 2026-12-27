# ruff: noqa: E501
r"""Direct Monte Carlo of a coefficient with two twist fields as an integral over the z plane (task coefficient-rule, control and degree 8).

Half the singular points of the cover integral of higher_couplings_mc. Run: python FILE FIELDS.pkl OUT.jsonl SEED BLOCKS SIZE i,j,k,...   (amplitude numbers, ordering given: twist fields first)
"""

import json
import sys
import time

import coefficient_rule as cr
import numpy as np


def run(amp, ids, seed, blocks, size, tick=None):
    import higher_couplings_mc as mc

    p, n, _ = cr.plane(amp, ids)
    pairs = sorted({q for k in p for q, a, b in k if a or b})
    terms = [(w, {q: (float(a), float(b)) for q, a, b in k if a or b}) for k, w in p.items()]
    s = mc.Sampler(n, (0, 1), False, np.random.default_rng(seed))
    vals, t0 = [], time.time()
    for t in range(blocks):
        z, d = s.draw(size)
        one = np.ones(size, complex)
        x = [one, *z, 0 * one]
        lg = {q: (lambda y: (np.log(np.abs(y)), y / np.abs(y)))(x[q[0]] - x[q[1]]) for q in pairs}
        tot = np.zeros(size, complex)
        for w, e in terms:
            r, ph = np.zeros(size), np.ones(size, complex)
            for q, (a, b) in e.items():
                r += (a + b) * lg[q][0]
                m = round(a - b)
                if m:
                    ph = ph * lg[q][1] ** m
            tot += w * np.exp(r) * ph
        v = tot.real / d
        vals.append(np.where(np.isfinite(v), v, 0).mean() / (2 * np.pi) ** n)
        if tick and t % tick == tick - 1:
            a = np.array(vals)
            print(t + 1, f"{a.mean():.5f} +- {a.std() / np.sqrt(len(a) - 1):.5f}", f"median {np.median(a):.4f}", f"{time.time() - t0:.0f} s", flush=True)
    a = np.array(vals)
    return a.mean(), a.std() / np.sqrt(len(a) - 1), a


if __name__ == "__main__":
    import b565_descent_zeros as bz

    amp = bz.amplitude(sys.argv[1])[0]
    seed, blocks, size = map(int, sys.argv[3:6])
    ids = tuple(map(int, sys.argv[6].split(",")))
    m, e, a = run(amp, ids, seed, blocks, size, 25)
    k = len(ids) - 3
    with open(sys.argv[2], "a") as f:
        f.write(json.dumps({"ids": ids, "seed": seed, "samples": blocks * size, "mu": m, "error": e, "|mu| / Lambda^(k-3)": abs(m) / float(cr.lam()) ** k, "its error": e / float(cr.lam()) ** k, "ten averages of the blocks": [float(x.mean()) for x in np.array_split(a, 10)]}) + "\n")
