# ruff: noqa: E501
r"""Degree-5 coefficients of W of one character (task real-w): no twist fields, closed form of higher_couplings_five in two orderings; two twist fields, Monte Carlo of
higher_couplings_mc with two seeds (as exact_higher_b565.five). mu = d^5 W / (g^3 alpha'); the effective coefficient used by real_w_map.Exact is GST^2 mu / factorials.
Run in agents/opus-5.5-high: python scripts/FILE LABELS TERMS CHAR MAP.pkl FIELDS.pkl OUT.json [SAMPLES]
"""

import json
import sys
import time

import mpmath as mp
import numpy as np
from e62f_set_rules import guard, memory


def main(labels, terms, char, mapp, fields, out, samples=2000000):
    import higher_couplings_five as hf
    import higher_couplings_mc as mc
    import real_w as rw
    import real_w_map as rm
    from e62f_set_search import Problem

    guard()
    mp.mp.dps = 30
    p = Problem(labels, terms, int(char), 5)
    c = p.c
    ex = rm.Exact(c, mapp)
    amp, d, new, osc = rw.load(fields)
    five, t0, rec = hf.Five(amp), time.time(), []
    todo = sorted({m for e in p.ex.astype(int) if e.sum() == 5 for m in ex.expand([int(c.v[i]) for i in np.repeat(np.arange(p.n), e)])})
    for q in todo:
        nt = sum(ex.tw[i] for i in q)
        row = {"fields": list(q), "twist": nt}
        if nt == 0:
            v = [complex((five.amplitude(o)[0] + five.amplitude(o, eps=-1e-6)[0]) / 2 / (2 * mp.pi) ** 2) for o in (q, (q[2], q[4], q[1], q[0], q[3]))]
            row |= {"mu": v[0].real, "imaginary": v[0].imag, "error": abs(v[0] - v[1]), "method": "closed form, two orderings"}
        elif nt == 2:
            v = []
            for seed in (0, 1):
                o, mg = mc.best(amp, q, seed=seed)
                if mg is None:
                    v.append((0j, 0.0))
                elif mg >= 0.05:
                    x, e, _, _ = mc.amplitude(amp, o, int(samples), seed=seed + 1)
                    v.append((complex(x), float(e)))
            if v:
                val = np.mean([x for x, _ in v])
                row |= {"mu": float(val.real), "imaginary": float(val.imag), "error": float(max(max(e for _, e in v), max(abs(x - val) for x, _ in v))), "method": "Monte Carlo, two seeds"}
            else:
                row |= {"mu": None, "method": "no convergent assignment"}
        else:
            row |= {"mu": None, "method": "four twist fields: no method"}
        rec.append(row)
        print(row, f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump({"note": "d^5 W / (g^3 alpha') of the degree-5 monomials of W of the character, fields of the amplitude (numbers of real_w.py).", "key": c.d["key"], "char": int(char), "rows": rec}, h, indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
