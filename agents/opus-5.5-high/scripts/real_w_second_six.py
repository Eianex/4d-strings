# ruff: noqa: E501
"""Item 4 of real-w-second: the degree-6 monomials that the picture rule calls zero, in EVERY ordering of the fields. This file IMPORTS THE FIRST CODE (its amplitude and Monte Carlo).

Run inside a checkout of origin/opus-5.5-high/local-real-w, directory agents/opus-5.5-high, PYTHONPATH=../../src;scripts:
  python real_w_second_six.py W/C.f.pkl LIST.json OUT.json SAMPLES
LIST.json: {"monomials": [{"fields": labels, "ids": fields of the fresh table, "twist": 0, "kind": ...}]}. For each monomial and each of the distinct orderings of its six fields
(the ordering fixes which fields sit at 0, 1, infinity and which carry the pictures): the pieces of the correlator. No piece in any ordering = the amplitude program gives zero in
every distribution it can form. An ordering with pieces is integrated (two seeds) and must then agree with the others.
"""

import itertools
import json
import sys
from collections import defaultdict

import numpy as np


def main(fields, lst, out, samples):
    import exact_higher_masters as em
    import higher_couplings_mc as mc

    a, _ = em.load(fields)
    rows, val = [], {}
    for m in json.load(open(lst))["monomials"]:
        if m["twist"]:
            continue
        seen = defaultdict(list)
        for o in sorted(set(itertools.permutations(m["ids"]))):
            acc, w = mc.pieces(a, list(o))
            pcs = defaultdict(complex)
            for k, v in acc.items():
                if abs(v) > 1e-12:
                    pcs[em.canonical(k, 3)] += v
            pcs = {k: v for k, v in pcs.items() if abs(v) > 1e-12}
            key = tuple(sorted((k, round(v.real, 9), round(v.imag, 9)) for k, v in pcs.items()))
            seen[key].append((o, mc.margin({k: v for k, v in acc.items() if abs(v) > 1e-12}, 3, w) if pcs else None))
        rec = {"fields": m["fields"], "kind": m["kind"], "orderings": sum(len(v) for v in seen.values()), "orderings without any piece": len(seen.get((), [])), "different sets of pieces": len(seen) - (() in seen), "values": []}
        for key, os_ in seen.items():
            if not key:
                continue
            best = max(mg for _, mg in os_)
            if best <= 0 or int(samples) == 0:
                rec["values"].append({"orderings": len(os_), "largest margin": float(best), "mu": None})
                continue
            tot, err = 0j, 0.0
            for k, re, im in key:
                if k not in val:
                    r = [em.integrate(k, 3, int(samples), seed) for seed in (11, 12)]
                    val[k] = ((r[0][0] + r[1][0]) / 2, max(r[0][1], r[1][1], abs(r[0][0] - r[1][0]) / 2) / 2**0.5)
                tot += (re + 1j * im) * val[k][0]
                err += abs(re + 1j * im) * val[k][1]
            rec["values"].append({"orderings": len(os_), "largest margin": float(best), "mu": float(np.real(tot)), "imaginary": float(np.imag(tot)), "error": float(err)})
        rows.append(rec)
        print(json.dumps(rec), flush=True)
    json.dump({"samples per master and seed": int(samples), "rows": rows}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
