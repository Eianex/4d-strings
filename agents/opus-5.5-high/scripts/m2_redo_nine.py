# ruff: noqa: E501
"""Degree 9 and 10 at the stored vacuum of 0D0A9B9832EE: the monomials of W with every field on, where F = 0 fails for generic coefficients (task m2-redo, section 2).

LABELS TERMS FIELDS MAP POINTS.jsonl LINE DEGREE SECONDS OUT.json      list them and apply the zero rules (coefficient_rule_pictures for 0 or 2 twist fields, level sums for 4)
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE ...
"""

import json
import sys
import time
from collections import Counter


def main(labels, terms, fields, mapp, points, line, deg, seconds, out):
    import coefficient_rule_pictures as cp
    import m2_redo_w as mw
    import real_w as rw
    import twist_phase as tp
    import twist_phase_zeros as tz
    from allorders_point import small

    p, ex = mw.setup(labels, terms, mapp)
    c, t0 = p.c, time.time()
    r = [json.loads(s) for s in open(points)][int(line)]
    on = sorted(c.name.index(k) for k in r["x"])
    z = small(c, on)
    ms = [tuple(on[q] for q in y) for y in z.terms((), int(deg))]
    print(len(ms), "monomials with every field on", f"{time.time() - t0:.0f} s", flush=True)
    amp, *_ = rw.load(fields)
    every, lev, rows = cp.All(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60), []
    for f in ms:
        part = ex.expand(f)
        nt = sum(ex.tw[i] for i in part[0])
        why = "not tried"
        if time.time() - t0 < float(seconds):
            if nt > 4:
                why = "six or more twist fields"
            elif nt == 4:
                why = "level sums: zero" if all(lev.zero(k)[0] for k in part) else "not seen"
            else:
                why = "no piece in some assignment: zero" if all(every.zero(k) for k in part) else "symmetry: zero" if all(every.zero(k) or cp.symmetric(amp, k) is not None for k in part) else "not seen"
        rows.append({"monomial": " ".join(c.name[j] for j in f), "product": sorted(c.comp[j][0] for j in f), "twist fields": nt, "result": why})
        print(rows[-1], f"{time.time() - t0:.0f} s", flush=True)
    print(Counter((r["twist fields"], r["result"]) for r in rows))
    json.dump({"degree": int(deg), "monomials with every field on": rows}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
