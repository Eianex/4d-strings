# ruff: noqa: E402, E501, I001
r"""Direct integrals of the leading products of degree 9 of the zero of m15-exact with at most two twist fields (task m15-degree78, item 3): six integrations.

Orderings whose integrand converges absolutely, or with one collision with spin (m15_degree78_rule.direct); a short run chooses the two of least error, then two long runs.
Run: python FILE LABELS FIELDS CACHE OUT.json SAMPLES SECONDS
"""

import json
import sys
import time

import m15_exact_coefficients as mx

mx.register()
import m1_m4_vacuum as mv
import m12_higher as mh
import m15_degree78_rule as mr
from generic_count_zeros import Rule


def main(labels, fields, cache, out, samples, seconds):
    rows = json.loads((mx.rx.DATA / "m15_exact_zero.json").read_text())["judged"]["away"]
    ru, c = Rule(fields, cache), mv.Model(labels).c
    amp, res, t0 = ru.amp, [], time.time()
    for x in sorted((x for x in rows if not x["calculated"] and x["degree"] == 9), key=lambda x: -x["share"]):
        ids = tuple(sorted(ru.at[tuple(c.q[c.name.index(z)].tolist())][0] for z in (x["F"], *x["vevs"].split())))
        tw = int(sum(amp.al.tw[i] for i in ids))
        if tw > 2 or time.time() - t0 > float(seconds):
            continue
        os = [(len(mh.pieces(amp, o)), o) for o in mh.orders(amp, ids, 120)]
        good = []
        for _, o in sorted(os):
            y = mr.setup(amp, o)
            b = y and mr.bad(y)
            if y and b is not None and (not b or len(b) == 1 and b[0][1] in (0, len(ids) - 2)):
                good.append((o, y))
            if len(good) == 12:
                break
        pilot = []
        for o, y in good:
            t = time.time()
            v = mr.direct(y, 60000, 5)
            if v:
                pilot.append((v[1] * (time.time() - t) ** 0.5, o, y))
        pilot.sort(key=lambda p: p[0])
        got = []
        for k, (_, o, y) in enumerate(pilot[:2]):
            v = mr.direct(y, int(float(samples)), 11 + k, 40)
            got.append([list(map(int, o)), float(v[0]), float(v[1])])
        res.append({"F of": x["F"], "vevs": x["vevs"], "share": x["share"], "twist fields": tw, "orderings with an integral": len(good), "integrals": got})
        print(x["F"], x["vevs"], x["share"], tw, len(good), [(round(a, 4), round(b, 4)) for _, a, b in got], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
