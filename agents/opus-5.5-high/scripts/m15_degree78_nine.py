# ruff: noqa: E402, E501, I001
r"""The coefficient rule on the leading products of degree 9 and more of the zero of m15-exact with at most two twist fields (task m15-degree78, item 3).

Per product: orderings with pieces, T modulo 7 and 13 (19 when it fits), seconds.  A residue 0 at one prime p has chance 1/p; only products of residues say something.
Run: python FILE LABELS FIELDS CACHE DEGREE OUT.json [SECONDS] [ORDERINGS]
"""

import json
import sys
import time
from collections import Counter

import m15_exact_coefficients as mx

mx.register()
import higher_couplings_mc as hmc  # noqa: F401
import m1_m4_vacuum as mv
import m12_higher as mh
import m15_degree78_rule as mr
from generic_count_zeros import Rule


def main(labels, fields, cache, degree, out, seconds="1e9", tries="2"):
    rows = json.loads((mx.rx.DATA / "m15_exact_zero.json").read_text())["judged"]["away"]
    ru, c = Rule(fields, cache), mv.Model(labels).c
    amp, count, res, t0 = ru.amp, Counter(), [], time.time()
    for x in sorted((x for x in rows if not x["calculated"]), key=lambda x: (x["degree"], -x["share"])):
        ids = tuple(sorted(ru.at[tuple(c.q[c.name.index(z)].tolist())][0] for z in (x["F"], *x["vevs"].split())))
        tw = int(sum(amp.al.tw[i] for i in ids))
        count[x["degree"], tw] += 1
        if x["degree"] != int(degree) or tw > 2 or time.time() - t0 > float(seconds):
            continue
        t, got, n = time.time(), [], 0
        os = [(len(mh.pieces(amp, o)), o) for o in mh.orders(amp, ids, 12)]
        if any(k == 0 for k, _ in os):
            got = "zero: no pieces"
        for k, o in sorted(os) if not got else []:
            y = mr.setup(amp, o)
            if y is None:
                got = "zero: no right form"
                break
            f, r, ch = mr.rational(y, (7, 13))
            got.append({"order": list(map(int, o)), "pieces": k, "residues": r, "T": None if f is None else str(f), "chance": ch, "w0": float(y[0][0][0].real)})
            if r:
                n += 1
            if n == int(tries) or len(got) == 6:
                break
        res.append({"F of": x["F"], "vevs": x["vevs"], "share": x["share"], "twist fields": tw, "ids": list(map(int, ids)), "rule": got, "seconds": round(time.time() - t, 1)})
        print(x["F"], x["vevs"], tw, got if isinstance(got, str) else [(g["pieces"], g["residues"], g["T"], round(g["chance"], 3)) for g in got], res[-1]["seconds"], "s", flush=True)
        json.dump(res, open(out, "w"), indent=0, default=float)
    print(sorted(count.items()), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
