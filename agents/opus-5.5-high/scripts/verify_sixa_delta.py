"""Exact engine on stored rows of e6_sixa_delta.py with p = 2 (task sixa-exchange).

Net content of every reading of the engine spectrum against the stored one, N, tachyons, twisted
adjoints, k_Y/k_2 = 5/3 (asserted in e6_next_class.readings) and the Green-Schwarz relation.
Needs the files named in e6_sixa_shifts.py. Run: python FILE LOG ROW [ROW ...]
"""

import ast
import json
import sys
import time

import e6_next_class as nc
import e6_z6i_scan as s
import numpy as np
import sympy as sy

from strings4d import front_a3 as fa
from strings4d.front_b25 import green_schwarz


def main(path, *rows):
    data = [json.loads(x) for x in open(path)]
    for i in map(int, rows):
        t, r = time.time(), data[i]
        q = nc.Quotient(nc.model(r["case"]), np.array(r["216 delta"]) / 216)
        x = np.array(r["216 h"]) / 216
        o = nc.orbifold(q, [sy.Rational(y, 216) for y in r["216 h"]])
        spec = fa.spectrum(o)
        rd = nc.Reading(o, spec)
        lat = s.Lattice(s.space(r["case"]),
                        np.round(2 * np.array(r["216 delta"]) / 216 @ s.space(r["case"]).co
                                 ).astype(int), 2)
        _, rs = nc.readings(rd, lat.f_vectors()[0], x, s.G24)
        want = tuple(sorted((tuple(k), float(v)) for k, v in r["net"]))
        got = {}
        for k, v in rs.items():
            got[s.canon({a: float(b) for a, b in k[1]})] = v[1]
        print(json.dumps({"row": i, "group": nc.summary(rd), "stored group": r["group"],
                          "stored content found": want in got,
                          "pairs": {str(ast.literal_eval(k)): v for k, v in got[want].items()}
                          if want in got else None,
                          "contents": len(got), "N": str(fa.supersymmetries(o, spec)),
                          "tachyons": fa.tachyons(o), "Weyl": sum(rd.all.values()),
                          "adjoints by sector": str(nc.adjoints(rd)),
                          "nonabelian cubic anomaly": bool(nc.cubic(rd) > 1e-6),
                          "Green-Schwarz": [str(y) for y in green_schwarz(o, spec)]}),
              round(time.time() - t), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
