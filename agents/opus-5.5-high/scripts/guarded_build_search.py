# ruff: noqa: E501, E741
r"""The search of b_plus_l_search.py in two settings: hidden groups that confine the fractional charges kept whole, or no hidden group kept (`open`)  (task guarded-build, step 3)

In the open setting the fractional pairs must be heavy by themselves: nothing confines them.  It is the setting where M33 keeps its top.
Run: python FILE OUT.json ROWS.json [whole | open] [largest number of parities per string]
"""
import json
import sys
import time
from collections import Counter

import b_plus_l_search as S
import numpy as np

CENTRE = S.centre
STAGE = ("parities, cubic top", "D = 0", "no U(1) left", "with a candidate X", "hits")

if __name__ == "__main__":
    D, res, tot, t0 = json.load(open(sys.argv[2]))["rows"], [], Counter(), time.time()
    if sys.argv[3] == "open":
        S.centre = lambda M: [([], np.zeros(M.P.shape[1]))]
    else:
        D = [r for r in D if not r.get("loose")]
    most = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    for i, r in enumerate(D):
        o = S.study(r, most)
        res.append(r | {"setting": sys.argv[3]} | o)
        n, h = o.get("counts", {}), o.get("hits", [])
        tot["strings"] += 1
        for k in STAGE:
            tot[k] += n.get(k, 0) > 0
        tot["hits, X free"] += any(x["D = 0 with X exact"] for x in h)
        tot["hits, all pairs can be massive"] += any(not x["never massive"] for x in h)
        tot["hits, both"] += any(x["D = 0 with X exact"] and not x["never massive"] for x in h)
        print(i, len(D), r["list"], r["V"], round(r["kY"], 3), r["extra [Q, u, d, H, e]"], sum(r["fractional pairs"].values()), "{:.0e}".format(r["forces"]["largest m_S"]), o.get("stop", ""), [n.get(k, 0) for k in STAGE], [(x["never massive"], x["QQQL"], x["uude"], x["QQQL, uude over all copies"], x["majorana"], x["mu"], x["values"], x["D = 0 with X exact"], x["massless while X is exact"]) for x in h[:2]], round(time.time() - t0), flush=True)
        json.dump({"count": dict(tot), "rows": res}, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
    print(dict(tot))
