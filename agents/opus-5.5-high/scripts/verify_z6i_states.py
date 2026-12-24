"""Check of e6_z6i_states.py (free fields, explicit labels) against the exact modular engine
(e6_no_susy.Split) in the twelve sectors: every charge, H-momentum and multiplicity (task
z6i-yukawa-orders). States without charge (Cartan gauge bosons) are listed by sector and helicity.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE LOG ROW ...  (LOG = `stored` or JSON
lines of e6_z6i_odd.py scan)
"""

import json
import sys
from collections import Counter

import e6_no_susy as en
import e6_z6i_models as mo
import e6_z6i_odd as od
import e6_z6i_scan as sc
import e6_z6i_states as st
import numpy as np


def main(log, rows):
    if log == "stored":
        data = json.loads(od.DATA.read_text())["(-1)^F e(p.delta), three families without tachyon"]
    else:
        data = [json.loads(x) for x in open(log)]
    for i in rows:
        row = data[i]
        even = [round(x) for x in row.get("216 even", [0] * 24)]
        orb = mo.orbifold({**row, "216 h": [round(x) for x in row["216 h"]], "p": row.get("m", 1),
                           "216 delta": even})
        base = np.array(orb.base.tolist(), float)[:, :24]
        gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
        d = 2 * (np.array(row["216 delta"]) / 216) @ sc.G24 @ base.T @ gi
        assert np.abs(d - np.round(d)).max() < 1e-6
        split = en.Split(orb, np.round(d).astype(int), 1 - 2 * row["eps"])
        m = st.Model(row)
        s, bad, tot, neutral, tach = m.s, 0, 0, Counter(), 0
        for a in range(6):
            for k in (0, 1):
                ref, mine = Counter(), Counter()
                for (c, _, r), n in en.sector(split, a, k).items():
                    x = sc.euclid(sc.proj(np.array([float(t) for t in c]) @ gi @ base))[0]
                    if np.abs(x).max() < 1e-6:
                        neutral[a, k, str(r[0])] += n
                        continue
                    ref[tuple(np.round(100 * x, 1) + 0.), tuple(round(-6 * float(t)) for t in r)
                        ] += n
                tach += sum(en.sector(split, a, k, below=True).values())
                split.vecs.clear()
                on = (s["a"] == a) & (s["k"] == k)
                for q, r in zip(s["q"][on], s["r"][on], strict=True):
                    mine[tuple(np.round(100 * q, 1) + 0.), tuple(int(round(6 * t)) for t in r)] += 1
                bad += sum(abs(ref[x] - mine[x]) for x in {*ref, *mine})
                tot += sum(ref.values())
        print("row", i, row["group"], "charged states", tot, "differences", bad,
              "states without charge", dict(neutral), "tachyons", tach, m.tachyons(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
