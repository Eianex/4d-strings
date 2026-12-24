# ruff: noqa: E501
"""Fields of content 5 (row 5, torsion 0) as exact integers: input of the other a2cubed_5_* scripts.

One entry for each hidden component of each multiplet, with the charge orthogonal to colour and weak isospin.
Needs a2cubed_rank_{fields,tests}.py (local-a2cubed-rank), a2cubed_check_*.py. Run: python FILE DEFINITIONS OUT
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np


def main(defs, out):
    f = rf.load(defs, 5, 0, 0)
    st = rt.Study(f)
    up = st.up()
    print("factors", [(x.rank, x.level) for x in f.factors], "rank", f.rank, "roots", len(f.roots))
    print("content", st.content(), "eaten", dict(st.eaten), "extra vectors", f.extra_vectors)
    print("up", up)
    comps = []
    for m in f.mult:
        for c, t in enumerate(m["types"]):
            q = m["perp"][c].astype(object) @ st.gram @ st.basis.T  # six times the dot product
            comps.append(
                {
                    "f": [m["id"], c],
                    "t": t,
                    "q": [int(v) for v in q],
                    "g": m["g"],
                    "r": [int(v) for v in m["rB"]],
                    "odd": [] if m["g"][0] % 2 else [
                        sorted({tuple(int(v) for v in o) for o in m["odd"][tuple(int(v) for v in x[c])]})
                        for x in (m["high"], m["low"])
                    ],
                    "p": m["PR"],
                    "w": [int(f.factors[k].irrep(x)[0][i][0][0]) for k, (x, i) in
                          enumerate(zip(m["hid"], f.split(m["id"], c), strict=True))],
                }
            )
    roots = []
    for r in f.roots:
        if np.abs(f.lat.ip(r, f.sm)).max() < 1e-3:
            roots.append([int(6 * v) for v in r.astype(object) @ st.gram @ st.basis.T])
    y = [round(float(v), 6) for v in f.y]
    d = {
        "trace": [int(6 * v) for v in st.trace],
        "hidden roots": roots,
        "up": [[st.H[h], st.Q[q], st.u[u]] for h, q, u in np.argwhere(np.abs(st.Y) > 0).tolist()],
        "eaten": {rt.name(t): n for t, n in st.eaten.items()},
        "comps": comps,
        "odd goals": [sorted(rf.ODD[k]) for k in range(8)],
        "Y": y,
    }
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(d, default=lambda v: v.item()).replace('{"f"', '\n{"f"') + "\n")
    print(Counter(rt.name(tuple(c["t"])) for c in comps), len(f.mult), round(cm.memory()), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
