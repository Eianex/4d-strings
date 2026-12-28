# ruff: noqa: E501, E741
r"""Second method on the stored D6 strings of origin22_half.json: every scalar mass, compared with the stored one; spectrum recounted from the cosets  (task origin-23).

Run: python FILE OUT.json [first last]
"""
import json
import sys
from pathlib import Path

import numpy as np
from origin22_scan import load
from origin23_torus import Integrator, Torus, scalar_masses

DATA = Path(__file__).parents[1] / "data"


if __name__ == "__main__":
    path = Path(sys.argv[1])
    done = json.loads(path.read_text()) if path.exists() else {}
    S = json.loads((DATA / "origin22_half.json").read_text())["strings"]
    I, lo, hi = Integrator(), *(int(x) for x in (sys.argv[2:4] or (0, len(S))))
    first = [i for i, r in enumerate(S) if r["net"] and r["masses"] and min(x[2] for x in r["masses"]) > .5]
    for i in first + [i for i in range(lo, hi) if i not in first]:
        r = S[i]
        if str(i) in done or not r["net"] or not r["masses"]:
            continue
        T = Torus(load(r))
        rows, T = scalar_masses(T.M, I, T, one=True)
        V, n0 = I.energy(T)
        new = sorted({round(float(np.mean(x[3])), 2) for x in rows})
        old = sorted({x[2] for x in r["masses"]})
        gap = max(min(abs(a - b) for b in old) for a in new), max(min(abs(a - b) for b in new) for a in old)
        done[str(i)] = {"group": r["group"], "old": old, "new": new, "V": float(V), "gap": gap, "errors": [float(max(x[j] for x in rows)) for j in (5, 6, 7)],
                        "rows": [[x[2], round(float(np.mean(x[3])), 4), round(float(x[4][0]), 2)] for x in rows]}
        path.write_text(json.dumps(done))
        print(i, r["group"], "stable" if i in first else "falls", "V", round(float(V), 4), "largest difference", np.round(gap, 2), "old", old, "new", new, flush=True)
