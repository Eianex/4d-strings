# ruff: noqa: E501
"""Forces of S1 along its flat direction with the pairs of W at their own masses (task t3-proton).

t3_small_forces.py put every pair of W at the string scale.  Here the f, d and t pairs of W enter at the masses of t3_proton_size.py (coefficients of modulus one), the K pairs f4 D4 t4 at a scale M1 and the
K pairs d2 at M2: two chosen numbers.  Two loops, partners at 3 TeV.   Run: python FILE SIZE.json OUT.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from t3_small_forces import forces

if __name__ == "__main__":
    out = []
    for r in json.loads(Path(sys.argv[1]).read_text()):
        w = Counter()
        for k in "dft":
            for x in r[f"{k} pairs of W in GeV"]:
                if x < 1e17:
                    w[float(f"{max(x, 3e3):.0e}"), k] += 1
        heavy = [(s, {k: n}) for (s, k), n in w.items()]
        best = {}
        for name, m2 in (("any M2", np.arange(12, 17.1, 0.5)), ("M2 = M1", [None]), ("M2 = 1e15", [15.0])):
            q = []
            for p1 in np.arange(3.5, 17.1, 0.5):
                for p2 in m2:
                    f = forces([*heavy, (10**p1, {"f": 4, "n": 4, "t": 4}), (10 ** (p1 if p2 is None else p2), {"d": 2})], steps=6)
                    if f:
                        q.append((round(f[0], 2), float(p1), float(p1 if p2 is None else p2)))
            best[name] = min(q) if q else None
        out.append({"alpha": r["alpha"], "size": r["size"], "pairs of W below 1e17 GeV": {f"{k} {s:.0e}": n for (s, k), n in sorted(w.items())}, "miss, log10 M1, log10 M2": best})
        print(out[-1], flush=True)
        Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
