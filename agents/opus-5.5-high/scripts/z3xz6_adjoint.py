"""Can the SU(5) of the odd-family rows of z3xz6_scan.py be broken? (task z3xz6)

For each row: number of left-handed fermions with the Standard Model charges of the X boson, (3, 2)
with
charge F / 2 and its conjugate (an adjoint 24 or a larger real representation), and with the charges
of the
other states of the 24: without them no field of the model breaks SU(5) to the Standard Model.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE LOG [families]
"""

import json
import sys
from collections import Counter

import numpy as np
import z3xz6_index as zx


def model(r):
    d = None if not r["216 delta"] else np.array(r["216 delta"]) / 216
    return zx.Model(
        r["case"], np.array(r["216 h"]) / 216, np.array(r["216 s"]) / 216, r["kappa"], d
    )


def x_charged(m, frame):
    q, n = m.left_handed()
    sm = np.array(frame)
    return [round(n[np.abs((q - t * sm[3] / 2) @ sm.T).max(1) < 1e-4].sum(), 3) for t in (1, -1)]


def main(log, families=3):
    stat = Counter()
    for i, x in enumerate(open(log, encoding="utf8")):
        r = json.loads(x)
        if r["families"] != int(families):
            continue
        m = model(r)
        t = x_charged(m, r["frame"])
        stat[r["group"], tuple(t), "outside" if r["outside SU(5)"] else "inside"] += 1
        if any(t) or r["outside SU(5)"]:
            print(i, r["group"], t, r["outside SU(5)"], r["neutral vectors"], flush=True)
    for k, v in stat.most_common():
        print(v, *k)


if __name__ == "__main__":
    main(*sys.argv[1:])
