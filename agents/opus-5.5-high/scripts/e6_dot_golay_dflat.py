"""N = 1 golay (2,1): which U(1)-charged fields can have a D-flat vev that keeps SU(3) x SU(2) x Y.

There is no Fayet-Iliopoulos term (Tr q = 0), so a D-flat vacuum needs non-negative numbers n_w on
the neutral weights w with sum n_w w = 0 (necessary; the off-diagonal D terms are not tested).
Method 1: linear programme on the full 14-dimensional weights. Method 2: the sign of one U(1).
Run (scripts of local-dot-bridge on PYTHONPATH): python FILE
"""

from collections import defaultdict

import e6_dot_golay_flavour as gf
import numpy as np
from scipy.optimize import linprog

_, _, sim, y, yp, u, (q, n, sec, v) = gf.load("golay 21 susy")
sm = np.vstack(sim[:2])
for name, w in (("Y, k_Y = 13/3", y), ("Y', k_Y = 5/3", yp)):
    ok = (np.abs(q @ sm.T).max(1) < 1e-4) & (np.abs(q @ w) < 1e-4)
    z = q[ok]
    c = np.round(z @ u.T).astype(int)
    group = defaultdict(list)
    for i, t in enumerate(map(tuple, c.tolist())):
        group[t].append(i)
    print("==", name, "neutral weights", len(z),
          "(states without charge under the Cartan not listed)")
    for t, idx in sorted(group.items()):
        o = np.zeros(len(z))
        o[idx] = -1
        r = linprog(o, np.ones((1, len(z))), [1], z.T, np.zeros(14))
        assert r.status == 0
        print("  U(1)s", t, "u2 + u4 =", t[1] + t[3], "sector", sorted(set(sec[ok][idx].tolist())),
              "largest share in a D-flat vev", round(-r.fun, 4))
