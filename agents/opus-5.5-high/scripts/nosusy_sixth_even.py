# ruff: noqa: E501, E741
r"""Search for a candidate: right turn (1/6, 1/6, 1/3) with a separate h on E8 + E8 + E6, both torsions, all types of h, without tachyon and without massless odd scalar  (task nosusy-sixth, step 3).

Only classes whose unbroken roots contain SU(3) x SU(2) as separate factors are built (the roots are fixed by the classes).
Only these have the tree energy of a supersymmetric string; those with odd scalars fall at tree level in every case tried (nosusy_sixth_quartic).  A string is dropped at the first tachyon or odd scalar.
Run: python FILE OUT.json [PART PARTS]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_sixth_models import admissible, classes, models
from origin22_half import anomaly, factors, net
from origin22_points import families
from turn_theorem_sixh import spectrum
from turn_theorem_spectrum import L8, LX


def group(L, v, u):
    x, y = L.R @ v, L.R @ u
    k = (np.abs(x - np.round(x)) < 1e-6) & (np.abs(y - np.round(y)) < 1e-6)
    return Counter(n for n, _ in factors(L.R[k])) if k.any() else Counter()


if __name__ == "__main__":
    E, X = classes()
    A = admissible(E, X)
    gE, gX = [group(L8, v, u) for v, u, _ in E], [group(LX["E6"], v, u) for v, u, _ in X]
    G = [gE[i] + gE[j] + gX[m] for i, j, m in A]
    print("admissible triples", len(A), flush=True)
    A = [t for t, g in zip(A, G, strict=True) if g["A2"] and g["A1"]]
    part, parts = (int(x) for x in sys.argv[2:4]) if len(sys.argv) > 3 else (0, 1)
    A, c, rows, t0 = A[part::parts], Counter(), [], time.time()
    for n, t in enumerate(A):
        ms = models(E, X, t)
        c["triples"] += 1
        c["no representative on the left"] += len(ms) == 0
        for M in ms:
            c["strings"] += 1
            if any(M.odd(stop=True)):
                continue
            c["no tachyon, no odd scalar"] += 1
            fer, vec, sca, neu = spectrum(M)
            if neu.get("gravitino"):
                c["supersymmetric"] += 1
                continue
            if not net(fer):
                continue
            c["chiral"] += 1
            fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
            fam = families(fer, fac)
            a = anomaly(fer)[0]
            assert a < 1e-6
            if any(x == 3 for y in fam.values() for x in y):
                c["net three"] += 1
                rows.append({"i": [*t, round(M.VU) % 2], "h": [E[t[0]][2], E[t[1]][2], X[t[2]][2]], "v": [x.tolist() for x in M.v], "u": [x.tolist() for x in M.u], "group": "+".join(x for x, _ in fac), "weyl": len(fer), "scalars": sca, "families": fam, "anomaly": a})
        if n % 5000 == 0 or n == len(A) - 1:
            print(n, "of", len(A), dict(c), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(sys.argv[1], "w"), default=int)
