"""The other SU(5) x SU(2) spectra with three families, by charges only: adjoints, hypercharge,
anomalous U(1), D = 0, and which adjoints can get a mass from neutral vevs.
Run: python su5su2_compare.py ORDER [FIRST]
"""

import itertools
import sys
from collections import Counter

import numpy as np
import su5su2_hypercharge as sh
import su5su2_orders as so
import su5su2_string as ss
from scipy.optimize import linprog

LIST = [
    (55, (0, 36)), (56, (48, 60)), (88, (0, 36)), (89, (48, 60)), (154, (12, 60)), (155, (0, 36)),
    (187, (12, 60)), (188, (0, 36)), (220, (48, 60)), (221, (0, 36)),
    (219, (24, 12)), (221, (24, 12)),
]  # fmt: skip


def look(shift, torsion, order):
    alg, fields, cubic, _ = ss.string(shift, torsion)
    n = Counter(f.name[0] for f in fields)
    q = np.array([f.free for f in fields])
    dims = np.array([np.prod(f.dims) for f in fields])
    trace = dims @ q
    basis = np.linalg.svd(q)[2][: np.linalg.matrix_rank(q, tol=1e-2)]
    neutral = [f for f in fields if f.name[0] in "NE"]
    # D = 0: sum q |v|^2 = -c trace with c >= 0 and total size 1
    a = np.array([basis @ f.free for f in neutral])
    a = np.c_[a.T, basis @ trace]
    r = linprog(
        np.zeros(a.shape[1]), A_eq=a, b_eq=np.zeros(len(a)), A_ub=[-np.ones(a.shape[1])], b_ub=[-1]
    )
    top = [
        t
        for t in cubic
        if sorted(x[0] for x in t) in (["P", "Q", "Q"], ["D", "Q", "T"], ["P", "T", "T"])
    ]
    print(
        shift,
        torsion,
        "24:",
        n["A"],
        "(1,3):",
        n["W"],
        "E:",
        n["E"],
        "N:",
        n["N"],
        "hidden:",
        n["Z"],
        "| trace",
        np.round(basis @ trace, 2).tolist(),
        "D = 0",
        r.status == 0,
        "| cubic",
        len(cubic),
        "top",
        len(top),
        flush=True,
    )
    for case in ("in", "out"):
        found = sh.readings(fields, case)
        print("   hypercharge", case, len(found), [z[:2] for z in found[:3]], flush=True)
    names = [f.name + s for f in fields if f.name[0] in "NE" for s, _ in so.SPIN[f.visible[1]]]
    t = so.Terms(shift, torsion, order, names)
    for k in "AW":
        ad = [x for x in t.v if t.kind[x] == k and x[-2:] not in ("uu", "dd")]
        low = {}
        for x, y in itertools.combinations_with_replacement(ad, 2):
            i = t.of(x, y)
            if len(i):
                j = i[np.argmin(t.order[i])]
                low[x, y] = int(t.order[j]), t.show(j)
        print("   mass terms", k, len(ad), low, flush=True)


if __name__ == "__main__":
    for s, t in LIST[int(sys.argv[2]) if len(sys.argv) > 2 else 0 :]:
        try:
            look(s, t, int(sys.argv[1]))
        except (AssertionError, StopIteration, KeyError) as e:
            print(s, t, "failed", type(e).__name__, e, flush=True)
