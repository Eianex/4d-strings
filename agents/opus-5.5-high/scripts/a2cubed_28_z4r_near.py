# ruff: noqa: E501, E731
r"""Characters gamma of order N of content 28 with the Z4^R charges on Q, u and the light Higgs, sorted by the number of protected light extras.

Prints, per gamma, the unpaired d, L, e, sextet and weak triplet, the neutral fields of phase 0 and 1/2 and the D = 0 support.
Run: python FILE LAB.pkl N MAX OUT.pkl     (N = 4, MAX = 4 gives near4.pkl; task a2cubed-28-z4r)
"""

import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_28_z4r_gamma as gm
import numpy as np
from a2cubed_28_z4r_closest import unpaired
from scipy.optimize import linprog

G = gm.Group(sys.argv[1])
n = int(sys.argv[2])
R, f = G.R, G.free[:, 1:]
h = G.rep[G.top[2]]
d0 = int(np.lcm.reduce([4, n, *G.tm]))
E = 3 * int(np.lcm.reduce([12, d0]))
sp = G.sp
keep = []
for t in itertools.product(*(range(m) for m in G.tm)):
    t = np.array(t)
    rows = []
    rhs = []
    ok = True
    for a, b in (
        (R["Q"][0], R["Q"][1]),
        (R["Q"][0], R["Q"][2]),
        (R["u"][0], R["u"][1]),
        (R["u"][0], R["u"][2]),
    ):
        c = (
            int(
                (G.eta[b] - G.eta[a]) * (d0 // 4)
                + sum((G.tor[b, k] - G.tor[a, k]) * t[k] * (d0 // m) for k, m in enumerate(G.tm))
            )
            % d0
        )
        ok &= c % (d0 // n) == 0
        rows.append(f[a] - f[b])
        rhs.append(c // (d0 // n))
    s = gm.solve_mod(rows, rhs, n) if ok else None
    if s is None:
        continue
    part, gen, size = s
    k = np.arange(int(np.prod(size)))
    x = np.tile(part, (len(k), 1))
    for g, z in zip(gen, size, strict=True):
        if z > 1:
            x += np.outer(k % z, g)
            k = k // z
    p, _ = G.phases(x % n, np.tile(t, (len(x), 1)), n)
    m = p[:, -1] == d0 // 2
    p = p[m]
    x = x[m] % n
    p = p * (E // 3 // d0)
    q = (3 * p - p[:, [h]] * G.y[None]) % E
    for c3 in range(3):
        sel = (q[:, R["Q"][0]] + E * c3 // 3 - E // 4) % E == 0
        z = q[sel].copy()
        X = x[sel]
        for name, tri in (("Q", 1), ("u", -1), ("d", -1), ("D", 1), ("six", 2), ("sixb", -2)):
            z[:, R[name]] = (z[:, R[name]] + tri * E * c3 // 3) % E
        if not len(z):
            continue
        d, cd = unpaired(z, E, R["d"], R["D"], [(E // 4, 3)])
        e, _ = unpaired(z, E, R["e"], R["E"], [(E // 4, 3)])
        lp, cl = unpaired(z, E, R["L"], [j for j in R["H"] if j != h], [(E // 4, 3), (0, 1)])
        s6 = (z[:, R["six"][0]] + z[:, R["sixb"][0]] - E // 2) % E != 0
        w3 = (2 * z[:, R["W3"][0]] - E // 2) % E != 0
        tot = d + lp + e + 3 * s6 + 2 * w3
        for j in np.flatnonzero(tot <= int(sys.argv[3])):
            keep.append(
                (
                    int(tot[j]),
                    z[j],
                    X[j],
                    t,
                    (int(d[j]), int(lp[j]), int(e[j]), bool(s6[j]), bool(w3[j])),
                    cd[j],
                    cl[j],
                )
            )
keep.sort(key=lambda r: r[0])
q = sp.q
trace = q.sum(0).astype(float)
N = np.array(G.neutral)
for r in keep:
    z = r[1]
    n0 = [i for i in N if z[i] == 0]
    n2 = [i for i in N if z[i] == E // 2]
    A = q[n0].T.astype(float)
    A = np.vstack([A])
    res = linprog(
        np.zeros(len(n0)), A_eq=A / 432, b_eq=-trace / 432, bounds=(0, None), method="highs"
    )
    act = []
    if res.status == 0:
        for j in range(len(n0)):
            c = np.zeros(len(n0))
            c[j] = -1
            rr = linprog(c, A_eq=A / 432, b_eq=-trace / 432, bounds=(0, 1e3), method="highs")
            if rr.status == 0 and -rr.fun > 1e-7:
                act.append(n0[j])
    rk = np.linalg.matrix_rank(q[act].astype(float)) if act else 0
    left = lambda c: [(str(Fr(k, E)), int(v)) for k, v in enumerate(c) if v]
    print(
        r[0],
        r[4],
        "d left",
        left(r[5]),
        "L left",
        left(r[6]),
        "n0",
        len(n0),
        "n2",
        len(n2),
        "D",
        res.status,
        "support",
        len(act),
        "rank",
        rk,
        "neutral phases",
        dict(Counter(str(Fr(int(z[i]), E)) for i in N)),
    )
pickle.dump((E, keep), open(sys.argv[4], "wb"))
