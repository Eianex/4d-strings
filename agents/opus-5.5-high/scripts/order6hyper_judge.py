# ruff: noqa: E501, E731, E741
r"""Judge the hypercharges of order6hyper_lattice.py: cubic top, D = 0 down to the Standard Model group, one class for each kind with the half turn, vacuum with the exact symmetry, masses of the rest (task order6-hyper).
Run: python FILE IN.pkl OUT.pkl [STAGE [FIRST]]   with STAGE only the entries of an earlier OUT.pkl that stopped there are done again, from number FIRST on   (Z3 x Z3 with one line; working files in /tmp)
"""

import pickle
import signal
import sys
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_full as f
import order6_residual as R
import order6hyper_class as solver
from order6_z33_top import spec, z
from order6_z36_end import prep

T = K.T
SK = np.array([(0, 0), *z.SEC])


def top(w, I, Y, sg):
    """Is Q u Hu allowed at degree 3 (sectors and planes)?"""
    d, y = np.rint(w @ T.T / 6).astype(int) * sg, np.rint(w @ Y).astype(int) * sg
    Q = np.nonzero((d == [1, 0, 1]).all(1) & (y == 1))[0]
    U = np.nonzero((d == [-1, 0, 0]).all(1) & (y == -4))[0]
    hw = {}
    for i in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1) & (y == 3))[0]:
        hw.setdefault(tuple(np.rint(2 * w[i]).astype(int).tolist()), []).append(i)
    for i in Q:
        for j in U:
            for h in hw.get(tuple(np.rint(-2 * (w[i] + w[j])).astype(int).tolist()), ()):
                J = I[[i, j, h]]
                if ((J[:, 3:6].sum(0) - 3) % 9 == 0).all() and (SK[J[:, 0]].sum(0) % 3 == 0).all():
                    return True
    return False


def judge(P, a, b, Y, work=30_000_000):
    """(stage where it stops, details); Y acts on the weights as given by order6_z3z3.chiral."""
    w, I = z.chiral(*P, a, b)
    S = [2 * p for p in P]
    d = np.rint(w @ T.T / 6).astype(int)
    m = I[:, 2] * I[:, 6]
    sg = 1 if (((d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1)) * m).sum() > 0 else -1
    if not top(w, I, Y, sg):
        return "no cubic top", None
    _, fi, un, rk = f.flat(w, I, S, Y)
    ex = len(K.extra(un, Y))
    if not fi or ex:
        return "D = 0 fails", (bool(fi), ex, int(rk))
    w2, I2, c = z.half_turn(w * sg, I)
    J = I2.copy()
    J[:, 6] = I2[:, 2] * I2[:, 6]
    v = w2 @ Y
    den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
    rows, sing, base = prep(w2, J, c, S, Y * den, den)
    so, st = solver.solve(rows, sing, base, work=work)
    if so == "work":
        return "class: size", None
    if not so:
        return "class: " + str(st[-1][0]), None
    try:
        mm = R.massless(w2, J, c, S, Y, den, so, sing)
    except AssertionError as err:
        return "class: size", str(err)[:80]
    if mm is None:
        return "vacuum: size", len(so["G"])
    good = {k: n for k, n in mm.items() if k != "nothing switched on" and k[1] and k[2] == 0 and isinstance(k[3], tuple)}
    ev = K.exact_vacua(so, w2, J, S, Y)
    det = {"classes": len(so["G"]), "hu": sorted(set(so["cls"]["Hu"].tolist())), "exact": str(ev), "vacua": sum(mm.values()), "good": sum(good.values()), "ops": [k[3] for k in good], "rank": int(rk), "all": so["all"]}
    if good and not isinstance(ev, str) and (True, 4, 0) in ev:
        return "LIVE", det
    return "passes classes, no clean vacuum", det


LIMIT = 60                                                                 # seconds for each slow case


def late(*_):
    raise TimeoutError


if __name__ == "__main__":
    signal.signal(signal.SIGALRM, late)
    with open(sys.argv[1], "rb") as fh:
        L = pickle.load(fh)
    if len(sys.argv) > 3:
        L = [q[:5] for q in L if q[5][0] == sys.argv[3]]
        L = L[int(sys.argv[4]):] if len(sys.argv) > 4 else L
    C, out, t0 = Counter(), [], time.time()
    for n, (m, rep, k, Y, sg) in enumerate(L):
        i, x, a, b, e = rep
        P = spec(*rep)[0]
        if len(sys.argv) > 3:
            signal.alarm(LIMIT)
        try:
            r = judge(P, *((-a, -b) if e else (a, b)), Y, 10**9 if len(sys.argv) > 3 else 30_000_000)
        except TimeoutError:
            r = "class: time", LIMIT
        signal.alarm(0)
        C[k, r[0]] += 1
        out.append((m, rep, k, Y, sg, r))
        if r[0].startswith(("LIVE", "passes", "vacuum", "class: size")):
            print(n, rep, k, r, flush=True)
        if len(sys.argv) > 3:                                             # slow cases: keep every answer
            with open(sys.argv[2], "wb") as fh:
                pickle.dump(out, fh)
        if n % 1000 == 0:
            print(n, "of", len(L), {str(q): v for q, v in C.items()}, round(time.time() - t0), flush=True)
            with open(sys.argv[2], "wb") as fh:
                pickle.dump(out, fh)
    with open(sys.argv[2], "wb") as fh:
        pickle.dump(out, fh)
    print("done", len(L), round(time.time() - t0))
    for q, v in sorted(C.items(), key=str):
        print(v, q)
