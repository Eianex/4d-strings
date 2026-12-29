# ruff: noqa: E501, E741
r"""Orders of the masses of one string with its symmetry t (all neutral fields of class 0 on): extra pairs, family masses, neutrinos  (task sixth-shifts, step 3)

For every order m: number of pairs that can be matched with at most m neutral values (fine rule).   Run: python FILE OUT.json SAFE.json INDEX [TOP]
"""
import json
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sixth_shifts_orders import least
from sixth_shifts_rclass import Classes
from sixth_shifts_tests import higgs, model


def table(M, A, B, on, extra=(), top=8):
    T = np.full((len(A), len(B)), 99)
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            z = least(M, [np.array([x]) for x in (a, b, *extra)], on, top)[0]
            T[i, j] = 99 if z is None else z
    return T


def matched(T, m):
    return int((maximum_bipartite_matching(csr_matrix(T <= m)) >= 0).sum()) if T.size else 0


def study(M, z, top=8):
    C, a = Classes(M), M.at
    on = C.vacuum(z)[0]
    r = lambda I: C.res(z[None], I)[0]                                    # noqa: E731
    out = {"on": len(on), "pairs": {}}
    for nm, A, B in (("Q", a["Q+"], a["~Q-"]), ("u", a["u"], a["~u"]), ("d", a["d"], a["~d"]), ("e", a["e"], a["~e"]), ("L H_u", a["L+"], a["Hu-"])):
        T = np.full((len(A), len(B)), 99)
        for x in range(3):
            i, j = np.flatnonzero(r(A) == x), np.flatnonzero(r(B) == (1 - x) % 3)
            if len(i) and len(j):
                T[np.ix_(i, j)] = table(M, A[i], B[j], on, top=top)
        out["pairs"][nm] = [min(T.shape), [matched(T, m) for m in range(top + 1)]]
    hu, hd, _ = higgs(C.light(z[None], "L")[0])[0]
    H, D = a["Hu-"][r(a["Hu-"]) == hu], a["L+"][r(a["L+"]) == hd]
    out["classes"] = {"hu": hu, "hd": hd, "H_u of that class": len(H), "H_d of that class": len(D)}
    n1 = a["N"][r(a["N"]) == 1]
    out["equations F of class 1 with a term of these many values"] = {}
    for x in n1:
        k = str(least(M, [np.array([x])], on, 8)[0])
        d = out["equations F of class 1 with a term of these many values"]
        d[k] = d.get(k, 0) + 1
    L = a["L+"][r(a["L+"]) == higgs(C.light(z[None], "L")[0])[0][2].argmax()]
    if (int(r(L)[0]) + hu) % 3 == 0:
        out["L H_u N"] = least(M, [L, H, n1], on, 8)
    return out


if __name__ == "__main__":
    o = json.load(open(sys.argv[2]))[int(sys.argv[3])]
    M = model(o["parent"], o, o)
    res = []
    for e in o["classes"]:
        if "z" in e:
            res.append(e | study(M, np.array(e["z"]), int(sys.argv[4]) if len(sys.argv) > 4 else 8))
            print(o["kY"], o["algebra"], e["pattern"], {k: v for k, v in res[-1].items() if k not in ("z", "with g", "pattern")}, flush=True)
            break
    json.dump(res, open(sys.argv[1], "w"), default=int)
