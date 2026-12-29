# ruff: noqa: E501, E741, B023, UP031
r"""Which U(1) stays unbroken in the strings with k_Y < 5/3 once a matter parity is asked?  (task low-ky, step 4)

For every parity of low_ky_parity.py with D = 0: the unbroken U(1)s that act on the known matter, fitted to c (B - L) + a Y on Q, u, d, e, L and H; and the values of B - L of the neutral fields, odd and even.
Run: python low_ky_bl.py OUT.json TAG PAR.json [TAG PAR.json ...]
"""
import json
import sys
from collections import Counter

import numpy as np
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

BL = {"Q+": 1 / 3, "u": -1 / 3, "d": -1 / 3, "e": 1., "L-": -1.}


def matter_u1(v):
    M, on, a = v.M, v.p[v.i], v.M.at
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    free = [r for r in M.g if np.abs(on @ r).max() < 1e-6]
    s = np.linalg.svd(np.vstack([M.c, M.w, M.Y[None], on, *([np.array(free)] if free else [])]) @ B.T)
    k = s[2][int((s[1] > 1e-6).sum()):] @ B
    return k, a


if __name__ == "__main__":
    res, z = [], sys.argv[2:]
    for tag, path in zip(z[::2], z[1::2], strict=True):
        for o in json.load(open(path)):
            mo = [m for m in o["models"] if m["D = 0"]]
            if not mo:
                continue
            M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
            _, X, _ = parities(M)
            c = Counter()
            for m in mo:
                odd = (X @ np.array(m["z"]) % 2).astype(bool)
                v = Even(M, odd, []).prepare()
                k, a = matter_u1(v)
                I = np.concatenate([a[n][odd[a[n]]] for n in BL])
                b = np.concatenate([np.full(int(odd[a[n]].sum()), x) for n, x in BL.items()])
                A = np.c_[M.P[I] @ k.T, M.P[I] @ M.Y]                     # is B - L a combination of the unbroken charges on the 15 known fields?
                s, *_ = np.linalg.lstsq(A, b, rcond=None)
                err = float(np.abs(A @ s - b).max())
                q = lambda J, s=s, k=k: M.P[J] @ k.T @ s[:-1] + M.P[J] @ M.Y * s[-1]   # noqa: E731
                N = a["N"]
                c[(round(err, 6) == 0, str(sorted(Counter(np.round(np.abs(q(N[odd[N]])), 3).tolist()).items())), str(sorted(Counter(np.round(np.abs(q(N[~odd[N]])), 3).tolist()))), int(round(float(q(N[odd[N]]).sum()))))] += 1
            r = {"V": o["V"], "kY": o["kY"], "w": o["w"], "parities with D = 0": len(mo), "B - L unbroken, |B - L| of odd N, of even N, net": [[*k, n] for k, n in c.items()]}
            res.append(r)
            print(round(o["kY"], 4), o["V"], len(mo), dict(c), flush=True)
            json.dump(res, open(sys.argv[1], "w"), separators=(",", ":"))
