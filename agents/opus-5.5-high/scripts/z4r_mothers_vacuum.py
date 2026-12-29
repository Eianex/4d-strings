# ruff: noqa: E501, E741
r"""z4r_shift_vacuum.py for any hidden factor: every SU(3) and SU(5) inside A, D or E factors of odd level may be asked to stay whole  (task z4r-mothers, step 3)

Run: python FILE CLASSES.json EXE OUT.json turn|pure ROW ... [first]
"""
import sys

import numpy as np
import z4r_mothers_filter as zf
import z4r_shift_vacuum as zv

MOST = 24                                                                     # copies of one SU(n) inside a factor looked at


def systems(R, n, most=MOST):
    """Different root systems A_(n-1) inside R (all roots, both signs)."""
    L, seen, out = R[0] @ R[0], set(), []

    def go(c):
        if len(out) >= most:
            return
        if len(c) == n - 1:
            pr = np.linalg.pinv(np.array(c)) @ np.array(c)
            s = tuple(np.flatnonzero(np.abs(R - R @ pr).max(1) < 1e-5).tolist())
            if s not in seen and len(s) == n * (n - 1):
                seen.add(s)
                out.append(R[list(s)])
            return
        for r in R:
            if abs(r @ c[-1] + L / 2) < 1e-5 and all(abs(r @ x) < 1e-5 for x in c[:-1]):
                go([*c, r])
    for r in R:
        go([r])
    return out


def su3s(alg, hid):
    out = [("nothing asked", None)]
    for k in hid:
        nm, lv, S = alg[k][0], alg[k][1], np.array(alg[k][2])
        if lv % 2 == 0 or len(S) < 2:
            continue
        P = zf.positive(S)
        R = np.vstack([P, -P])
        for n in (5, 3):
            if len(S) >= n - 1:
                out += [(f"SU({n}) in {nm}_{lv}", x) for x in systems(R, n)]
    return out


if __name__ == "__main__":
    zv.su3s = su3s
    zv.main(*sys.argv[1:])
