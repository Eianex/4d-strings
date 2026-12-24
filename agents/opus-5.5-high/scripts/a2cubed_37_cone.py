# ruff: noqa: E501
r"""Task a2cubed-37: largest rank of every pair matrix at ANY order with every invariant vev on, by charges only (an upper bound for every set of vevs of the class).
An entry A B is out if no non-negative combination of the invariant vevs cancels its charge; then an integer vector y with y.v >= 0 on all vevs and y.(A + B) > 0 is found and checked exactly.
Run: python FILE FIELDS.json CLASSES.json CLASS ...
"""

import json
import sys

import numpy as np
from a2cubed_37_model import OPS, Model
from scipy.optimize import linprog, linear_sum_assignment


def certificate(rows, t):
    """Integer y: rows y >= 0, t y >= 1; None if there is none (then the charge can be cancelled by non-negative rational powers)."""
    a = np.array(rows, float)
    s = np.abs(a).max()
    n = a.shape[1]
    r = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=np.vstack([np.c_[-a / s, np.zeros_like(a)], np.r_[-np.array(t, float) / s, np.zeros(n)], np.c_[np.eye(n), -np.eye(n)], np.c_[-np.eye(n), -np.eye(n)]]), b_ub=np.r_[np.zeros(len(a)), -1, np.zeros(2 * n)], bounds=[(None, None)] * n + [(0, None)] * n, method="highs")
    if r.status == 2:
        return None
    assert r.status == 0, r.message
    x = r.x[:n]
    for k in range(1, 5000):
        y = np.round(x * k).astype(np.int64)
        if (a.astype(np.int64) @ y >= 0).all() and int(np.array(t, np.int64) @ y) > 0:
            return y.tolist()
    return "floating point only"


def main(path, classes, *numbers):
    m = Model(path)
    import a2cubed_37_check as ck

    base = ck.hnf(m.p.tolist())
    x = np.array([ck.coordinates(base, v) for v in m.p], np.int64)  # integer charges in a basis of the lattice
    for n in map(int, numbers):
        chi = json.loads(open(classes, encoding="utf8").read())["classes"][n]["chi"]
        vevs = [k for k in m.by["1"] if chi[k] == 0 and m.q[k].any()]
        out, cert = {}, []
        for o in ("Qb Q", "ub u", "db d", "eb e", "H L"):
            (a, _), (b, _) = OPS[o]
            ok = np.zeros((len(m.by[a]), len(m.by[b])))
            for i, j in np.ndindex(*ok.shape):
                if (chi[m.by[a][i]] + chi[m.by[b][j]]) % 3 == 0:
                    y = certificate(x[vevs], x[m.by[a][i]] + x[m.by[b][j]])
                    ok[i, j] = y is None
                    if y is not None:
                        cert.append(isinstance(y, list))
            i, j = linear_sum_assignment(-ok)
            out[o] = f"{int(ok[i, j].sum())} of {min(ok.shape)}"
        print("class", n, "invariant vevs", len(vevs), "largest rank at any order:", out, "| forbidden entries", len(cert), "with an exact integer certificate", sum(cert), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
