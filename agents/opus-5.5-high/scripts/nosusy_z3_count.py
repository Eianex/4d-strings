# ruff: noqa: E501, E741
r"""Part of the one-loop scalar masses from massless states in the loop, by counting  (task nosusy-z3).

S(q, R) = -sum over massless states s of (-1)^F (1/3) sum_w K(q.q_s, w.R_s),   K(a, b) = -a b [psi(a) + psi(1 - b)]  (e6_z6i_massless; here every a - b is an integer).
`parts` splits S by the kind of state: gauge bosons, scalars, fermions; sectors without h (inherited) and with h.
Run: python FILE    compares with the integrals m_*.json of nosusy_z3_masses.py
"""
import json
from pathlib import Path

import numpy as np
from nosusy_z3_masses import D16, MODELS, fields
from nosusy_z3_model import Model, fix, lift
from scipy.special import psi


def K(a, b, d=1e-5):
    f = [-(a + s) * (b + s) * (psi(a + s) + psi(1 - b - s)) for s in (d, -d)]
    return (f[0] + f[1]) / 2


def parts(M, st, q, R):
    """{(kind, h): contribution}."""
    w = lift(R)
    out = {}
    for kind, sign in (("sc", 1), ("fe", -1), ("ga", 1)):
        if kind == "ga":
            r0 = np.zeros((2 * len(st["roots"]), 13))
            r0[:, 0] = np.repeat([1, -1], len(st["roots"]))
            a, p, r = np.zeros((len(r0), 2)), np.vstack([st["roots"]] * 2), r0
        else:
            a, p, r = st[kind]
        x = np.round(p @ q, 4)
        for h in (0, 1):
            k = a[:, 1] == h
            if not k.any():
                continue
            t = 0
            for v in w:
                y = r[k] @ v
                y = x[k] - np.round(x[k] - y)                           # exact integer difference
                t += K(x[k], y).sum() / 3
            out[kind, h] = -sign * t
    return out


if __name__ == "__main__":
    for tor in "EA":
        for name in "123":
            f = Path(f"/tmp/nosusy-z3/m_{tor}{name}.json")
            if not f.exists():
                continue
            v = MODELS[name]
            M = Model(tor, v, fix(v, D16))
            fl, st = fields(M)
            for x, row in zip(fl, json.loads(f.read_text()), strict=True):
                p = parts(M, st, x[1], x[2])
                print(tor, name, row["sector"], row["dim"], "smooth", round(row["smooth"], 1), "S", round(sum(p.values()), 2), {f"{a}{b}": round(float(c), 1) for (a, b), c in p.items()}, flush=True)
