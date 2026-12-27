# ruff: noqa: E501
r"""Independent evaluation of F and D at a stored zero of 551D40AD725A (task m1-exact): the cubic and quartic terms, the generators and the charges come straight from the raw lists
chosen_551d_quartic.json and a2cubed_551D40AD725A_fields.json (numbers of the 272 states), not from the invariants of m1_m4_vacuum.py; only the terms of degree 5 and more are the exported ones.
Checked: the trace of the charges (Fayet-Iliopoulos term), D of the 22 Cartan charges and of the 32 hidden roots, dW/dphi of every one of the 272 states, W itself.
Run: python FILE LABELS.pkl ZERO.json [ZERO.json ...]
"""

import json
import pickle
import sys
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import mpmath as mp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
GST = mp.mpf("1.12")


def numbers(labels, names):
    """Raw state numbers of the components called names: same charge, opposite r."""
    d = pickle.load(open(labels, "rb"))
    fl = json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    at = {(*x["charge"], *x["r"]): i for i, x in enumerate(fl)}
    out = []
    for n in names:
        i, h = map(int, n.split("."))
        m = d["mult"][i]
        out.append(at[(*(int(z) for z in m["high"][h]), *(-int(z) for z in m["rB"]))])
    return out, d, fl


def evaluate(labels, file):
    mp.mp.dps = 50
    z = json.load(open(file))
    c = z["check"]
    raw, d, fl = numbers(labels, z["names"])
    q = json.loads((DATA / "chosen_551d_quartic.json").read_text())
    v = [mp.exp(mp.mpc(*x)) for x in c["log vevs (then log of the unknowns of the null vector)"][: len(raw)]]
    # the sign of every state against the basis of the other program is taken from it; a wrong sign would show in D of the hidden roots and in F
    import m1_m4_vacuum as mv
    from generic_count_lib import Model

    ex = mv.Exact(Model(labels).c, "551D40AD725A")
    name = Model(labels).c.name
    s = {n: int(ex.s[name.index(n)]) for n in [*z["names"], *c["fields of the equations"]]}
    phi = {i: a * s[n] for i, a, n in zip(raw, v, z["names"], strict=True)}
    charge = np.array([x["charge"] for x in fl])
    tr = charge.sum(0)
    res = {"largest |D| of the Cartan charges": max(abs(mp.fsum(int(charge[i][k]) * abs(a) ** 2 for i, a in phi.items()) / 432 + mp.mpf(int(tr[k])) / 432 / (48 * mp.pi**2)) for k in range(22)), "largest difference of the traces": float(np.abs(tr - np.array(d["trace"], float)).max()), "trace: largest component": int(np.abs(tr).max())}
    big = 0
    for _, m in q["generators"]:
        big = max(big, abs(mp.fsum(mp.mpf(round(x)) * mp.conj(phi[j]) * phi[i] for j, i, x, _ in m if i in phi and j in phi)))
    res["largest |D| of the hidden and other roots"] = big
    f, size, w = defaultdict(mp.mpf), defaultdict(mp.mpf), mp.mpf(0)
    for tab, g in ((q["C3"], mp.mpf(1)), (q["lambda"], GST)):
        for t, x in tab:
            if abs(x) < 1e-6:
                continue
            on = [i for i in t if i in phi]
            if len(on) < len(t) - 1:
                continue
            cnt = Counter(t)
            sym = np.prod([factorial(k) for k in cnt.values()])
            for i in cnt:
                rest = list(t)
                rest.remove(i)
                if all(j in phi for j in rest):
                    y = g * mp.mpf(x) * mp.fprod(phi[j] for j in rest) * cnt[i] / int(sym)
                    f[i] += y
                    size[i] += abs(y)
            if len(on) == len(t):
                w += g * mp.mpf(x) * mp.fprod(phi[j] for j in t) / int(sym)
    low = dict(f)
    eq, _, _ = numbers(labels, c["fields of the equations"])
    lowx = defaultdict(mp.mpf)
    for r, e, co, _ in c["terms of F (equation, exponents, coefficient)"]:
        y = mp.mpc(*co) * mp.fprod(v[i] ** k for i, k in e)
        if sum(k for _, k in e) >= 4:
            f[eq[r]] += y * s[c["fields of the equations"][r]]
        else:
            lowx[eq[r]] += y * s[c["fields of the equations"][r]]
    res |= {"|W| of the cubic and quartic terms": abs(w), "states with a cubic or quartic term of F": len(size), "of them outside the equations": len(set(size) - set(eq)),
            "largest difference of the cubic and quartic part with the other program": max(abs(low.get(i, 0) - lowx[i]) for i in eq), "largest |F| of the cubic and quartic part alone": max(abs(x) for x in low.values()), "largest |F| of all terms": max(abs(x) for x in f.values()), "sum of |terms|, cubic and quartic": mp.fsum(size.values())}
    return res


if __name__ == "__main__":
    for x in sys.argv[2:]:
        print(x)
        for k, v in evaluate(sys.argv[1], x).items():
            print("   ", k, mp.nstr(v, 5) if isinstance(v, (mp.mpf, mp.mpc)) else v)
