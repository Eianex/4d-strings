# ruff: noqa: E501
r"""Dimension-six proton decay in M15 = 3D9BBDB6B447 by exchange of its own heavy pairs of d quarks (task m15-physics).

The Z3 allows in K the contacts Q L u* d* and Q Q u* e* (R2404).  The heavy d pairs with mass from W come as (class 0, class 2) or (class 2, class 0) in units of theta:
    d of class 0       couples in W to Q L and to u d
    db of class 0      couples in W to Q Q and to u e
so its exchange gives those contacts with 1/mass^2 of the PAIR, not of the string:   A = l (m m^+)^-1 l'^+.   Dressing of this D-term operator is not needed (two scalars are not involved: it is of dimension six in fermions).
Sizes, drawn coefficients, light states and rates as in m15_physics_sizes.py.  Which couplings are allowed is a statement by charges.
Run: python FILE LABELS.pkl OUT.json DRAWS
"""

import json
import sys

import numpy as np
from generic_count_lib import inside
from m15_physics_sizes import HBAR, YEAR, Point, points

LIMIT = {"p to e pi0": 2.4e34, "p to nu K": 5.9e33}


def rate_years(a):
    return HBAR / (0.938 / 32 / np.pi * (0.1 * a) ** 2) / YEAR


def matrix(p, a, b, rng):
    return np.array([[0 if (v := p.size([i, j])) is None else np.exp(v[0]) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random()) for j in b] for i in a], complex)


def one(p, seed, BIG):  # noqa: N803
    rng, m = np.random.default_rng(seed), p.m
    n = {k: p.light(k, rng) for k in ("d", "L", "Hu", "Hd")}
    e = max(p.st["e"].values(), key=len)
    p.g["e"], p.partner["e"] = e, [j for v in p.st["eb"].values() if inside(p.b, m.t - m.x[e[0]] - m.x[v[0]]) for j in v]
    ne = p.light("e", rng)
    hu, hd = n["Hu"][:, 0], n["Hd"][:, 0]
    vu, su, wu = np.linalg.svd(p.tensor(("Q", "u", "Hu"), rng) @ hu)
    vd, sd, wd = np.linalg.svd((p.tensor(("Q", "d", "Hd"), rng) @ hd) @ n["d"])
    ye = np.einsum("ijk,ia,jb,k->ab", p.tensor(("L", "e", "Hd"), rng), n["L"], ne, hd)
    vl, sl, wl = np.linalg.svd(ye)                                             # one e too many: eaten by a broken vector; the three largest are kept
    qu, qd, ur, dr = vu.conj(), vd.conj(), wu.conj().T, n["d"] @ wd.conj().T
    ll, er = n["L"] @ vl.conj(), ne @ wl.conj().T[:, :3]
    out = {}
    for name, (a, b, x, y) in {"d of class 0: Q L and u d": ("d", "db", ("Q", "L"), ("u", "d")), "db of class 0: Q Q and u e": ("db", "d", ("Q", "Q"), ("u", "e"))}.items():
        zero = next((v for v in p.st[a].values() if inside(p.b, m.t - m.x[v[0]] - m.x[p.g[x[0]][0]] - m.x[p.g[x[1]][0]])), [])
        two = [j for v in p.st[b].values() if zero and inside(p.b, m.t - m.x[zero[0]] - m.x[v[0]]) for j in v]
        if not zero or len(two) < len(zero):
            out[name] = {"fields": [len(zero), len(two)]}
            continue
        p.g["D"] = zero
        mass = matrix(p, zero, two, rng)
        l1, l2 = p.tensor(("D", *x), rng), p.tensor(("D", *y), rng)
        if x == ("Q", "Q"):
            l1 = (l1 + l1.transpose(0, 2, 1)) / 2
            c1 = {"ud": np.einsum("dij,ia,jb->dab", l1, qu, qd)}
            c2 = np.einsum("dij,ia,jb->dab", l2, ur, er)
        else:
            c1 = {"ue": np.einsum("dij,ia,jb->dab", l1, qu, ll), "dn": np.einsum("dij,ia,jb->dab", l1, qd, ll)}
            c2 = np.einsum("dij,ia,jb->dab", l2, ur, dr)
        g = np.linalg.pinv(mass @ mass.conj().T, rcond=1e-26)
        f = lambda u, v: abs(u @ g @ v.conj())  # noqa: E731, B023
        w = {"fields": [len(zero), len(two)], "masses, GeV": [float(f"{z * BIG:.1e}") for z in np.linalg.svd(mass, compute_uv=False)]}
        o = -1                                                                 # first family: smallest singular value
        if x == ("Q", "Q"):
            am = {"p to e pi0": f(c1["ud"][:, o, o], c2[:, o, o])}
        else:
            am = {"p to e pi0": f(c1["ue"][:, o, o], c2[:, o, o]), "p to nu K": max(np.linalg.norm([f(c1["dn"][:, o, k], c2[:, o, 1]) for k in range(3)]), np.linalg.norm([f(c1["dn"][:, 1, k], c2[:, o, o]) for k in range(3)]))}
        w["amplitude, GeV^-2"] = {k: float(f"{v / BIG**2:.1e}") for k, v in am.items()}
        w["years"] = {k: float(f"{rate_years(max(v, 1e-60) / BIG**2):.1e}") for k, v in am.items()}
        w["largest couplings"] = [float(f"{max(np.abs(z).max() for z in c1.values()):.1e}"), float(f"{np.abs(c2).max():.1e}")]
        out[name] = w
    return out


def main(labels, out, draws):
    res = {"key": "3D9BBDB6B447", "limits, years": LIMIT, "points": []}
    for i, on, logs, x, _ in points():
        p = Point(labels, on, logs)
        rows = [one(p, s, 5.27e17 * np.sqrt(4 * np.pi / x)) for s in range(int(draws))]
        o = {"point": i, "median years": {f"{k}: {c}": float(f"{np.median([r[k]['years'][c] for r in rows]):.1e}") for k in rows[0] if "years" in rows[0][k] for c in rows[0][k]["years"]}, "rows": rows}
        print(i, rows[0]["d of class 0: Q L and u d"], "\n   median", o["median years"], "\n   least", {f"{k}: {c}": min(r[k]["years"][c] for r in rows) for k in rows[0] if "years" in rows[0][k] for c in rows[0][k]["years"]}, flush=True)
        res["points"].append(o)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
