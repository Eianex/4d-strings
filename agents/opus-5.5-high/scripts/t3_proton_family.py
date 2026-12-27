# ruff: noqa: E501, E741
"""Proton couplings of the true families of S1: exact cubic W, masses of W and of K together, actual vevs (task t3-proton).

Mass matrix d x D (12 x 9), L x H, u, e: one-vev entries exact (t3_proton_cubic.py); the others = largest product of vevs that completes them (t3_proton_size.py), modulus one, random phase; K entries =
M_K * (median vev)^(fewest vevs and conjugate vevs), random phase, M_K chosen.  Family = exact left null space (three vectors), so the competition between W with ten vevs and K is solved, not assumed.
Couplings: cubic exact, higher ones as the other masses.  Then the products through a family squark (dimension 4 twice), through the heavy d scalars (dimension 6) and the heavy d fermions (dimension 5).
All sizes are norms over flavours, so upper estimates.
KNOWN ERROR (R8366): colours 2 and 3 of d are listed in different order, which adds a false u d d at K masses below 1e13 GeV; use t3_screen_point.py.
Run: python FILE LIGHT.json OUT.json NAME [START]
"""

import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import k_masses as km
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from t2_vacuum import Model
from t3_proton_cubic import Cubic
from t3_proton_dim5 import MSTRING
from t3_proton_light import D2, D3, DB, LD, U1, U3, E, Q
from t3_proton_s1 import bound
from t3_proton_size import Size

THIRD = dict.fromkeys((155, 227, 263, 341, 464), "third") | dict.fromkeys((0, 95, 142, 144), "class of 142") | dict.fromkeys((220, 226, 367, 379, 393), "class of 379")  # the rest ("pair"): 65 153, 55 77, 267 357 369, 136 161, 135 310 419
DRAWS, KS = 20, (1e8, 1e10, 1e12, 1e13, 1e14, 1e15, 1e16)
ALLOWED5 = bound(1.0) * 3e3 / (0.01 * 0.008 / (16 * np.pi**2))  # largest coefficient / mass, 1/GeV, partners 3 TeV, all indices light: higgsino loop, order of magnitude


def kdeg(m, S, p, a, b, op):
    """Fewest vevs plus conjugate vevs that make the product a b neutral (class 0), exact rules; None if never."""
    r = p.sub(m.v[a], p.rw if op == "LL" else p.th) if op != "ee" else m.v[a]
    b = -(np.array(r, float) + np.array(m.v[b], float))
    A, R = np.array([m.v[i] for i in S], float).T, np.array(m.R, float).T
    n, k = len(S), R.shape[1]
    x = milp(np.r_[np.ones(2 * n), np.zeros(k)], constraints=LinearConstraint(np.c_[A, -A, R], b, b), integrality=np.ones(2 * n + k), bounds=Bounds(np.r_[np.zeros(2 * n), np.full(k, -200)], np.r_[np.full(2 * n, 60), np.full(k, 200)]), options={"time_limit": 20})
    return None if x.x is None else int(round(x.fun))


def null_left(a):
    a = a / np.maximum(np.linalg.norm(a, axis=0), 1e-300)
    u, s, _ = np.linalg.svd(a)
    assert s[-1] > 1e-14, s
    return u[:, a.shape[1] :].conj()


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    sign = c.signs()
    r, out, rng = json.loads(Path(sys.argv[1]).read_text())[sys.argv[3]], [], np.random.default_rng(1)
    a = np.abs(np.array([complex(*x) for x in r["points"][0]["z"]]))
    S, kd = [i for i, x in zip(r["S"], a, strict=True) if x > 1e-6 * a.max()], {}
    H = lambda a: [c.head[i] for i in c.states(a)]  # noqa: E731
    neg = lambda a: tuple(-x for x in a)  # noqa: E731
    cub = {"QdL": c.tensor(sign, Q, D3, LD), "udd": c.tensor(sign, U1, D2, D3), "ueD": c.tensor(sign, U3, E, DB)}
    for p in r["points"]:
        z = {i: complex(*x) for i, x in zip(r["S"], p["z"], strict=True) if i in S}
        g, v = Size(m, S, z), p["median vev"]
        size = {}
        for op, w in (("QdL", (Q, D3, LD)), ("udd", (U1, D2, D3)), ("ueD", (U3, E, DB))):
            h = [H(a) for a in w]
            size[op] = np.array([[[0 if op == "udd" and j > k else g(op, i, j, k) for k in h[2]] for j in h[1]] for i in h[0]])
            size[op] *= np.abs(cub[op]) == 0
        mass = {}
        for a, op in ((D2, "uu"), (D3, "uu"), (U1, "uu"), (U3, "uu"), (E, "ee"), (LD, "LL")):
            hi = np.array([[g(op, i, j) for j in H(neg(a))] for i in H(a)])
            for i in H(a):
                for j in H(neg(a)):
                    if (i, j) not in kd:
                        kd[i, j] = kdeg(m, S, g.lo.ph, i, j, op)
            k = np.array([[0 if kd[i, j] is None else v ** kd[i, j] for j in H(neg(a))] for i in H(a)])
            w0 = c.mass(sign, z, a)[0]
            mass[a] = w0, np.where(np.abs(w0) > 1e-12, 0, hi), k, (H(a), H(neg(a)))
        kind = {D2: 1, D3: 1, U1: 2, U3: 2, E: 3, LD: 4}
        for mk in KS:
            got = defaultdict(list)
            for n in range(DRAWS):
                fam, full = {Q: np.eye(3)}, {}
                for a, (w0, hi, k, _) in mass.items():
                    ph = np.exp(2j * np.pi * np.random.default_rng([n, kind[a]]).random((2, *hi.shape)))  # same phases for the colours of one field
                    full[a] = w0 + hi * ph[0] + k * mk / MSTRING * ph[1]
                    fam[a] = null_left(full[a])
                t = {}
                for op, x in size.items():
                    ph = np.exp(2j * np.pi * rng.random(x.shape))
                    y = x * ph
                    t[op] = cub[op] + (y - y.transpose(0, 2, 1) if op == "udd" else y)
                a = np.einsum("uab,um,an->mnb", t["udd"], fam[U1], fam[D2])
                b = np.einsum("qdl,ln->qdn", t["QdL"], fam[LD])
                e = np.einsum("ueD,um,en->mnD", t["ueD"], fam[U3], fam[E])
                M = full[D3]
                scale = np.linalg.norm(M, axis=0)
                u, s, vh = np.linalg.svd(M / scale)
                pin = (vh.conj().T / s) @ u[:, : len(s)].conj().T / scale[:, None]  # D x d: pin M = 1
                ff, f = fam[D3], np.linalg.norm
                a4, b4 = a @ ff, np.einsum("qdn,dm->qnm", b, ff)
                got["udd"].append(f(a4))
                got["QdL"].append(f(b4))
                got["4"].append(f(np.einsum("mnx,qlx->mnql", a4, b4.conj())))
                got["6"].append(f(np.einsum("mnb,Db,Dd,qdl->mnql", a, pin, pin.conj(), b.conj(), optimize=True)) / MSTRING**2)
                anti = lambda y: y - y.transpose(2, 1, 0, 3)  # u u d e: antisymmetric in the two u by colour, so one u family alone gives zero  # noqa: E731
                got["5"].append(f(anti(np.einsum("mnb,Db,opD->mnop", a, pin, e, optimize=True))) / MSTRING)
                # which families are outside: components on the fields of each group ("pair": the two alike; "third": the other one)
                back = lambda y, legs: np.moveaxis(np.tensordot(y, fam[legs[0]].conj().T, (0, 0)), -1, 3) if len(legs) == 1 else back(back(y, legs[:1]), legs[1:])  # noqa: B023, E731
                six = {"4": (np.einsum("mnx,qlx->mnql", a4, b4.conj()), (U1, D2, Q, LD)), "6": (np.einsum("mnb,Db,Dd,qdl->mnql", a, pin, pin.conj(), b.conj(), optimize=True) / MSTRING**2, (U1, D2, Q, LD)),
                       "5": (anti(np.einsum("mnb,Db,opD->mnop", a, pin, e, optimize=True)) / MSTRING, (U1, D2, U3, E))}  # fmt: skip
                for way, (y, legs) in six.items():
                    y = back(y, legs)
                    group = [[THIRD.get(x, "pair") for x in (mass[w][3][0] if w in mass else H(w))] for w in legs]
                    for g4 in itertools.product(*[sorted(set(q)) for q in group]):
                        got["block", way, g4].append(f(y[np.ix_(*[[i for i, x in enumerate(q) if x == n4] for q, n4 in zip(group, g4, strict=True)])]))
                hd = mass[LD][3][0]
                # the same with u quarks of the two families without a cubic Yukawa: the state 227 (right-handed top at cubic order) taken out of the external lines
                lu = {w: null_left(np.c_[fam[w].T @ (np.array(mass[w][3][0]) == 227)]) for w in (U1, U3)}
                a, e = np.einsum("mnb,mk->knb", a, lu[U1]), np.einsum("mnD,mk->knD", e, lu[U3])
                a4 = a @ ff
                got["4, light u"].append(f(np.einsum("mnx,qlx->mnql", a4, b4.conj())))
                got["6, light u"].append(f(np.einsum("mnb,Db,Dd,qdl->mnql", a, pin, pin.conj(), b.conj(), optimize=True)) / MSTRING**2)
                got["5, light u"].append(f(anti(np.einsum("mnb,Db,opD->mnop", a, pin, e, optimize=True))) / MSTRING)
                for q in sorted({THIRD.get(i, "pair") for i in mass[D3][3][0]}):
                    got["block", "d families in", (q,)].append(f(ff[[THIRD.get(i, "pair") == q for i in mass[D3][3][0]]]) ** 2)
                got["142 in the families"].append(f(fam[D3][mass[D3][3][0].index(142)]))
                got["226 in the families"].append(f(fam[D3][mass[D3][3][0].index(226)]))
                got["267 in the families"].append(f(fam[D3][mass[D3][3][0].index(267)]))
                h = np.linalg.svd((mass[LD][0] + mass[LD][1]) / np.linalg.norm(mass[LD][0], axis=0).max())[2][-1].conj()  # light H up to order v^2
                q = (full[LD] @ h).conj()  # its partner through K
                q -= fam[LD] @ (fam[LD].conj().T @ q)
                got["Q d Hd"].append(f(np.einsum("qdl,l,dm->qm", t["QdL"], q / f(q), ff)))
            x = {"size": p["size"], "median vev": v, "K mass": mk} | {k: float(np.median(y)) for k, y in got.items() if k[0] != "block"}
            x["blocks"] = {way: {" ".join(f"{a}:{b}" for a, b in zip("udue" if way == "5" else "udQL", g4, strict=True)): float(f"{np.median(y):.1e}") for (_, way2, g4), y in ((k, y) for k, y in got.items() if k[0] == "block") if way2 == way and np.median(y) > 0} for way in "456"} | {"d families in": {k[2][0]: round(float(np.median(y)), 3) for k, y in got.items() if k[0] == "block" and k[1] == "d families in"}}
            x["partners above, from 4"] = (x["4"] / bound(1.0)) ** 0.5
            x["6 / bound"], x["5 / bound, partners 3 TeV"] = x["6"] / bound(1.0), x["5"] / ALLOWED5
            x["light u: partners above, from 4"] = (x["4, light u"] / bound(1.0)) ** 0.5
            x["light u: 6 / bound"], x["light u: 5 / bound, partners 3 TeV"] = x["6, light u"] / bound(1.0), x["5, light u"] / ALLOWED5
            out.append(x)
            print({k: y if k == "blocks" else float(f"{y:.1e}") for k, y in x.items()}, flush=True)
        Path(sys.argv[2]).write_text(json.dumps({"fewest vevs of the K masses": {f"{i} {j}": x for (i, j), x in kd.items() if x is not None}, "rows": out}, indent=1))
