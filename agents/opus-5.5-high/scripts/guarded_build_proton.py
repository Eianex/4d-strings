# ruff: noqa: E501, E741
r"""Yukawas, right neutrinos and proton terms in the best sets of guarded_build_sizes.py  (task guarded-build, step 3)

Largest term of each coupling, up to TOP values, sizes as there (coefficients 1, g = 0.72).  Light doublets: H_u = the top one, H_d = every even one (best).
Yukawas: 3 x 3 matrix of largest terms -> sizes by differences of the best k-assignments.  Majorana: the same for the odd neutral fields, seesaw with the Dirac terms.
Proton: QQQL and uude direct; and exchange of an even d pair (Q Q ~d)(Q L d)/M_d, with the inverse of the mass matrix for random coefficients of order one (median of 50, fixed seed); dressing as in b_plus_l_rule.window.
Run: python FILE OUT.json SIZES.json WINDOW.json ERROR [top]     (sets with an error, masses free by 10, up to ERROR)
"""
import itertools
import json
import sys

import numpy as np
from a2cubed_5_proton import LIMIT
from b_plus_l_search import load
from guarded_build_sets import G0, Fields
from m33_masses import masses
from m33_orders import Terms
from sixth_susy_parity import parities


def measure(o, r, top_=6):
    out = {}
    M = load(r)
    odd = (parities(M)[1] @ np.array(o["z"]) % 2).astype(bool)
    X = {int(k): v for k, v in o["X"].items()}
    T, size = Terms(Fields(M, odd), sorted(X), top_), {f: .317 * G0 * x**.5 for f, x in X.items()}
    a = M.at

    def f(k, q):
        return [int(i) for i in a[k] if odd[i] == q]

    def big(F, singlet=False):
        return max((float(np.prod([size[i] for i in m])) for v in T.coupled(F, 0, singlet).values() for m in v), default=0.)

    def spec(A, B, C=()):
        c = np.array([[max([big((i, j, *k)) for k in (C or [()])]) for j in B] for i in A])
        return [float(f"{np.exp(-x):.1e}") if x < 100 else 0. for x in masses(np.where(c > 0, -np.log(np.maximum(c, 1e-99)), 500.))]
    hu = [i for i in a["Hu-"] if np.abs(M.P[i] + M.w[0] - M.P[o["light H_u"]]).max() < 1e-6 and np.abs(M.k[i] - M.k[o["light H_u"]]).max() < 1e-6 and np.abs(M.h[i] - M.h[o["light H_u"]]).max() < 1e-6]
    out["up"] = spec(f("Q+", 1), f("u", 1), [(h,) for h in hu])
    P = M.P
    Qd = [int(i) for i in np.flatnonzero((np.abs(6 * P @ M.Y - 1) < .02) & (np.round(P @ M.w[0]) == -1) & (np.round(P @ M.c.T) == (1, 0)).all(1)) if odd[i]]
    hd = [int(i) for i in np.flatnonzero((np.abs(6 * P @ M.Y + 3) < .02) & (np.round(P @ M.w[0]) == 1) & (np.abs(P @ M.c.T) < .1).all(1)) if not odd[i]]
    Lm = [int(i) for i in np.flatnonzero((np.abs(6 * P @ M.Y + 3) < .02) & (np.round(P @ M.w[0]) == -1) & (np.abs(P @ M.c.T) < .1).all(1)) if odd[i]]
    Lp = [int(i) for i in np.flatnonzero((np.abs(6 * P @ M.Y + 3) < .02) & (np.round(P @ M.w[0]) == 1) & (np.abs(P @ M.c.T) < .1).all(1)) if odd[i]]
    for h in hd:
        out[f"H_d {h}"] = {"down": spec(Qd, f("d", 1), [(h,)]), "lepton": spec(Lm, f("e", 1), [(h,)]), "mu": float("{:.1e}".format(big((o["light H_u"], next(int(j) for j in np.flatnonzero((np.abs(P + M.w[0] - P[h]).max(1) < 1e-6) & (np.abs(M.k - M.k[h]).max(1) < 1e-6) & (np.abs(M.h - M.h[h]).max(1) < 1e-6)))))))}
    N = f("N", 1)
    out |= {"Majorana, smallest three": spec(N, N)[-3:], "odd neutral": len(N), "neutrino Dirac": spec(Lp, N, [(h,) for h in hu])}
    q, l, u, d, e = f("Q+", 1), Lm, f("u", 1), f("d", 1), f("e", 1)
    D, Db = f("d", 0), f("~d", 0)
    C = np.array([[big((x, y)) for y in Db] for x in D])
    out["even d pairs"] = spec(D, Db) if D else []
    direct = max([big((*t, k), True) for t in itertools.combinations_with_replacement(q, 3) for k in l] + [big((*t, i, j), True) for t in itertools.combinations_with_replacement(u, 2) for i in d for j in e])
    qq = np.array([max((big((*t, y), True) for t in itertools.combinations_with_replacement(q, 2)), default=0) for y in Db])
    ql = np.array([max((big((i, j, x), True) for i in q for j in l), default=0) for x in D])
    ue = np.array([max((big((i, j, y), True) for i in u for j in e), default=0) for y in Db])
    ud = np.array([max((big((i, j, x), True) for i in u for j in d), default=0) for x in D])
    I = np.zeros((len(Db), len(D)))
    if len(D):
        rng, w = np.random.default_rng(0), []
        for _ in range(50):                                            # random coefficients of order one: median of the inverse
            w.append(np.abs(np.linalg.pinv(np.maximum(C, 1e-6) * rng.normal(size=C.shape))))   # no term up to TOP values: 1e-6
        I = np.median(w, 0)
    x1, x2 = ((a[:, None] * I * b).max() if len(D) else 0. for a, b in ((qq, ql), (ue, ud)))
    five = float(max(x1, x2) / 1.94e17), float(direct * G0 / 5.27e17)
    out |= {"QQ~d, QLd (largest)": [float(f"{x.max():.1e}") if len(x) else 0. for x in (qq, ql)], "exchange QQQL, uude": [float(f"{x:.1e}") for x in (x1, x2)], "direct": direct}
    out["log10 m_S needed for 2.4e34 years with all mixings 1: exchange, direct"] = [round(float(np.log10(max(c * G0**2 / 16 / np.pi**2 / LIMIT, 1))), 1) for c in five]
    return out


if __name__ == "__main__":
    S, W = json.load(open(sys.argv[2])), {x["row"]: x for x in json.load(open(sys.argv[3]))}
    S = [o for o in S if o["error (free 1, 3, 10)"][2][0] <= float(sys.argv[4])]
    for o in S:
        o |= {"proton": measure(o, W[o["row"]], int(sys.argv[5]) if len(sys.argv) > 5 else 6)}
        p = o["proton"]
        print(o["V"], o["pass"], o["seed"], "error", [x[0] for x in o["error (free 1, 3, 10)"]], "share", o["top share, largest term of the top doublet"][0], p, flush=True)
        json.dump(S, open(sys.argv[1], "w"), separators=(",", ":"))
