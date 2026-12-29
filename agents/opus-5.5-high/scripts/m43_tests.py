# ruff: noqa: E501, E741
r"""M43 on the set of values that passes the proton and the forces: up, down, lepton and neutrino masses, mu, colour, lightest state of charge +-1/2  (task m43-proton, step 2)

ORDERS: least number of values of every Yukawa entry for both even Higgs pairs (170 / 184 with 48 / 205), every even neutral field allowed except 367 (it makes the top doublet heavy), up to six values.
UP: with the light H_u of the cubic top the 2 x 2 block of (Q163, Q164) x (u129, u130) is [[a, 1], [1, b]] in units of g; the ratio of its two singular values is found for the largest a and b that D = 0 allows (coefficients 1, all terms added).
On the SET: largest term of every entry, singular values by differences of the best assignments; seesaw with random coefficients (fixed seeds), sizes only.
Run: python FILE OUT.json WINDOW.json SETS.json INDEX
"""
import json
import sys

import numpy as np
from guarded_build_sets import G0, Fields
from guarded_build_sizes import C0, LO, flat
from m32_forces import bare, top
from m33_masses import masses
from m33_orders import Terms
from m43_proton import String
from scipy.optimize import linprog


def lists(S):
    P, M = S.M.P, S.M
    n, w, q = (np.abs(P @ M.c.T) < .1).all(1), np.round(P @ M.w[0]), 6 * P @ M.Y
    c = (np.round(P @ M.c.T) == (1, 0)).all(1)
    g = lambda m, o: [int(i) for i in np.flatnonzero(m) if S.odd[i] == o]   # noqa: E731
    return {"Qu": g(c & (np.abs(q - 1) < .02) & (w == 1), 1), "Qd": g(c & (np.abs(q - 1) < .02) & (w == -1), 1), "u": S.f("u", 1), "d": S.f("d", 1), "e": S.f("e", 1), "L-": g(n & (np.abs(q + 3) < .02) & (w == -1), 1),
            "nu": g(n & (np.abs(q + 3) < .02) & (w == 1), 1), "N": S.f("N", 1), "Hu": g(n & (np.abs(q - 3) < .02) & (w == -1), 0), "Hd": g(n & (np.abs(q + 3) < .02) & (w == 1), 0), "Hu+": g(n & (np.abs(q - 3) < .02) & (w == 1), 0), "Hd-": g(n & (np.abs(q + 3) < .02) & (w == -1), 0)}


def orders(T, A, B, h=None):
    out = []
    for i in A:
        v = []
        for j in B:
            c = T.coupled((i, j) if h is None else (i, j, h))
            v.append([min(c), len(c[min(c)])] if c else None)
        out.append(v)
    return out


def relation(S, X=None, ms=(1e9, 1e10, 3e10)):
    """colour-24, section 2: for values with independent charges, D = 0 and equal anomalies fix mu from k_Y and m_S.  Here: the anomalies of M43, the mu it asks, and the number of free scales (values minus rank of their charges)."""
    M, y, P = S.M, S.M.P @ S.M.Y, S.M.P
    a, sm = np.round(P @ M.c.T).astype(int), np.vstack([M.c, M.w])
    o = np.eye(P.shape[1]) - np.linalg.pinv(sm) @ sm
    s3, s2, sy, A = (P[(a == (1, 0)).all(1)].sum(0) + P[(a == (-1, 0)).all(1)].sum(0)) @ o, P[np.round(P @ M.w[0]) == 1].sum(0) @ o, (2 * y[:, None]**2 * P).sum(0) @ o, P.sum(0) @ o / 12
    out = {"anomalies: largest |S3 - A|, |S2 - A|, |SY - k_Y A|, |A|": [float(np.abs(v).max()) for v in (s3 - A, s2 - A, sy - S.kY * A, A)], "mu asked, GeV": {}}
    L = {k: np.log(1 / v) / 2 / np.pi for k, v in {"u": 2.1e-9, "d": 4.32e-9, "e": 1.68e-8}.items()}   # products of Yukawas, tan beta = 10, as in colour24_identity.py
    for m in ms:
        b = bare(20., m)
        l = ((1 + S.kY) * (L["u"] + L["d"]) - 8 / 3 * L["u"] - 2 / 3 * L["d"] - 2 * L["e"] - b[1] - b[0] + (1 + S.kY) * b[2]) / 3 / (S.kY - 1)
        out["mu asked, GeV"][f"{m:.0e}"] = float(f"{top(20.) * np.exp(-2 * np.pi * l):.1e}")
    for nm, on in (("all allowed", [i for i in S.s.on if i not in S.kill]), *((("the set", sorted(X)),) if X else ())):
        out[f"{nm}: values, rank of the charges"] = [len(on), int(np.linalg.matrix_rank(P[on], tol=1e-6))]
    return out


def largest_block(S, on, T, A, B, h, seeds=12):
    """Largest geometric mean of a and b, all terms with coefficient 1 added, over D = 0: chain of linear programmes from random corners."""
    at, M, n = {f: k for k, f in enumerate(on)}, S.M, len(on)
    E = []
    for i, j in ((A[0], B[0]), (A[1], B[1])):
        m = [t for l in T.coupled((i, j, h)).values() for t in l]
        N = np.zeros((len(m), n))
        for k, t in enumerate(m):
            for f in t:
                N[k, at[f]] += 1
        E.append(N)
    F, P = flat(M, on), M.P[on]
    eq, rh = F @ P.T, -F @ M.P.sum(0) / 12

    def val(X):
        s = [np.exp(N @ (C0 + .5 * np.log(X))) for N in E]
        return [float(x.sum()) for x in s], [(x @ N) / x.sum() * .5 for x, N in zip(s, E, strict=True)]
    best = (0, None)
    for seed in range(seeds):
        r = np.random.default_rng(seed)
        X = sum(linprog(r.normal(size=n), A_eq=eq, b_eq=rh, bounds=[(LO, 6)] * n).x for _ in range(4)) / 4
        X = np.clip(X, LO, 6)
        rad = .8
        for _ in range(80):
            (a, b), (ga, gb) = val(X)
            z = linprog(-(ga + gb), A_eq=eq * X, b_eq=rh - eq @ X, bounds=[(max(-rad, LO / q - 1), min(rad, 6 / q - 1)) for q in X])
            if z.status:
                break
            Y = np.clip(X * (1 + z.x), LO, 6)
            c = val(Y)[0]
            if c[0] * c[1] > a * b * (1 + 1e-6):
                X = Y
            else:
                rad /= 2
                if rad < .01:
                    break
        a, b = val(X)[0]
        if a * b > best[0]:
            best = (a * b, (a, b), dict(zip(on, X.tolist(), strict=True)))
    a, b = best[1]
    s = np.linalg.svd(np.array([[a, 1], [1, b]]), compute_uv=False)
    return {"a": a, "b": b, "singular values, signs +": s.tolist(), "ratio": float(s[1] / s[0]), "X": {int(k): round(v, 3) for k, v in best[2].items() if v > .01}}


if __name__ == "__main__":
    S = String(sys.argv[2])
    on, L = [i for i in S.s.on if i not in S.kill], lists(S)
    T, out = Terms(Fields(S.M, S.odd), on, 6), {"fields": {k: v for k, v in L.items() if k != "N"}, "orders [least, number of terms]": {}}
    O = out["orders [least, number of terms]"]
    for h in L["Hu"]:
        O[f"up, H_u {h}"] = orders(T, L["Qu"], L["u"], h)
    for h in L["Hd"]:
        O[f"down, H_d {h}"], O[f"lepton, H_d {h}"] = orders(T, L["Qd"], L["d"], h), orders(T, L["L-"], L["e"], h)
    O["doublet masses H_u+ x H_d-"] = orders(T, L["Hu+"], L["Hd-"])
    O["odd d x ~d"] = orders(T, L["d"], S.f("~d", 1))
    for k, v in O.items():
        print(k, v, flush=True)
    out["largest a b"] = largest_block(S, on, T, L["Qu"][1:], L["u"][:2], L["Hu"][0])
    print("largest a, b", out["largest a b"], flush=True)
    if len(sys.argv) > 3:
        o = json.load(open(sys.argv[3]))[int(sys.argv[4])]
        X = {int(k): v for k, v in o["X"].items() if v > 1e-7}
        T, size = Terms(Fields(S.M, S.odd), sorted(X), 6 if len(X) < 60 else 5), {f: np.exp(C0) * x**.5 for f, x in X.items()}

        def big(*F):
            return max((float(np.prod([size[i] for i in m])) for l in T.coupled(F).values() for m in l), default=0.)

        def table(A, B, h=()):
            return np.array([[big(i, j, *h) for j in B] for i in A]) * (1 if h else np.exp(-C0))   # a mass has no factor 0.317 g for its first value

        def spec(c):
            return [float(f"{np.exp(-x):.1e}") if x < 100 else 0. for x in masses(np.where(c > 0, -np.log(np.maximum(c, 1e-99)), 500.))]
        q = out["on the set"] = {"values": X, "log10 m_S": o["log10 m_S"], "error (free 1, 3, 10)": o["error (free 1, 3, 10)"]}
        for h in L["Hu"]:
            q[f"up, H_u {h}"] = spec(table(L["Qu"], L["u"], (h,)))
        hm = table(L["Hu+"], L["Hd-"])
        q["doublet masses"] = hm.tolist()
        for h in L["Hd"]:
            q[f"down, H_d {h}"] = spec(table(L["Qd"], L["d"], (h,)))
            q[f"lepton, H_d {h}"] = spec(table(L["L-"], L["e"], (h,)))
        MN, Dn = table(L["N"], L["N"]), table(L["nu"], L["N"], (L["Hu"][0],))
        q["Majorana"] = spec(MN)
        g2 = G0**2
        q["relation"] = relation(S, {k: v for k, v in X.items() if v > 1e-6})
        r, nu = np.random.default_rng(0), []
        for _ in range(40):
            c = r.normal(size=MN.shape)
            m = MN * (c + c.T) / 2**.5
            d = Dn * r.normal(size=Dn.shape)
            k = np.abs(m).max(0) > 0
            w = d[:, k] @ np.linalg.pinv(m[np.ix_(k, k)], rcond=1e-14) @ d[:, k].T
            nu.append(np.sort(np.linalg.svd(w, compute_uv=False))[::-1])
        q["neutrino Dirac"] = spec(Dn)
        q["light neutrino masses, eV (median of 40 draws, sizes only)"] = [float(f"{x:.1e}") for x in np.median(nu, 0) * 174.**2 / 1.94e17 * 1e9]
        q["odd neutral fields without any Majorana term"] = int((np.abs(MN).max(0) == 0).sum())
        q["lightest pairs in GeV"] = {k: min((x for x in v if x), default=None) and float(f"{min(x for x in v if x) * 1.94e17 * g2:.1e}") for k, v in o["masses"].items()}
        for k, v in q.items():
            if k != "values":
                print(k, v, flush=True)
    json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"), default=lambda x: x.item() if hasattr(x, "item") else x)
