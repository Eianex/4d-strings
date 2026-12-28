# ruff: noqa: E501, E741
r"""Reserved observables of clean vacua as powers of the common size e of the vevs  (task asym-planes-2, part 7)

Every entry of every mass matrix is e^k with k = least number of vevs of the exact rule (asym_planes2_orders.py) and a fixed generic coefficient of size one: the exponents are the result, the coefficients are not computed.
Heavy partners are removed exactly (singular vectors in 60 digits); exponents come from e = 1e-3 against 1e-4.
Rule for the vacuum: largest clean support first (then the next ones, never the same support twice).
Run: python FILE SCAN.json PROTON.json OUT.json case kind kY [vacua per element [seconds]]
"""
import itertools
import json
import sys

import mpmath as mp
import numpy as np
from asym_planes2_flat import PATS, monomials, solve
from asym_planes2_orders import Orders
from asym_planes2_strings import NAME, String
from asym_planes_flat import flat

mp.mp.dps = 60


def coef(*k):
    v = 0.
    for j, x in enumerate(k):
        v += (j + 1.7) * 2.39996 * (x + 1)
    return mp.mpc(1 + .4 * np.cos(v), .4 * np.sin(1.3 * v))


def fields(st, a, chi=None, N=2, cl=None):
    return [(x[1], x[2], c) for x in st.get(a, []) if chi is None or (x[0] @ chi - cl) % N == 0 for c in range(3)]


def order_matrix(o, X, Y, extra=()):
    return np.array([[-9 if (k := o([x, y, *extra])) is None else k for y in Y] for x in X]).reshape(len(X), len(Y))


def num(K, e, tag):
    return mp.matrix([[coef(tag, i, j) * e**int(K[i, j]) if K[i, j] >= 0 else mp.mpf(0) for j in range(K.shape[1])] for i in range(K.shape[0])])


def svd(M):
    """Full singular value decomposition through the Hermitian problem (rows may be fewer than columns)."""
    H = M * M.H
    w, U = mp.eighe(H)
    i = sorted(range(len(w)), key=lambda k: -w[k])
    return [mp.sqrt(abs(w[k])) for k in i], mp.matrix([[U[r, k] for k in i] for r in range(U.rows)])


E1, E2 = mp.mpf(10)**-3, mp.mpf(10)**-4


def slope(f, a=E1, b=E2):
    x, y = f(a), f(b)
    return [None if min(p, q) < mp.mpf(10)**-26 else round(float((mp.log(p) - mp.log(q)) / mp.log(a / b)), 2) for p, q in zip(x, y, strict=True)]


def observables(s, chi, N, h, l, on, X, top=6):
    o = Orders([(X[k][1], X[k][2], a) for k, a in on], top)
    st, out = s.st, {}
    Hd, Hu = fields(st, "L or H_d", chi, N, h), fields(st, "H_u", chi, N, -h)
    K = {}
    for a in ("u", "d", "e"):
        if "~" + a in st:
            K[a] = order_matrix(o, fields(st, a), fields(st, "~" + a))
    K["mu"] = order_matrix(o, Hd, Hu)
    L, Lb = fields(st, "L or H_d", chi, N, l), fields(st, "H_u", chi, N, -l)
    if Lb:
        K["L"] = order_matrix(o, L, Lb)
    for a, k in K.items():
        def f(e, k=k):
            v, _ = svd(num(k, e, 1).T.conjugate() if k.shape[0] > k.shape[1] else num(k, e, 1))
            return v
        out["masses " + a] = slope(f)
    Q = fields(st, "Q")
    U, Dn = fields(st, "u"), fields(st, "d")
    YU = {b: order_matrix(o, Q, U, (H,)) for b, H in enumerate(Hu)}
    YD = {b: order_matrix(o, Q, Dn, (H,)) for b, H in enumerate(Hd)}
    out["least up, down"] = [min((int(x) for y in Y.values() for x in y.ravel() if x >= 0), default=None) for Y in (YU, YD)]

    def light(a, e):
        """Light combinations: columns orthogonal to the heavy ones."""
        n = len(U if a == "u" else Dn)
        if a not in K:
            return mp.eye(n)
        _, V = svd(num(K[a], e, 1))
        return V[:, K[a].shape[1]:].conjugate()                        # field u = sum over light of V* ...: orthogonal complement of the heavy rows

    def flavour(e):
        M = num(K["mu"], e, 1)
        _, A = svd(M)
        _, B = svd(M.T)
        hd, hu = A[:, A.cols - 1], B[:, B.cols - 1]
        res = []
        for a, Y, v in (("u", YU, hu), ("d", YD, hd)):
            n = len(U if a == "u" else Dn)
            S = mp.zeros(3, n)
            for b, y in Y.items():
                S += num(y, e, 5 + b) * mp.conj(v[b])
            res.append(svd(S * light(a, e)))
        (mu, Vu), (md, Vd) = res
        W = Vu.H * Vd
        def z(x):
            return abs(x) + mp.mpf(10)**-40
        return [z(mu[0]), z(mu[1]) / z(mu[0]), z(mu[2]) / z(mu[0]), z(md[0]), z(md[1]) / z(md[0]), z(md[2]) / z(md[0]), z(W[1, 0]), z(W[2, 0]), z(W[2, 1])]
    if len(Hd) and len(Hu) and len(Hd) == len(Hu):
        out["t, c/t, u/t, b, s/b, d/b, V_cb, V_ub, V_us"] = slope(flavour)
    p = []
    for a in (("Q", "Q", "Q", "L"), ("u", "u", "d", "e")):
        S = [{(tuple(np.round(f[0], 5) + 0.), *f[1:]): f for f in (L if b == "L" else fields(st, b))}.values() for b in a]
        S = [list(x)[:9] for x in S]
        v = [k for c in itertools.islice(itertools.product(*S), 0, 400) if (k := o(list(c))) is not None]
        p.append(min(v) if v else None)
    out["least QQQL, uude (first 400 choices, not complete)"] = p
    return out


def fterms(s, X, on, top=7):
    """Least number of vevs of dW/dX over all neutral fields: the first order at which F = 0 is not automatic."""
    o = Orders([(X[k][1], X[k][2], a) for k, a in on], top)
    v = [o([(x[1], x[2], a)]) for x in X for a in range(3)]
    v = [k for k in v if k is not None]
    return {str(k): v.count(k) for k in sorted(set(v))}


if __name__ == "__main__":
    scan, pro = (json.loads(open(f).read()) for f in sys.argv[1:3])
    case, kind, kY = sys.argv[4], int(sys.argv[5]), float(sys.argv[6])
    many = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    sec = float(sys.argv[8]) if len(sys.argv) > 8 else 30
    res = []
    for p in pro:
        if p["case"] != case or p["kind"] != kind or abs(p["kY"] - kY) > .01:
            continue
        s = String(case, scan[case][kind]["x"], p["w"])
        X = s.st["N"]
        for a, v in p["patterns"].items():
            if not v["best"] or v["best"][0]:
                continue
            chi, (N, h, l) = np.array(v["best"][2]), next(z for k, z in PATS.items() if a.startswith(k))
            ok = {id(x) for x in s.N if x[0] @ chi % N == 0}
            live = [i for i, x in enumerate(X) if id(x) in ok]
            yes, sup = flat(np.array([X[i][1] for i in live]), s.A)
            if not yes:
                continue
            live = [live[i] for i in sup]
            m, seen = monomials(X, live), []
            for _ in range(many):
                pos = {k: i for i, k in enumerate(live)}
                st, on = solve(X, live, m, s.A, sec, forbid=[{3 * pos[k] + c for k, c in t} for t in seen])
                if not on:
                    print("no clean support", case, kind, a, st, flush=True)
                    break
                seen.append(on)
                line = {"case": case, "kind": kind, "kY": p["kY"], "w": p["w"], "pattern": a, "delta": chi.tolist(), "on": on, "sectors": "".join(sorted(NAME[X[k][2]][-1] for k, _ in on)), "rank": int(np.linalg.matrix_rank(np.array([X[k][1] for k, _ in on]), tol=1e-6)), "status": st, "F-terms": fterms(s, X, on), **observables(s, chi, N, h, l, on, X)}
                res.append(line)
                print(json.dumps({k: x for k, x in line.items() if k not in ("w", "delta", "on")}), flush=True)
                with open(sys.argv[3], "w") as fh:
                    json.dump(res, fh)
