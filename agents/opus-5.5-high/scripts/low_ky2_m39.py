# ruff: noqa: E501, E741
r"""M39 (V = (29,1,289,338,17), k_Y = 7/5): what happens when a right-handed sneutrino takes a value of order m_S, and proton decay by exchange of the extra d pairs  (task low-ky-2, step 1)

Even fields on: the 28-field set with X >= 2 of low_ky_m39.json, each with its own size .56 sqrt(X/6).  Orders by the fine rule (Terms, up to 3 values).
Sizes: an allowed term is c g s1 s2 ...; c = random sign times a factor between 1/3 and 3 (200 draws, fixed seed): only the median and the smallest flavour choice are reported.
Proton: Gamma = m_p / (32 pi) A^2 W^2 |C|^2 with A = 2.5, W = 0.13 GeV^2 and lifetime > 2.4e34 years: |C| < 3.0e-32 GeV^-2; same figure used for all channels (within a factor of a few).
Run: python low_ky2_m39.py ../data/low_ky_m39.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import low_ky_orders as LO
import numpy as np
from low_ky_bl import BL, matter_u1
from low_ky_m39 import sized
from low_ky_orders import Light, miss
from m33_orders import Terms
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

LIMIT, X0 = 3.0e-32, 28.                                               # GeV^-2; 1/alpha at the string scale
G = (4 * np.pi / X0)**.5
UNIT, MSTR = 1.94e17 * G**2, 5.27e17 * G


def limit(years=2.4e34, W=.13, A=2.5):
    return float((6.582e-25 / (years * 3.156e7) * 32 * np.pi / .938 / (A * W)**2)**.5)


def spread(O, ms, mf, free=10., kY=7 / 5):
    """Miss of the forces with scalars at ms and gauginos and higgsinos at mf < ms: (least error, 1/alpha).  O = low_ky_m39.sized()."""
    old = LO.bare
    LO.bare = lambda x, m: old(x, m) - np.array([2 / 3, 2., 2.]) * np.log(m / mf) / 2 / np.pi
    try:
        return miss(kY, O, .56, ms, free)
    finally:
        LO.bare = old


if __name__ == "__main__":
    D = json.load(open(sys.argv[1]))
    r = D["result"]
    M = model("a5", D | {"kY": 1.4, "y": np.array(D["y"]), "V": tuple(D["V"])})
    _, X, _ = parities(M)
    odd, a, P = (X @ np.array(r["z"]) % 2).astype(bool), M.at, M.P
    S = {int(k): .56 * (x / 6)**.5 for k, x in r["set, most, X > 2, fields"]["X"].items()}
    on = sorted(S)
    k, _ = matter_u1(Even(M, odd, []).prepare())
    I = np.concatenate([a[n][odd[a[n]]] for n in BL])
    b = np.concatenate([np.full(int(odd[a[n]].sum()), x) for n, x in BL.items()])
    s, *_ = np.linalg.lstsq(np.c_[P[I] @ k.T, P[I] @ M.Y], b, rcond=None)
    bl = P @ k.T @ s[:-1] + P @ M.Y * s[-1]
    assert np.abs(bl[I] - b).max() < 1e-6 and np.abs(bl[on]).max() < 1e-6
    T = Terms(Light(M), on, 3)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    No = f("N")
    out = {"B - L of the odd neutral fields": {f"{x:g}": n for x, n in Counter(np.round(bl[No], 3).tolist()).items()}, "limit on |C| (GeV^-2)": limit()}
    Np, Nm = [i for i in No if bl[i] > 0], [i for i in No if bl[i] < 0]
    Q, u, d, e, L = (f(n) for n in ("Q+", "u", "d", "e", "L-"))
    De, Dm, H = f("d", False), f("~d", False), 82

    def tensor(*K, extra=()):
        """Largest size of the allowed term of every combination (0: none up to 3 values), and its order (9: none)."""
        A, O = np.zeros([len(k) for k in K]), np.full([len(k) for k in K], 9)
        for i in itertools.product(*[range(len(k)) for k in K]):
            F = [k[j] for k, j in zip(K, i, strict=True)] + list(extra)
            for n, ms in T.coupled(F, lo=max(0, 3 - len(F)), singlet=True).items():
                A[i], O[i] = max(A[i], *[np.prod([S[x] for x in m]) for m in ms], 0), min(O[i], n)
        return A, O
    size = {}
    size["mass D ~D"] = tensor(De, Dm)
    for n, K in {"Q Q ~D": (Q, Q, Dm), "Q L D": (Q, L, De), "u e ~D": (u, e, Dm), "u d D": (u, d, De), "d N ~D": (d, Np, Dm), "Q L d N": (Q, L, d, Np), "L L e N": (L, L, e, Np), "u d d N": (u, d, d, Np), "N N mirrors": (Np, Nm)}.items():
        size[n] = tensor(*K)
    yn, on_ = tensor(L, Np, extra=(H,))
    size["L N H_u"] = yn, on_
    out["terms by order (9: none up to 3)"] = {n: {str(x): c for x, c in sorted(Counter(o.ravel().tolist()).items())} for n, (_, o) in size.items()}
    out["neutrino Yukawa orders (rows L, columns N of B - L = 1)"] = {"N": Np, "L": L, "orders": on_.tolist()}
    for h in f("Hu-", False):
        if h != H:
            out[f"same with H_u {h}"] = tensor(L, Np, extra=(h,))[1].tolist()
    rng = np.random.default_rng(1)
    co = lambda x: x * rng.choice([-1, 1], x.shape) * np.exp(rng.uniform(-np.log(3), np.log(3), x.shape))   # noqa: E731
    draws = {n: [] for n in ("QQQL", "uude", "sneutrino", "Dirac")}
    for _ in range(200):
        z = {n: co(v[0]) for n, v in size.items()}
        m = UNIT * z["mass D ~D"]
        m = m + UNIT * .56**4 * co(size["mass D ~D"][1] == 9.)            # not found up to 3 values: taken at order 4
        inv = np.linalg.inv(m)                                         # ~D (rows) x D (columns)
        nn = z["N N mirrors"] + .56**4 * co(size["N N mirrors"][1] == 9.)
        light = np.linalg.svd(nn.T)[2][len(Nm):]                        # the net three N: no mass from even values
        draws["Dirac"].append(174 * G * np.linalg.svd(z["L N H_u"] @ light.T)[1])
        qq = z["Q Q ~D"] + z["Q Q ~D"].transpose(1, 0, 2)
        C1 = G**2 * np.einsum("ijc,cd,kld->ijkl", qq, inv, z["Q L D"])
        C2 = G**2 * np.einsum("iec,cd,jkd->iejk", z["u e ~D"], inv, z["u d D"])
        # light quarks: the two fields and the lepton that make decay slowest, one coefficient for each channel; every neutrino counts
        draws["QQQL"].append(min(max(np.abs(C1[i, j, k]).max() for i, j, k in itertools.product(p, p, p) if not i == j == k) for p in itertools.combinations(range(3), 2)))   # three equal Q vanish by colour
        draws["uude"].append(min(np.abs(C2[i, x, j]).max() for i in range(3) for x in range(3) for j in range(3)))
        # sneutrino: every N alone, value v = m_S; |C| = l' l'' / m_S^2 with l = v (direct / M + exchange)
        ex2 = G**2 * np.einsum("ijd,cd,knc->ijkn", z["u d D"], inv, z["d N ~D"])
        ex1 = G**2 * np.einsum("ild,cd,knc->ilkn", z["Q L D"], inv, z["d N ~D"])
        l2, l1 = np.abs(z["u d d N"] * G / MSTR + ex2), np.abs(z["Q L d N"] * G / MSTR + ex1)
        draws["sneutrino"].append([l1[..., n].max() * l2[..., n].max() for n in range(len(Np))])
    q = {n: np.median(np.array(v), 0) for n, v in draws.items()}
    loop = 1 / X0 / 4 / np.pi
    out["dimension-5 strength 1/M (GeV^-1), slowest flavour choice, median"] = {n: float(f"{q[n]:.2g}") for n in ("QQQL", "uude")}
    out["least m_S (GeV) for the QQQL exchange (gauginos at m_S, loop alpha/4 pi)"] = float(f"{q['QQQL'] * loop / LIMIT:.2g}")
    out["spread of that m_S, 5 to 95 per cent of the draws"] = [float(f"{x * loop / LIMIT:.2g}") for x in np.quantile(draws["QQQL"], [.05, .95])]
    out["sneutrino value = m_S: |C| (GeV^-2), fastest flavours, for every N"] = {str(n): float(f"{x:.2g}") for n, x in zip(Np, q["sneutrino"], strict=True)}
    out["lifetime / limit"] = {str(n): float(f"{(LIMIT / max(x, 1e-99))**2:.2g}") for n, x in zip(Np, q["sneutrino"], strict=True)}
    out["neutrino Dirac masses with the net three N, H_u 82 (GeV), median"] = [float(f"{x:.2g}") for x in q["Dirac"]]
    out["Majorana mass at most m_S^2 / M (GeV), m_S = 1e5, 1e7"] = [float(f"{x * x / MSTR:.2g}") for x in (1e5, 1e7)]
    O = sized(M, odd, {int(k): x for k, x in r["set, most, X > 2, fields"]["X"].items()}, Even(M, odd, []).prepare())
    out["forces, scalars at m_S, gauginos and higgsinos at m_f: [miss, 1/alpha], factor 10 and 3"] = {f"{ms:.0e}, {mf:.0e}": [spread(O, ms, mf, x) for x in (10., 3.)] for ms, mf in ((1e7, 1e7), (1e7, 3e3), (3e7, 3e3), (1e8, 3e3), (1e8, 3e4), (1e9, 3e3), (1e9, 1e6), (1e10, 3e3))}
    for a_, b_ in out.items():
        print(a_, ":", b_, flush=True)
    json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
