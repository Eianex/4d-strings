# ruff: noqa: E501, E741
r"""Forces with light gauginos and proton decay through extra d pairs, for strings whose matter parity allows Majorana masses  (task low-ky-2, step 3)

Masses by order as in low_ky_orders.py (every even neutral field that D = 0 lets on, common size .56, factor FREE).  Scalars at m_S, gauginos and higgsinos at m_f (low_ky2_split.py).
QQQL by exchange of the extra d pairs: 1/M = g^2 sum (Q Q ~D) (mass)^-1 (Q L D), sizes .56^n, 100 draws of signs and factors 1/3 to 3, slowest pair of light Q fields; least m_S^2 / m_f from |C| < 3e-32 GeV^-2 (low_ky2_m39.py).
'order 3 or less only': terms with four or more values are not seen; then the number is an upper bound of the lifetime problem at this order, not a protection.
Run: python low_ky2_base.py forces_filter.json OUT.json
"""
import itertools
import json
import sys

import numpy as np
from low_ky2_m39 import LIMIT, UNIT, X0, G
from low_ky2_split import miss
from low_ky_orders import Light, orders
from m33_orders import Terms
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

CASES = ((1e9, 1e9), (1e8, 3e3), (1e9, 3e3), (1e10, 3e3), (1e10, 1e6))


def exchange(M, odd, on, s=.56, draws=100):
    a, T = M.at, Terms(Light(M), on, 3)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    Q, L, De, Dm = f("Q+"), f("L-"), f("d", False), f("~d", False)
    if not De or not Dm:
        return None

    def table(*K):
        O = np.full([len(k) for k in K], 99)
        for i in itertools.product(*[range(len(k)) for k in K]):
            t = T.least([k[j] for k, j in zip(K, i, strict=True)], singlet=True, lo=0)
            O[i] = 99 if t is None else t
        return O
    qq, ql, m = table(Q, Q, Dm), table(Q, L, De), table(De, Dm)
    rng, out = np.random.default_rng(1), []
    co = lambda O: np.where(O < 99, s**np.minimum(O, 20.), 0) * rng.choice([-1, 1], O.shape) * np.exp(rng.uniform(-np.log(3), np.log(3), O.shape))   # noqa: E731
    for _ in range(draws):
        A = co(qq)
        A = A + A.transpose(1, 0, 2)
        C = G**2 * np.einsum("ijc,cd,kld->ijkl", A, np.linalg.pinv(UNIT * co(np.where(m == 99, 4, m))), co(ql))
        out.append(min(max(np.abs(C[i, j, k]).max() for i, j, k in itertools.product(p, p, p) if not i == j == k) for p in itertools.combinations(range(len(Q)), 2)))
    return {"orders QQ~D": sorted(set(qq.ravel().tolist()) - {99}), "QLD": sorted(set(ql.ravel().tolist()) - {99}), "D~D": sorted(set(m.ravel().tolist()) - {99}), "1/M (GeV^-1)": float(f"{np.median(out):.2g}"), "least m_S^2 / m_f (GeV)": float(f"{np.median(out) / X0 / 4 / np.pi / LIMIT:.2g}")}


if __name__ == "__main__":
    res = []
    for o in json.load(open(sys.argv[1]))["pass both"]:
        if o["list"] not in ("d4", "a5"):
            continue
        M = model(o["list"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        _, X, _ = parities(M)
        m = o["models"][0]
        odd = (X @ np.array(m["z"]) % 2).astype(bool)
        v = Even(M, odd, []).prepare()
        on = [f for k in v.i for f in v.kinds[k]]
        O = orders(M, odd, on)
        r = {"V": o["V"], "k_Y": o["kY"], "Majorana": m["neutrinos"], "ranks": m["ranks"], "orders": {k: {str(j): n.count(j) for j in sorted(set(n))} for k, (_, _, n) in O.items() if n},
             "miss factor 10, 3": {f"{ms:.0e}, {mf:.0e}": [miss(o["kY"], O, ms, mf, f)[0] for f in (10., 3.)] for ms, mf in CASES}, "QQQL exchange": exchange(M, odd, on)}
        res.append(r)
        print(r, flush=True)
        json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))
