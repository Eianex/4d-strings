# ruff: noqa: E501, E741
r"""Which one-loop masses can be exactly zero: rational relations between the universal constants  (task higgs-zero).

m^2(q) = sum of counts x constants.  `slopes`: 10 constants from 92 exact slopes (data/higgs_zero_slopes.json); `linear`: 14 from 40 exact fields (data/higgs_zero_fields.json, 34 nodes, 40 digits).
Both fits are over the rationals and the extra equations hold to 1e-48.  Then integer relations (PSLQ) between constants: the count of the vacuum vector p = 0 is always 1, so an exact zero needs
its constant `one` to be a rational combination of the others.
Run: python FILE check                (seconds: fits and relations from the data files)
     python FILE fields N OUT.json    (N strings of LIST with 34 nodes, about 8 s each; LIST = output of nosusy_e6_list.py as third argument)
"""
import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

DATA = Path(__file__).parents[1] / "data"
NAMES = ["one", "s", "k", "t", "m", "s_z", "k_z", "t_z", "m_z", "w01"]
mp.mp.dps = 50


def rational(x, den):
    f = sp.Rational(int(mp.nint(mp.mpf(x) * den)), den)
    assert abs(mp.mpf(f.p) / f.q - mp.mpf(x)) < 1e-8, x
    return f


def fit(M, y):
    """Pivot columns, constants, largest residual."""
    piv = M.rref()[1]
    P = M[:, list(piv)]
    row = list(P.T.rref()[1])
    I = P[row, :].inv()

    def f(a):
        return mp.mpf(a.p) / a.q
    c = [mp.fsum(f(I[i, j]) * y[row[j]] for j in range(len(row))) for i in range(len(piv))]
    res = max(abs(mp.fsum(f(P[i, j]) * c[j] for j in range(len(piv))) - y[i]) for i in range(len(y)))
    return piv, c, res


def slopes():
    r = json.loads((DATA / "higgs_zero_slopes.json").read_text())
    M = sp.Matrix([[rational(x, 18) for x in o["counts"]] for o in r])
    piv, c, res = fit(M, [mp.mpf(o["slope"]) for o in r])
    assert list(piv) == list(range(10))
    return dict(zip(NAMES, c, strict=True)), res, len(r)


def linear(plain=False):
    """Constants of the first moments (plain: only strings whose parent of class 0 has no tachyon).  Key 'sector|class|norm': sums over p with phase (class 1 = 1 and 2 together)."""
    r = json.loads((DATA / "higgs_zero_fields.json").read_text())
    r = [o for o in r if not (plain and o["t"])]
    keys = sorted({k for o in r for k in o["moments"]})
    M = sp.Matrix([[rational(o["moments"].get(k, "0"), 36) for k in keys] for o in r])
    piv, c, res = fit(M, [mp.mpf(o["linear"]) for o in r])
    return {keys[i]: x for i, x in zip(piv, c, strict=True)}, res, len(r)


def relation(x, height, digits):
    return mp.pslq(x, maxcoeff=height, maxsteps=10**6, tol=mp.mpf(10)**-digits)


def reduce(b):
    """Constants that are not a small rational combination of the previous ones."""
    base, rel = [], {}
    for k, x in b.items():
        if abs(x) < 1e-40:
            rel[k] = {}
            continue
        r = relation([x, *[b[q] for q in base]], 100, 40) if base else None
        if r and r[0]:
            rel[k] = {q: str(sp.Rational(-n, r[0])) for q, n in zip(base, r[1:], strict=True) if n}
        else:
            base.append(k)
    return base, rel


def check():
    S, r1, n1 = slopes()
    B, r2, n2 = linear()
    base, rel = reduce(B)
    out = {"slope constants": {k: mp.nstr(x, 42) for k, x in S.items()}, "slope equations": n1, "slope residual": mp.nstr(r1, 2), "linear constants": {k: mp.nstr(x, 42) for k, x in B.items()},
           "linear equations": n2, "linear residual": mp.nstr(r2, 2), "linear independent": base, "linear relations": rel}
    out["exact"] = {"w01 - 3 ln 3": mp.nstr(S["w01"] - 3 * mp.log(3), 2), "s + k + 12 ln 3": mp.nstr(S["s"] + S["k"] + 12 * mp.log(3), 2), "s_z + k_z - 18 ln 3": mp.nstr(S["s_z"] + S["k_z"] - 18 * mp.log(3), 2)}
    ind = [S[k] for k in ("one", "s", "t", "m", "s_z", "t_z", "m_z")] + [mp.log(3)]
    al = [*ind, mp.mpf(1), *[B[k] for k in base]]
    out["relations of height up to 30000 between the 8 slope constants"] = relation(ind, 30000, 44)
    out["number of constants with 1 and the linear ones"] = len(al)
    out["relations of height up to 300 between all"] = relation(al, 300, 44)
    F, r3, n3 = linear(True)
    few = reduce(F)[0]
    plain = [*(S[k] for k in ("one", "s", "s_z")), mp.log(3), mp.mpf(1), *(F[k] for k in few)]
    out["parent without tachyon (t = 0)"] = {"equations": n3, "residual": mp.nstr(r3, 2), "counts": len(F), "independent": {k: mp.nstr(F[k], 42) for k in few}, "constants in all": len(plain),
                                             "relations of height up to 30000": relation(plain, 30000, 44)}
    return out


def fields(n, listing, dest):
    import numpy as np
    from higgs_zero_series import Quad, lin, memo
    from nosusy_e6_engine import Left, states
    from nosusy_e6_masses import M6
    from nosusy_htypes_classes import parents
    from nosusy_htypes_flat import scalars
    L, Q, out = Left("E6E6E6A2A2"), Quad(34), []
    rng, al = np.random.default_rng(1), json.loads(Path(listing).read_text())["sm"]
    for i in rng.permutation(len(al)):
        V = tuple(al[i])
        if len(out) >= n:
            break
        if states(L, V, ("tachyon",))["tachyon"]:
            continue
        try:
            W, C, X, _ = scalars(L, V)
        except ValueError:
            continue
        if not (C == 0).any():
            continue
        M, W = M6(L, V), np.round(W[C == 0] * 18).astype(int)
        q = W[rng.integers(len(W))]
        memo.clear()
        out.append(record(V, q, *lin(Q, *(np.round(M.V[j] * 18).astype(int) for j in (0, 1)), q), len(parents(L, V, X)[0][0]["T"])))
        Path(dest).write_text(json.dumps(out))


def record(V, q, a, pol, t):
    assert abs(a.imag) < 1e-30
    o = {}
    for (rep, j, n), z in pol.items():
        k = f"{''.join(map(str, rep))}|{min(j, 1)}|{n}"
        x = mp.mpc(str(z.real), str(z.imag))
        o[k] = o.get(k, 0) + x
    # sectors (0, 1; ..) are odd in p.v: i sqrt3 x rational
    mom = {k: x.imag / mp.sqrt(3) if k[0] == "0" else x.real for k, x in o.items()}
    return {"V": [int(x) for x in V], "18 q": [int(x) for x in q], "t": int(t), "linear": mp.nstr(mp.mpf(str(a.real)), 48), "moments": {k: mp.nstr(x, 12) for k, x in mom.items() if abs(x) > 1e-20}}


if __name__ == "__main__":
    if sys.argv[1] == "check":
        r = check()
        (DATA / "higgs_zero_constants.json").write_text(json.dumps(r, indent=1) + "\n")
        print(json.dumps(r, indent=1))
    else:
        fields(int(sys.argv[2]), sys.argv[3], sys.argv[4])
