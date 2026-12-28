# ruff: noqa: E501, E741
r"""Exact zeros in the stored list: masses of all scalars at the origin and in the vacua where fields turn on  (task higgs-zero).

`second`: counts that multiply the 10 slope constants for one scalar q (vectors weighted with (p.q)^2).   m^2 smooth = second.constants + q.X (higgs_zero_series.lin).
`refit`: the 24 counting coefficients of nosusy_htypes_mass (data/higgs_zero_counting.json) from such exact masses; it replaces nosusy_htypes_coef.json, which was fitted to six integrals.
`origin`: masses of every scalar of the strings with the Standard Model group (LIST), doublets marked with SCAN.   `vacua`: effective masses m^2 + w.D where the lowest point is at finite distance.
Run: python FILE refit FIELDS.json OUT.json | origin LIST.json SCAN.json OUT.pkl (36 min) | summary OUT.pkl | vacua FLAT.json SCAN.json OUT.json
     FIELDS = [[V, 18 q, linear part], ..]; LIST, SCAN, FLAT as in reports/nosusy-htypes.md, section 11
"""
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_masses import M6, fi
from nosusy_e6_vacuum import lowest
from nosusy_half_order3 import gens, solutions
from nosusy_htypes_classes import Vectors, parents, whole
from nosusy_htypes_flat import Mass, low, scalars
from nosusy_htypes_mass import matrix, table

DATA = Path(__file__).parents[1] / "data"
COEF = DATA / "higgs_zero_counting.json"


def slope_constants():
    d = json.loads((DATA / "higgs_zero_constants.json").read_text())["slope constants"]
    return np.array([float(d[k]) for k in ("one", "s", "k", "t", "m", "s_z", "k_z", "t_z", "m_z", "w01")])


def second(L, V, q, X=None):
    ps, d = parents(L, V, X or Vectors(L, V))
    p = ps[0]
    a, b = 1 - 2 * ~whole(p["inner"] @ d), 1 - 2 * ~whole(p["outer"] @ d)

    def z(x):
        return (x @ q)**2
    return np.array([1, p["sign"].sum() / 2, len(p["K"]) / 2, len(p["T"]), len(p["m"]) / 2, p["sign"] @ z(p["S"]) / 2, z(p["K"]).sum() / 2, z(p["T"]).sum(), z(p["m"]).sum() / 2,
                     a @ z(p["inner"]) + 2 * (b @ z(p["outer"]))])


def refit(L, rows):
    C, A, y = slope_constants(), [], []
    for V, q, x in rows:
        X, q = Vectors(L, tuple(V)), np.array(q) / 18
        k, M = matrix(table(X), 0, q[None])
        A.append(dict(zip(k, M[0], strict=True)))
        y.append(second(L, tuple(V), q, X) @ C + float(x))
    keys = sorted({k for a in A for k in a})
    B = np.array([[1., *[a.get(k, 0) for k in keys]] for a in A])
    c, _, r, _ = np.linalg.lstsq(B, np.array(y), rcond=1e-9)
    print("equations", len(y), "rank", r, "largest residual", np.abs(B @ c - y).max())
    return {"keys": ["one", *map(str, keys)], "coef": c.tolist(), "span": np.linalg.svd(B, full_matrices=False)[2][:r].tolist()}


def masses(L, V, mass):
    """(weights, class, m^2 with the pole part, M.massless())."""
    W, C, X, _ = scalars(L, V)
    T, m = table(X), np.zeros(len(W))
    for i in range(4):
        if (C == i).any():
            m[C == i], known = mass(T, i, W[C == i])
            assert known.all(), V
    st = M6(L, V).massless()
    return W, C, m + W @ fi(st), st


def higgs(W, st, sols, on=None):
    """Scalars with the charges of a Higgs doublet for one of the hypercharges; with `on`: only those that leave the Standard Model unbroken."""
    h = np.zeros(len(W), bool)
    for q in sols:
        cc, a, Y = gens(st, *q)
        if on is None or not len(on) or np.abs(on @ np.vstack([cc, a, Y]).T).max() < 1e-3:
            h |= (np.abs(W @ cc.T).max(1) < 1e-3) & (np.abs(np.abs(W @ a) - 1) < 1e-3) & (np.abs(np.abs(W @ Y) - .5) < 1e-3)
    return h


def origin(L, mass, lst, scan):
    out = []
    for n, V in enumerate(lst):
        if n % 1000 == 0:
            print(n, len(out), flush=True)
        if states(L, V, ("tachyon",))["tachyon"]:
            continue
        try:
            X = Vectors(L, V)
            if (X.get(0, 1, 0.)[1] == 0).any():                          # supersymmetric
                continue
            W, _, m, st = masses(L, V, mass)
        except (ValueError, IndexError):                                 # no scalar at all, or no left turn
            out.append((V, 0, [], []))
            continue
        h = higgs(W, st, solutions(scan[V])) if V in scan else np.zeros(len(W), bool)
        out.append((V, len(W), sorted({round(float(x), 9) for x in m}), sorted({round(float(x), 9) for x in m[h]})))
    return out


def summary(out):
    a, d = np.array([x for o in out for x in o[2]]), [(abs(x), x, o[0]) for o in out for x in o[3]]
    return {"strings": len(out), "scalar weights": sum(o[1] for o in out), "different masses, string by string": len(a), "negative": int((a < 0).sum()), "smallest |m^2|": sorted(np.abs(a).tolist())[:5],
            "exact zeros": int((np.abs(a) < 1e-8).sum()), "strings with every scalar positive": sum(bool(o[2]) and o[2][0] > 0 for o in out), "doublets": len(d), "strings with doublets": sum(bool(o[3]) for o in out),
            "negative doublets": sum(x[1] < 0 for x in d), "smallest doublets": [[x[1], list(x[2])] for x in sorted(d)[:8]], "quartiles of the doublets": np.percentile([x[0] for x in d], [25, 50, 75]).round(2).tolist()}


def settle(W, m):
    """(fields on, effective masses m + W.D) at the lowest point of m.t + |W^T t|^2 / 2, solved exactly on the set of fields that are on."""
    t = lowest(W, m)
    on, G = t > 1e-3, W @ W.T
    for _ in range(8):
        x = np.linalg.lstsq(G[np.ix_(on, on)], -m[on], rcond=1e-9)[0] if on.any() else np.zeros(0)
        e = m + G[:, on] @ x
        if np.abs(e[on]).max(initial=0) < 1e-8 and e.min() > -1e-8:
            return on, e, True
        on = on | (e < -1e-8)
    return on, e, False


def vacua(L, mass, flat, scan):
    out, c = [], Counter()
    for o in flat:
        V = tuple(o["V"])
        if not o["sm"] or not o["known"] or (o["all"] is not None and o["all"] < -2):
            continue
        if not o["scalars"]:
            c["no scalars"] += 1
            continue
        W, _, m, st = masses(L, V, mass)
        s = low(m, W)
        if s is not None and s[0] < 0:
            c["falls"] += 1
            continue
        on, e, ok = settle(W, m)
        G, z = W @ W.T, ~on & (np.abs(e) < 1e-8)
        near = (np.abs(G[:, on] - 1) < 1e-6).any(1) if on.any() else np.zeros(len(W), bool)
        sols = solutions(scan[V]) if V in scan else []
        h = higgs(W, st, sols, W[on])
        rest = np.abs(e[~on & ~z])
        out.append({"V": list(V), "solved": ok, "on": int(on.sum()), "zeros": int(z.sum()), "zeros without a gauge partner that is on": int((z & ~near).sum()), "smallest other": float(rest.min()) if len(rest) else None,
                    "families": bool(sols), "doublets, Standard Model unbroken": sorted({round(float(x), 8) for x in e[h]})})
        c["every flat direction rises"] += 1
    return {"count": dict(c), "vacua": out}


if __name__ == "__main__":
    L, what = Left("E6E6E6A2A2"), sys.argv[1]

    def read(p):
        return json.loads(Path(p).read_text())
    if what == "refit":
        Path(sys.argv[3]).write_text(json.dumps(refit(L, read(sys.argv[2]))))
    elif what == "summary":
        print(json.dumps(summary(pickle.loads(Path(sys.argv[2]).read_bytes())), indent=1))
    else:
        scan = {tuple(o["V"]): o for o in read(sys.argv[3])}
        if what == "origin":
            Path(sys.argv[4]).write_bytes(pickle.dumps(origin(L, Mass(COEF), [tuple(v) for v in read(sys.argv[2])["sm"]], scan)))
        else:
            r = vacua(L, Mass(COEF), read(sys.argv[2]), scan)
            Path(sys.argv[4]).write_text(json.dumps(r))
            print(r["count"])
