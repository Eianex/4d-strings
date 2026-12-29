# ruff: noqa: E501, E741
r"""The other columns for the best sets of colour24_sets.py: light Higgs pair, third family, direct proton terms, groups left whole  (task colour-24, step 2)

Sizes as in colour24_sets.py at x = 20 with the scale EPS of the set; numbers are orders of magnitude, coefficients beyond four fields are not computed.  uude and the columns count the odd fields that a heavy pair takes away.  uude and QQQL: least number of values over ALL odd copies (a lower bound for the light families), up to TOP.
Run: python FILE OUT.json SETS.json [LOOSE]
"""
import itertools
import json
import sys

import numpy as np
from colour24_sets import Masses, kassign, rows
from colour24_test import Case, unbroken
from forces_filter_parity import factors
from sixth_shifts_orders import C3, Q3
from sixth_susy_yukawa import pick

X = 20.                                                                  # 1/alpha of the sizes; colour24_joint.py sets it


def light(K):
    """For the lightest pair of a table of costs: cost with which every row (column) enters, and its own cost."""
    r, c = K.shape
    n = min(r, c)
    full = kassign(K, n)
    base = full[:-1].sum()
    a = np.array([kassign(np.delete(K, i, 0), n - 1).sum() if r > 1 else 0. for i in range(r)])
    b = np.array([kassign(np.delete(K, j, 1), n - 1).sum() if c > 1 else 0. for j in range(c)])
    return a - base, b - base, float(full[-1])


def kept(K, m):
    """For a table with m heavy pairs: cost with which every row and every column still reaches the light fields (0: untouched)."""
    base = kassign(K, m)
    m = int((base < 200).sum())
    if not m:
        return np.zeros(len(K)), np.zeros(K.shape[1])
    b = base[:m].sum()
    f = lambda T: min(100., max(0., kassign(T, m).sum() - b)) if min(T.shape) >= m else 100.   # noqa: E731
    return np.array([f(np.delete(K, i, 0)) for i in range(len(K))]), np.array([f(np.delete(K, j, 1)) for j in range(K.shape[1])])


def study(C, b):
    M, a, odd = C.M, C.M.at, C.odd
    Z = Masses(C, {int(k): v for k, v in b["large"].items()}, b["small"])
    eps, g = b["miss, factor 10"][2], (4 * np.pi / X)**.5
    ln, le = np.log(.317 * g), np.log(eps)

    def cost(F, yuk=False):
        e = Z.entry(F)
        return min((-((n - (0 if yuk else 1)) * ln + v + s * le), n, s) for (n, s), v in e.items()) if e else (500., None, None)
    o = lambda k, q: [int(i) for i in a[k][odd[a[k]] == q]]              # noqa: E731
    Hu, Hd = o("Hu-", False), o("L+", False)                             # one component each; Hu- L+ is the mass term
    K = np.array([[cost((h, l))[0] for l in Hd] for h in Hu])
    hu, hd, mu = light(K)
    away = {}                                                            # odd fields that a heavy pair takes away
    for key, A, B, m, _ in C.blocks:
        if key[2] and key[0] != "(1,1)" or key == ("(1,1)", 6., True):
            r, c = kept(np.array([[cost((i, j))[0] for j in B] for i in A]), m)
            away |= dict(zip(A, r, strict=True)) | dict(zip(B, c, strict=True))
    out = {"mu / (g^2 1.94e17 GeV)": float(np.exp(-mu)) if mu < 200 else None, "H_u light": {h: round(float(np.exp(-z)), 3) for h, z in zip(Hu, hu, strict=True)}, "H_d light": {h: round(float(np.exp(-z)), 3) for h, z in zip(Hd, hd, strict=True)}}
    for nm, A, B, H, w in (("up", "Q+", "u", Hu, hu), ("down", "Q-", "d", Hd, hd), ("lepton", "L-", "e", Hd, hd)):
        A, B = o(A, True), o(B, True)
        T = np.array([[min(cost((i, j, h), True)[0] + z for h, z in zip(H, w, strict=True)) + away.get(i, 0.) + away.get(j, 0.) for j in B] for i in A])
        m = kassign(T, 3)
        i, j = np.unravel_index(T.argmin(), T.shape)
        q = [float(f"{np.exp(-z):.1e}") if z < 100 else 0. for z in T.min(1)]
        out[nm] = {"masses / g v": [float(f"{np.exp(-z):.1e}") if z < 100 else 0. for z in m], "heaviest": [A[i], B[j]], "reach of the rows": dict(zip(A, q, strict=True))}
    up, dn = (list(out[k]["reach of the rows"].values()) for k in ("up", "down"))
    out["top and bottom in the same Q"] = bool(np.argmax(up) == np.argmax(dn)) or [round(float(up[np.argmax(dn)] / max(up)), 3), round(float(dn[np.argmax(up)] / max(max(dn), 1e-99)), 3)]
    P = lambda c, w, y: [int(i) for i in pick(M.P, M.c, M.w, M.Y, (c, w, y)) if odd[i]]   # noqa: E731
    u, d, Q = [P(c, 0, -4) for c in C3], [P(c, 0, 2) for c in C3], [P(c, w, 1) for c, w in Q3]
    for nm, G in (("uude", (u[0], u[1], d[2], o("e", True))), ("QQQL", (*Q, o("L-", True)))):
        out[nm] = min((n for F in itertools.product(*G) for n, _ in Z.entry(F)), default=f"none up to {Z.T.top}")
    on = [int(k) for k in b["large"]] + b["small"]
    out["U(1) left"] = int(len(unbroken(C, on)))
    out["hidden groups whole"] = [f[0] for f in factors(M) if np.abs(M.al[int(f[0].split(":")[1])][1] @ M.P[on].T).max() < 1e-6]
    out["groups that confine the charges"] = R0[C.row]["confining"]
    return out


if __name__ == "__main__":
    R, res = rows(), []
    R0 = {k: r for k, (r, _) in enumerate(R)}
    for s in json.load(open(sys.argv[2])):
        if not s["best"]:
            continue
        r = R0[s["row"]] | ({"confining": []} if "LOOSE" in sys.argv else {})
        C = Case(r, {"z": s["z"], "ranks": s["ranks"]})
        C.row = s["row"]
        o = {"row": s["row"], "V": s["V"], "m_S": s["best"]["m_S"], "bound": s["best"]["bound"], "miss": s["best"]["miss, factor 10"]} | study(C, s["best"])
        res.append(o)
        print(o, flush=True)
        json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
