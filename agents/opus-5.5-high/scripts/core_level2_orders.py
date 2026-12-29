# ruff: noqa: E501
r"""CORE-15, point 2: at which order do the quark doublets of a string at levels (2, 2, 10/3) get a mass  (R10980-R10999).

Selection rules only: left charge, the three H-momenta and the right momentum with n - 3 picture changes (sixth_susy_orders.exact, an integer programme).  "Order m" = the least number m of neutral values in H Q u 1^m, L Q d 1^m.
Only neutral fields that can be on in a point with D = 0 for the 22 Cartan charges are used.      python core_level2_orders.py SCAN.pkl string [reading ...]
"""
import pickle
import sys
from collections import Counter
from types import SimpleNamespace

import numpy as np
from core_families import comps, group, name
from core_families_h import e6_elements
from core_families_states import build, chirals, irreps, nice, sm_labels
from core_level2_scan import components
from sixth_susy_orders import exact


def neutral_on(P, neutral):
    """Neutral fields that can be on with D = 0 (sum c p = - sum of all p), all of them, and None if D = 0 is impossible."""
    from scipy.optimize import linprog
    n, T = P[neutral], P.sum(0)
    on = np.zeros(len(n), bool)
    for i in range(len(n)):
        if not on[i]:
            c = np.zeros(len(n))
            c[i] = -1
            r = linprog(c, A_eq=n.T, b_eq=-T, bounds=(0, 1e4), method="highs")
            if r.status:
                return None
            on |= r.x > 1e-7
    return [k for k, o in zip(neutral, on, strict=True) if o]


def load(d):
    X = {k[2]: k for k in e6_elements()}
    S = build(tuple(d["h"][0]), tuple(d["h"][1]), X[d["h"][2][2]], d["t"])
    S.fac = comps(S.roots())
    ch = chirals(S)
    M = SimpleNamespace(P=np.array([c[1] for c in ch]), k=np.array([c[2] for c in ch]), h=np.array([c[3] for c in ch]), a=np.array([c[0] for c in ch]))
    M.X = np.c_[M.P, M.k, M.h]
    return S, ch, M


def rep(S, p):
    """Which factors a field is charged under: name#number of every factor with a non-zero weight."""
    return " ".join(f"{name(c)}#{i}" for i, c in enumerate(S.fac) if np.abs(c @ p).max() > .5)


def orders(M, on, A, B, H, top=8):
    """Least order for every pair (a, b) over the doublets H, with the doublets that reach it."""
    q = SimpleNamespace(M=M, on=on, n=M.P.shape[1])
    T, who = np.full((len(A), len(B)), -1), {}
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            for h in H:
                z = exact(q, (a, b, h), top=top if T[i, j] < 0 else T[i, j])
                if z is not None and (T[i, j] < 0 or z <= T[i, j]):
                    who[i, j] = [*who.get((i, j), []), h] if z == T[i, j] else [h]
                    T[i, j] = z
    return T, who


if __name__ == "__main__":
    d = next(r for r in pickle.load(open(sys.argv[1], "rb")) if r["n"] == int(sys.argv[2]))
    S, ch, M = load(d)
    print("string", d["n"], d["h"], d["t"], group(S.roots()), "vacua", d["vac"])
    K = [o for o in d["kinds"] if o["exact"]]
    for r in map(int, sys.argv[3:]) if len(sys.argv) > 3 else range(len(K)):
        A, B, W, g = K[r]["read"]
        lab = sm_labels(M.P, A, B, W)
        c = components(lab, g)
        L = [i for i, z in enumerate(lab) if z == (0, 0, -g, -g)]
        neutral = [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
        on = neutral_on(M.P, neutral)
        print("\n reading", r, K[r]["key"][:3], nice(irreps(lab)) if g > 0 else K[r]["fields"], "| neutral states", len(neutral), "that can be on with D = 0:", on and len(on))
        if not on:
            continue
        print("   sectors of the neutral values", dict(Counter(M.a[on].tolist())))
        for f in "Qud":
            print("  ", f, [(int(M.a[i]), rep(S, M.P[i]), np.round(M.h[i], 2).tolist()) for i in c[f]])
        for f, H in (("u", c["H"]), ("d", L)):
            T, who = orders(M, on, c["Q"], c[f], H)
            print("   order of Q", f, "mass (rows Q):", T.tolist(), "| doublets at the least order", {k: len(v) for k, v in who.items()}, flush=True)
