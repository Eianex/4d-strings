# ruff: noqa: E501, E741
r"""Checks of the four-family string (A7^2 D5^2) and of the three-family one (A11 D7 E6, point A1^6), from the cosets of origin23_torus and not from origin22_half.sector  (task origin-23).

Massless states recounted by matching cosets; anomalies; neutral states; the one-point functions <J_L J_R> that would feed a mass through an anomalous U(1); cubic selection rule.
Run: python FILE
"""
import json
from pathlib import Path

import numpy as np
from origin22_half import dvec
from origin23_points import build, strings
from origin23_torus import Integrator, Torus, eta, exact

DATA = Path(__file__).parents[1] / "data"


def right_list(T):
    """(coset of the left partner, p_R, sign) with p_R^2 = 1, by hand."""
    M, out = T.M, []
    for a in np.ndindex(*M.ord):
        s = [sum(x * y[i] for x, y in zip(a, M.sh, strict=True)) for i in (1, 2)]
        for c in range(4):
            for cl, sg in ((1, 1), (2, -1)):
                for u in dvec(M.n, c, s[0], 1.):
                    for r in dvec(4, cl, s[1], 1. - u @ u + 1e-9):
                        if abs(u @ u + r @ r - 1) < 1e-6:
                            k = tuple(np.round(8 * (u @ x[1] + r @ x[2] + (M.g @ np.array(a))[i] / 2)).astype(int) % 8 for i, x in enumerate(M.sh))
                            if (c, a, k) in T.ix:
                                out.append((T.ix[c, a, k], np.r_[u, r], sg, a))
    return out


def spectrum(T):
    F, B, neutral, power = [], [], [0, 0], set()
    for d, p, sg, a in right_list(T):
        v = T.vec[d]
        n = (v * v).sum(1) if len(v) else np.zeros(0)
        if (n < 1e-9).any():
            neutral[sg < 0] += abs(p[-4]) < .5 or sg < 0
        w = v[np.abs(n - 2) < 1e-6] if len(v) else v
        if sg < 0 and p[-4] > 0:
            F += list(w)
        elif sg > 0 and abs(p[-4]) < .5 and len(w):
            B += list(w)
            power.add(a[0])
    return np.array(F), np.array(B), neutral, power


def one_point(T, I, a, tau=.13 + 1.03j):
    """|sum (+-) (a.p_L)(b.p_R) q^.. | at one tau for the unit vectors b: (largest over the internal b, value for the spacetime helicity = sum of the charges a)."""
    if not hasattr(I, "mon"):
        I.prepare()
    j = int(np.argmin(np.abs(I.t - tau)))
    t = I.t[j]
    D = T.forms([v @ a if len(v) else np.zeros(0) for v in T.vec], 1)[0] @ I.mon[T.nl + 2][:, j]
    out = []
    for b in np.eye(10):
        R, n = T.first(b)
        out.append(abs((D * (R @ np.exp(1j * np.pi * n * t)).conj()).sum() / (eta(t)**24 * np.conj(eta(t))**12)))
    return max(out[:6] + out[7:]), out[6]


if __name__ == "__main__":
    S = json.loads((DATA / "origin22_half.json").read_text())["strings"]
    four = next(r for r in S if r["group"] == "A5+A5+A4+A4" and r["masses"] and min(x[2] for x in r["masses"]) > 20)
    three = next(r for r in strings() if 3 in r["families"].get("SU(5)", []))
    I = Integrator()
    for name, M in (("four families", exact(four)), ("three families", build(three))):
        T = Torus(M)
        F, B, neutral, power = spectrum(T)
        rng = np.random.default_rng(1)
        a = rng.normal(size=(6, len(M.left.L))) @ M.left.L
        P = F.sum(0)
        c3 = ((F @ a.T)**3).sum(0) - (a @ P) * (a * a).sum(1) / 4
        print(name, "| left-handed fermions", len(F), "| charged scalars", len(B), "| neutral scalars, fermions", neutral, "| powers of g of the scalars", power,
              "| cubic anomaly", f"{np.abs(c3).max():.0e}", "| sum of charges", f"{np.abs(P).max():.0e}", "| <J_L J_R> with the anomalous U(1): internal, spacetime", np.round(one_point(T, I, P / np.linalg.norm(P)), 6), flush=True)
