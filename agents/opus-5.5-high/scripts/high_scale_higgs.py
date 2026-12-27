# ruff: noqa: E501
r"""Superpartner scale m_S from the Higgs and top masses, for each tan(beta) (task high-scale, question 1).

Below m_S only the Standard Model: two loops for the three forces, the top Yukawa and the quartic, starting values of 1307.3536 at M_t (e6_high_scale.sm_rhs, standard).
At m_S, normalisation V = lambda |H|^4 (half of the one of 1407.4081):  lambda = (g2^2 + 3/5 g1^2) cos^2(2 beta) / 8 + half of the one-loop thresholds of 1407.4081 (scheme change, second Higgs, higgsinos and gauginos),
all superpartners at m_S, stop mixing X = (A_t - mu cot beta)^2 / m^2 between 0 and 6 (6 gives the largest lambda).
Inputs opened in the PDG 2026: M_t = 172.60 +- 0.27 (direct), M_h = 125.13 +- 0.11, alpha_s = 0.1180 +- 0.0009.
Run: python FILE OUT.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from e6_high_scale import standard  # noqa: E402

MT, DMT, MH, DMH, AS, DAS = 172.60, 0.27, 125.13, 0.11, 0.1180, 0.0009
L = 1 / (16 * np.pi**2)


def boundary(z, tanb, x=0.0):
    """lambda(m_S) in V = lambda |H|^4 that supersymmetry asks for, degenerate masses; z = (g1, g2, g3, y_t, .) of the Standard Model at m_S."""
    g1, g2, _, yt = z[:4]
    b = np.arctan(tanb)
    c2, s4, a, w = np.cos(2 * b), np.sin(4 * b), 0.6 * g1**2, g2**2
    tree = (w + a) * c2**2 / 4                                                  # normalisation lambda/2 |H|^4 in this function until the last line
    reg = -9 / 100 * g1**4 - 3 / 10 * g1**2 * w - (3 / 4 - c2**2 / 6) * w**2
    higgs = -3 / 16 * (a + w) ** 2 * s4**2
    stop = 6 * yt**4 * x * (1 - x / 12) + 3 / 4 * yt**2 * x * c2 * (a + w) - yt**2 * x * c2**2 * (a + w) / 4
    gd1, gu1, gd2, gu2 = np.sqrt(a) * np.cos(b), np.sqrt(a) * np.sin(b), g2 * np.cos(b), g2 * np.sin(b)
    chi = (-7 / 12 * (gd1**4 + gu1**4) - 9 / 4 * (gd2**4 + gu2**4) - 3 / 2 * gd1**2 * gu1**2 - 7 / 2 * gd2**2 * gu2**2 - 8 / 3 * gd1 * gu1 * gd2 * gu2
           - 7 / 6 * (gd1**2 * gd2**2 + gu1**2 * gu2**2) - (gd1**2 * gu2**2 + gu1**2 * gd2**2) / 6 - 4 / 3 * (gd1 * gu2 + gu1 * gd2) * (gd1 * gd2 + gu1 * gu2)
           + 2 / 3 * gd1 * gu1 * (tree - 2 * (gd1**2 + gu1**2)) + 2 * gd2 * gu2 * (tree - 2 * (gd2**2 + gu2**2)) + tree * (gd1**2 + gu1**2) / 3 + tree * (gd2**2 + gu2**2))
    return (tree + L * (reg + higgs + stop + chi)) / 2


def scale(tanb, mt=MT, a3=AS, mh=MH, x=0.0, lo=1e3, hi=1e18):
    """m_S that gives the measured Higgs mass; hi if lambda stays above the boundary up to hi, None if it is below already at lo."""
    s = standard(mt, mh, a3)
    f = lambda t: s(t)[4] - boundary(s(t), tanb, x)  # noqa: E731
    ts = np.linspace(np.log(lo), np.log(hi), 80)
    v = [f(t) for t in ts]
    if v[0] < 0:
        return None
    i = next((i for i, z in enumerate(v) if z < 0), None)
    return hi if i is None else float(np.exp(brentq(f, ts[i - 1], ts[i])))


def zero(mt=MT, a3=AS, mh=MH):
    s = standard(mt, mh, a3)
    try:
        return float(np.exp(brentq(lambda t: s(t)[4], np.log(1e6), np.log(1.2e19))))
    except ValueError:
        return None


def tan_range(ms, n=1.0):
    """Least and largest tan(beta) >= 1 compatible with m_S when M_t, alpha_s, M_h move by n sigma each and 0 <= X <= 6 (corner scan); None if none."""
    ok = [t for t in np.geomspace(1, 50, 60) if (lambda r: r[0] <= ms <= r[1])(band(t, n))]
    return [float(min(ok)), float(max(ok))] if ok else None


_BAND = {}


def band(tanb, n=1.0, mix=True):
    """(least, largest) m_S at this tan(beta), errors added in quadrature in log m_S, mixing 0 to 6 on top (one-sided)."""
    k = (round(tanb, 6), n, mix)
    if k not in _BAND:
        c = np.log(scale(tanb) or 1e3)
        d = [[np.log(scale(tanb, **{q: v0 + s * n * dv}) or 1e3) - c for s in (1, -1)] for q, v0, dv in (("mt", MT, DMT), ("a3", AS, DAS), ("mh", MH, DMH))]
        up = np.sqrt(sum(max(*z, 0) ** 2 for z in d))
        dn = np.sqrt(sum(min(*z, 0) ** 2 for z in d))
        low = np.log(scale(tanb, x=6.0) or 1e3) - c if mix else 0
        _BAND[k] = float(np.exp(c - dn + min(low, 0))), float(np.exp(c + up + max(low, 0)))
    return _BAND[k]


def main(out):
    r = lambda z: None if z is None else float(f"{z:.2g}")  # noqa: E731
    res = {"note": __doc__}
    z = standard(173.34, 125.15, 0.1184)(np.log(1.2209e19))
    res["controls"] = {"couplings at the Planck mass (g1, g2, g3, y_t, lambda), here and 1307.3536": [z.round(4).tolist(), [0.6154, 0.5055, 0.4873, 0.3825, -0.0143]],
                       "lambda = 0 with the inputs of 1307.3536: log10, here and there (Lambda_V = 9.5, times 2)": [round(np.log10(zero(173.34, 0.1184, 125.15)), 2), 9.8],
                       "largest m_S, degenerate masses, central values: here (tan beta 1) and 1407.4081": [r(scale(1.0, 173.34, 0.1184, 125.15)), 2e10]}
    res["lambda = 0 today, one sigma"] = {"central": r(zero()), "M_t": [r(zero(mt=MT + s * DMT)) for s in (1, -1)], "alpha_s": [r(zero(a3=AS + s * DAS)) for s in (1, -1)], "M_h": [r(zero(mh=MH + s * DMH)) for s in (1, -1)]}
    res["m_S by tan beta"] = [{"tan beta": t, "central": r(scale(t)), "tree boundary": r(tree(t)), "largest mixing": r(scale(t, x=6.0)), "one sigma, no mixing": [r(q) for q in band(t, 1, False)], "one sigma and mixing": [r(q) for q in band(t)], "two sigma and mixing": [r(q) for q in band(t, 2)]} for t in (1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3, 4, 5, 10, 50)]
    res["tan beta by m_S, one sigma and mixing; two sigma and mixing"] = {f"1e{e:g}": [tan_range(10**e), tan_range(10**e, 2)] for e in np.arange(5, 12.6, 0.5)}
    json.dump(res, open(out, "w"), indent=0)
    print(json.dumps({k: v for k, v in res.items() if k != "note"}, indent=1))


def tree(tanb):
    s = standard(MT, MH, AS)
    f = lambda t: s(t)[4] - (s(t)[1] ** 2 + 0.6 * s(t)[0] ** 2) / 8 * np.cos(2 * np.arctan(tanb)) ** 2  # noqa: E731
    return float(np.exp(brentq(f, np.log(1e3), np.log(1e18))))


if __name__ == "__main__":
    main(sys.argv[1])
