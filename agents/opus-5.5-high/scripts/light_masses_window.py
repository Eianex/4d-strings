# ruff: noqa: E501
"""One window for M14, class 61?  m_S against electron, muon, proton, neutrino and forces (task light-masses).  No coefficient calculated: couplings at most one, declared.

electron, muon: y <= m_S / (mass of the L or e pair that feeds it), so that pair weighs at most m_S / y.   proton: lambda'' = m_S / M_d for the d pair dc-dbc (or the string scale M when it is heavier), lambda' given:
M_d >= lambda' / (8e-33 m_S).  neutrino: M_Z^2 cos^2(beta) xi^2 / m_S, xi = angle between the sneutrino vev and the L H_u term.  forces: least one-loop miss with these limits, others between FLOOR and one string scale.
Last block: 22-vev set, pairs at the medians of light_masses_scales.py.
Run: python FILE SCALES.json OUT.json
"""

import json
import sys

import top_recheck_m14_forces as mf

M, LIM, YE, YMU = 4e17, 8e-33, 2.9e-6, 6.1e-4
LP = {"generic, 0.7": 0.7, "like the down Yukawas, 4e-5": 4e-5}


def rows(ms, lp, low, muon):
    """Pairs with limits in string units (below one) or GeV; the string scale taken as M for the limits."""
    top = {"mu": min(1.0, ms / YMU / M), "e": min(1.0, ms / YE / M)}
    dmin = lp / (LIM * ms) / M
    if dmin > 1:
        return None
    r = [("Q", low, 1.0)] * 3 + [("d", low, 1.0)] * 5 + [("d", max(low, min(dmin, 0.999)), 1.0), ("L", low, 1.0)]
    r += [(muon, min(low, top["mu"] / 10), top["mu"]), ("L" if muon == "e" else "e", min(low, top["e"] / 10), top["e"])]
    return [*r, ("L" if muon == "L" else "e", low, 1.0)]


def main(scales, out):
    res = {"window": [], "22 vevs": []}
    for ms in (3e3, 1e5, 1e7, 1e9, 1e10, 1e11, 5e11, 1e12, 1e13):
        z = {"m_S": ms, "y at most, pair at the string scale": ms / M, "pair of the muon at most (GeV)": ms / YMU, "pair of the electron at most (GeV)": ms / YE, "neutrino, xi = 1 (eV)": 8.3e3 * 0.5 / ms * 1e9, "xi for 0.05 eV": (0.05e-9 * ms / 8.3e3 / 0.5) ** 0.5}
        for n, lp in LP.items():
            g = lp / M / ms                                        # lambda'' = m_S / M
            z[f"lifetime, {n}"] = 2.4e34 * (LIM / g) ** 2
            for low in (1e-2, 1e-3, 1e-4):
                v = [mf.best(r, ms) for mu in ("L", "e") for r in [rows(ms, lp, low, mu)] if r]
                z[f"miss, {n}, floor {low}"] = min(q[0] for q in v) if v else "proton"
        res["window"].append(z)
        print({k: f"{q:.1e}" if isinstance(q, float) and not k.startswith("miss") else q for k, q in z.items()}, flush=True)
    d = json.load(open(scales))
    for ms in (1e11, 5e11, 1e12, 1e13):
        p = d[f"22 vevs, v = 0.15, m_S = {ms:.0e}"]["pairs (GeV)"]
        r = [(t, max(999.0, q / 3), max(999.1, q * 3)) for t, v in p.items() for q in v]
        res["22 vevs"].append({"m_S": ms, "pairs": p, "miss, masses free within a factor 3": mf.best(r, ms)[0]})
        print(res["22 vevs"][-1], flush=True)
    with open(out, "w") as h:
        json.dump(res, h, indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
