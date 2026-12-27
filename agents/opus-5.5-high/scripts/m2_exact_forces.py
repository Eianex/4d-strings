# ruff: noqa: E501
r"""0D0A9B9832EE (M2): least miss of the three gauge couplings when every extra pair lies between two given masses (task m2-exact).

For each (x, m_S) of a2cubed_28_joint.Forces (two-loop base, one-loop pieces of the pairs) the miss max |F_a| is a linear programme in the logarithms of the masses, so the answer is the least one
of the grid, not a search.  The two broken vectors with the charges of e (each counts as -2 chiral multiplets of e, as in goldstone_review_forces.py) are put in as a variant with free masses in the same range.
Run: python FILE OUT.json
"""

import json
import sys

import a2cubed_28_joint as jt
import numpy as np
from scipy.optimize import linprog

MS = 1.12 * 1.217e18                                               # string unit of mass, GeV
PAIRS = {"Q": 1, "u": 1, "d": 4, "e": 6, "L": 2, "T": 1, "8": 1}   # extra pairs of M2 (two e pairs are eaten)


def least(fo, count, low, high, vectors=0, least_ms=1e3, most_ms=1e12, fixed=(), vlow=None):
    """(miss, x, m_S, {type: geometric mean mass}) with every pair of type t between LOW[t] and HIGH[t] (string units); FIXED: {type: [masses in GeV]} on top."""
    f0 = fo.f0 - sum(fo.shift(t, np.log(np.array(m))) for t, m in dict(fixed).items())
    ts, best = [t for t, n in count.items() if n], None
    for i in range(len(fo.x)):
        end = fo.end[i]
        for j, ms in enumerate(jt.FMS):
            if not least_ms <= ms <= most_ms:
                continue
            cols, bounds, const = [], [], np.zeros(3)
            for t in ts:
                b, s = np.array(fo.b[t]), np.log(ms)
                hi, lo = end - np.log(low[t] * MS), max(end - np.log(high[t] * MS), 0)
                k = end - s                                        # the scalars stop at m_S: slope b0 + b1 to K, b0 after it (concave only for b1 of one sign; two pieces, checked below)
                cols += [count[t] * (b[0] + b[1])]
                bounds += [(lo, min(hi, k))]

            for _ in range(vectors):
                b = np.array(fo.b["e"])
                cols += [-2 * (b[0] + b[1])]
                bounds += [(max(end - np.log(MS), 0), end - np.log((vlow or low["e"]) * MS))]
            a = np.array(cols).T
            g = f0[i, j] - const
            n = a.shape[1]
            r = linprog(np.r_[np.zeros(n), 1], A_ub=np.block([[-a, -np.ones((3, 1))], [a, -np.ones((3, 1))]]), b_ub=np.r_[-g, g], bounds=[*bounds, (0, None)], method="highs")
            if r.status == 0 and (best is None or r.fun < best[0]):
                best = float(r.fun), float(fo.x[i]), float(ms), {t: float(np.exp(end - r.x[q]) / MS) for q, t in enumerate(ts)}, (g - a @ r.x[:n]).tolist()
    return {"miss of 1/alpha": round(best[0], 3), "x": round(best[1], 1), "m_S": best[2], "mean mass by type, string units": best[3], "left over (colour, weak, Y)": best[4]} if best else None


def main(out):
    fo = jt.Forces()
    res = {"extra pairs": PAIRS, "one pair, slope of 1/alpha per e-fold": {t: (np.array(b[0]) + b[1]).tolist() for t, b in fo.b.items()}}
    same = lambda v: dict.fromkeys(PAIRS, v)  # noqa: E731
    for low in (1.0, 0.1, 0.01, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10):
        for v in (0, 2):
            for floor in (1e3, 3e10):
                r = least(fo, PAIRS, same(low), same(1.0), v, floor)
                res[f"masses {low:g} to 1, vectors {v}, m_S >= {floor:.0e}"] = r
                print(low, v, floor, json.dumps(r), flush=True)
    for vlow in (0.4, 0.2, 0.1, 0.05):                              # the vectors get g |v|: they are not as light as a pair
        res[f"masses 0.01 to 1, two vectors {vlow} to 1, m_S free"] = r = least(fo, PAIRS, same(0.01), same(1.0), 2, vlow=vlow)
        print("vectors from", vlow, r["miss of 1/alpha"], flush=True)
    for low in (0.007, 0.005, 0.003, 0.002):
        res[f"masses {low:g} to 1, vectors 0, m_S free"] = r = least(fo, PAIRS, same(low), same(1.0))
        print(low, r["miss of 1/alpha"], flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
