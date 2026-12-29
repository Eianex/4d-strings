# ruff: noqa: E501, E741
r"""Why the strings fail together: one relation between the light Higgs mass term and the forces, free of the extra pairs  (task colour-24, step 3)

Charges.  Sums over all fields: S3 = sum of charges of one component of every triplet and antitriplet, S2 = the same for doublets, SY = sum of 2 Y^2 p over all fields.  One anomalous U(1) with equal levels asks S3 = S2 = SY / k_Y = A / 12.
Loads.  l = ln(M / mass) / 2 pi.  If the values that are on have independent charges and every extra pair has its mass from W, every determinant is a single monomial, and (relation E1 of R8240 in loads)
   sum over extra pairs of (w + y - (1 + k_Y) c) l = - 3 (k_Y - 1) L_mu + (1 + k_Y) (L_u + L_d) - (8/3 L_u + 2/3 L_d + 2 L_e),
with L_mu the load of the light Higgs pair and L_f = ln(1 / det Y_f) / 2 pi.  The size of the values, X included, drops out.
Forces at one loop ask, for any 1/alpha of the string:   the same sum = A_2 + A_Y - (1 + k_Y) A_3.
Both together give L_mu for every m_S, whatever the extra pairs are.
Run: python FILE OUT.json
"""
import json
import sys

import numpy as np
from colour24_test import rows
from forces_filter_parity import load
from forces_filter_rule import bare, top

# products of the three Yukawa couplings near 1e17 GeV, one loop, tan(beta) = 10; the last digits do not matter here
YUK = {"u": 3e-6 * 1.4e-3 * .5, "d": 6e-6 * 1.2e-4 * 6e-3 * 10**3, "e": 2.8e-6 * 6e-4 * 1e-2 * 10**3}


def sums(M):
    P, y = M.P, M.P @ M.Y
    a = np.round(P @ M.c.T).astype(int)
    s3 = P[(a == (1, 0)).all(1)].sum(0) + P[(a == (-1, 0)).all(1)].sum(0)
    s2 = P[np.round(P @ M.w[0]) == 1].sum(0)
    sy = (2 * y[:, None]**2 * P).sum(0)
    sm = np.vstack([M.c, M.w])
    o = np.eye(P.shape[1]) - np.linalg.pinv(sm) @ sm                    # colour and weak parts taken out
    return s3 @ o, s2 @ o, sy @ o, P.sum(0) @ o / 12


def lmu(ms, kY, x=20.):
    A = bare(x, ms)
    L = {k: np.log(1 / v) / 2 / np.pi for k, v in YUK.items()}
    ask = A[1] + A[0] - (1 + kY) * A[2]
    return ((1 + kY) * (L["u"] + L["d"]) - 8 / 3 * L["u"] - 2 / 3 * L["d"] - 2 * L["e"] - ask) / (3 * (kY - 1))


if __name__ == "__main__":
    out, seen = {"anomalies": [], "L_mu": {}}, set()
    for k, (r, _) in enumerate(rows()):
        key = json.dumps(r.get("V") or r["l"]) + str(r["kY"])
        if key in seen:
            continue
        seen.add(key)
        s3, s2, sy, a = sums(load(r))
        out["anomalies"].append([k, r["list"], round(r["kY"], 4), *[float(np.abs(v).max()) for v in (s3 - a, s2 - a, sy - r["kY"] * a)], float(np.abs(a).max())])
        print(out["anomalies"][-1])
    for kY in (1.3, 1.4, 67 / 45, 1.55, 5 / 3, 2, 31 / 15, 8 / 3, 3, 11 / 3):
        res = {}
        for ms in (3e3, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11):
            v = lmu(ms, kY)
            res[f"{ms:.0e}"] = [round(float(v), 2), float(f"{top(20.) * np.exp(-2 * np.pi * v):.1e}")]
        g = np.logspace(3, 12, 400)
        d = [lmu(m, kY) - np.log(top(20.) / m) / 2 / np.pi for m in g]
        res["m_S = mu at"] = next((float(f"{m:.1e}") for m, z in zip(g, d, strict=True) if z > 0), None)
        out["L_mu"][f"{kY:.3f}"] = res
        print(round(kY, 3), res)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
