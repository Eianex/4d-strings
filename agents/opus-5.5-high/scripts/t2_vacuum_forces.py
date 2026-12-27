# ruff: noqa: E501, E741, E731, UP031, B007
"""One-loop forces of T1 (k_Y = 8/3) and T2 (k_Y = 11/3), levels (k_Y, 1, 1), no thresholds (task t2-vacuum).

Inputs: 1/alpha_em(M_Z) = 127.95, sin^2 = 0.23122, alpha_s = 0.1180.  Standard Model up to m_S, then the MSSM and the extra pairs, all from m_S or from
their own mass.  The string scale is 5.27e17 GeV g (one loop, weak coupling); g is the common coupling at that scale.  miss = half the spread of
1/alpha_3, 1/alpha_2, (1/alpha_Y)/k_Y at the string scale: 0 = the three forces and the scale fit.
Run: python FILE
"""

import itertools

import numpy as np

EXTRA = {"Q": (1 / 6 * 2, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "L": (1, 1, 0), "n": (0, 1, 0), "f": (0.5, 0, 0), "G": (0, 0, 3), "w": (0, 2, 0)}  # one pair: (b_Y, b_2, b_3); n = pair of (1,2)_0; f = pair of singlets +-1/2
A0 = np.array([98.365, 29.585, 8.475])


def miss(k, extra, ms, masses=None, scale=None):
    """extra {kind: pairs}; masses {kind: GeV} (default m_S).  Returns miss, the three numbers, string scale, common 1/alpha."""
    masses = masses or {}
    t = lambda a, b: np.log(b / a) / (2 * np.pi)  # noqa: E731
    a1 = A0 - np.array([41 / 6, -19 / 6, -7]) * t(91.19, ms)
    m, v = 3e17, None
    for _ in range(60):
        v = a1 - np.array([11, 1, -3]) * t(ms, m)
        for x, n in extra.items():
            v = v - n * np.array(EXTRA[x]) * max(0, t(masses.get(x, ms), m))
        z = v / np.array([k, 1, 1])
        a = max((z.max() + z.min()) / 2, 0.3)
        if scale:
            m = scale
            break
        m = 5.27e17 * np.sqrt(4 * np.pi / a)
    return (z.max() - z.min()) / 2, z, m, a


if __name__ == "__main__":
    for name, k in (("T1", 8 / 3), ("T2", 11 / 3)):
        print(name, "k_Y", round(k, 3), "sin^2 at the string scale", round(1 / (1 + k), 4))
        for ms in (1e3, 1e4):
            f, z, m, a = miss(k, {}, ms)
            print("   MSSM only, partners at %.0e: miss %.2f" % (ms, f), "1/alpha_3, 1/alpha_2, (1/alpha_Y)/k =", np.round(z, 2)[::-1], "string scale %.1e" % m)
        # which integer extra content at m_S (nothing else) makes the three meet at the string scale
        for ms in (3e3, 1e5):
            res = []
            for d, u, l, n, e, f in itertools.product(range(9), range(3), range(6), range(5), range(3), range(3)):
                g, z, m, a = miss(k, {"d": d, "u": u, "L": l, "n": n, "e": e, "f": f}, ms)
                if z.min() > 1:
                    res.append((round(g, 2), d, u, l, n, e, f, round(a, 1)))
            res.sort()
            print("   partners %.0e: best contents (miss, d, u, L, n, e, f pairs, 1/alpha):" % ms, res[:8], " number with miss <= 0.5:", sum(r[0] <= 0.5 for r in res), "of", len(res))


def best_free(k, avail, ms, light=(), cap=None):
    """Smallest miss when every extra pair has any mass between m_S and the string scale (linear program at fixed string scale, then iterated);
    pairs in `light` = {kind: n} stay at m_S.  A fit here only says 'not excluded'."""
    from scipy.optimize import linprog

    light = dict(light)
    m = 4e17
    for _ in range(40):
        T = np.log(m / ms) / (2 * np.pi)
        a1 = A0 - np.array([41 / 6, -19 / 6, -7]) * np.log(ms / 91.19) / (2 * np.pi) - np.array([11, 1, -3]) * T
        for x, n in light.items():
            a1 = a1 - n * np.array(EXTRA[x]) * T
        ks = [x for x in avail if avail[x] - light.get(x, 0) > 0]
        b = np.array([EXTRA[x] for x in ks], float).reshape(-1, 3) / np.array([k, 1, 1])
        z = a1 / np.array([k, 1, 1])
        n = len(ks)  # variables: s_x (total running of kind x), a, miss
        rows, rhs = [], []
        for i in range(3):
            rows += [np.r_[-b[:, i], -1, -1], np.r_[b[:, i], 1, -1]]
            rhs += [-z[i], z[i]]
        r = linprog(np.r_[np.zeros(n), 0, 1], A_ub=rows, b_ub=rhs, bounds=[(0, (avail[x] - light.get(x, 0)) * T) for x in ks] + [(1, None), (0, None)], method="highs")
        if cap is not None and r.x[-1] <= cap:  # among the contents with miss <= cap, the weakest coupling
            bd = [(0, (avail[x] - light.get(x, 0)) * T) for x in ks] + [(1, None), (0, cap)]
            r = linprog(np.r_[np.zeros(n), -1, 0], A_ub=rows, b_ub=rhs, bounds=bd, method="highs")
        new = 5.27e17 * np.sqrt(4 * np.pi / r.x[n])
        if abs(new / m - 1) < 1e-6:
            break
        m = new
    return r.x[-1], {x: round(float(v / T), 2) for x, v in zip(ks, r.x, strict=False)}, r.x[n], m


if __name__ == "__main__":
    AV = {"T1": {"d": 3, "u": 2, "L": 9, "n": 1, "e": 10, "f": 6}, "T2": {"d": 8, "L": 5, "n": 4, "e": 13}}
    for name, k in (("T1", 8 / 3), ("T2", 11 / 3)):
        for ms in (1e3, 1e4, 1e6, 1e8, 1e10):
            f, use, a, m = best_free(k, AV[name], ms, cap=0.5)
            print(name, "partners %.0e, all pairs of the model with free masses: miss %.2f" % (ms, f), "effective number of pairs down to m_S", use, "1/alpha %.1f" % a, "M %.1e" % m)
