# ruff: noqa: E501
"""Right-moving functions of the class with right part A2^3 (Z6-I x Z3): own closed form and rank (skeptic-2).

By the Riemann identity the helicity trace of a pair (g, h) that moves the three planes is a constant times
  f(g, h) = sum_i (theta1' / theta1)(z_i),  z_i = r_i(g) tau + r_i(h),  sum_i z_i = 0,
an Eisenstein series of weight 1 at points of order 6. A pair that fixes one plane gives the thetas of A2 + class.
Neither depends on the left lattice, h or s, so the span is the same in every model of the class.
Test: every function of a2cubed_thresholds.right() for the given contents is a constant times that; ranks.
Run: PYTHONPATH=<a2cubed-check, a2cubed-thresholds, z3xz6-thresholds scripts>;src python FILE DEFINITIONS.json ROW ...
"""

import sys
from collections import Counter

import a2cubed_check_engine as ce
import a2cubed_check_models as cm
import a2cubed_thresholds as at
import numpy as np

TAU = np.array([0.13 + 0.9j, -0.31 + 1.05j, 0.42 + 0.95j, 0.07 + 1.3j, -0.22 + 1.0j, 0.37 + 1.15j,
                1.21 + 0.97j, 2.4 + 1.02j, 3.33 + 0.93j, -1.6 + 1.1j, -2.7 + 0.99j, 0.5 + 1.2j,
                1.8 + 1.07j, 2.9 + 1.12j])  # fmt: skip
R = np.array([[1, 1, -2], [2, -2, 0]]) / 6


def zeta1(a, b, t):
    """theta1'/theta1 at z = a tau + b, plus 2 pi i a (shift to |a| < 1 costs only that term)."""
    a0 = a - np.floor(a)
    n = np.arange(1, 500)[:, None]
    w, q = np.exp(2j * np.pi * (a0 * t + b)), np.exp(2j * np.pi * t)
    # pi cot(pi z) - 2 pi i sum q^n w / (1 - q^n w) + 2 pi i sum q^n / w / (1 - q^n / w)
    s = 1j * np.pi * (w + 1) / (w - 1)
    s = s - 2j * np.pi * (q**n * w / (1 - q**n * w)).sum(0)
    s = s + 2j * np.pi * (q**n / w / (1 - q**n / w)).sum(0)
    return s + 2j * np.pi * a0


def mine(g, h):
    """Rows of functions that the pair (g, h) can give; None if it fixes the three planes (zero)."""
    a, b = np.array(g) @ R, np.array(h) @ R
    fixed = [i for i in range(3) if abs(a[i] - round(a[i])) + abs(b[i] - round(b[i])) < 1e-9]
    if len(fixed) == 3:
        return None, 3
    if fixed:
        return a2(), 1
    f = sum(zeta1(a[i], b[i], TAU) for i in range(3))
    return f[None], 0


def a2():
    k = np.array([(i, j) for i in range(-14, 15) for j in range(-14, 15)])
    out = []
    for c in (0, 1):
        x = k + c * np.array([2, 1]) / 3
        n = x[:, 0] ** 2 - x[:, 0] * x[:, 1] + x[:, 1] ** 2
        out.append(np.exp(2j * np.pi * np.outer(TAU, n)).sum(1))
    return np.array(out)


def rank(m):
    m = np.array(m)
    m = m / np.abs(m).max(1)[:, None]
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > 1e-9 * s[0]).sum()), (s / s[0]).round(14)[:8]


def main(defs, *rows):
    own = [f for g in ce.G18 for h in ce.G18 if mine(g, h)[1] < 3 for f in mine(g, h)[0]]
    print("own functions", len(own), "rank, singular values", rank(own))
    _, _, v = np.linalg.svd(np.array(own) / np.abs(own).max(1)[:, None])
    base = v[:6]
    # weight 1, level 6: value at (a tau + b)/(c tau + d) for generators of Gamma(6) (and conjugates)
    worst = 0
    for g in ce.G18:
        for h in ce.G18:
            if mine(g, h)[1]:
                continue
            a, b = np.array(g) @ R, np.array(h) @ R
            for m in ((1, 6, 0, 1), (1, 0, 6, 1), (7, 6, -6, -5), (13, 6, -24, -11)):
                assert m[0] * m[3] - m[1] * m[2] == 1
                t = np.array([-m[3] / m[2] + 0.02 + 1j / abs(m[2])]) if m[2] else TAU[:2]
                t2 = (m[0] * t + m[1]) / (m[2] * t + m[3])
                x = sum(zeta1(a[i], b[i], t) for i in range(3)) * (m[2] * t + m[3])
                y = sum(zeta1(a[i], b[i], t2) for i in range(3))
                worst = max(worst, np.abs(x - y).max())
    print("weight 1 under Gamma(6), largest defect", worst)
    store = {}
    for row in rows:
        _, _, mod, _ = next(cm.models(defs, int(row), (0,), (0,), (0,)))
        p = at.Partition(mod, np.zeros((0, 22)))
        all_, bad, n, got = [], 0, Counter(), {}
        for g in ce.G18:
            for h in ce.G18:
                one, odd = bool(h[0] % 2 and g[0] % 2), h[0] % 2
                kind = "half" if g[0] % 2 else "fix" if odd else "all"
                ws = (mod.shift(h) - (mod.shift(g) if one else 0))[None]
                m, typ = mine(g, h)
                for lb, f in p.right(g, ws, one, kind, TAU).items():
                    f = f[0]
                    got[g, h, lb] = f
                    if typ == 3 or np.abs(f).max() < 1e-9:
                        n["zero"] += 1
                        if typ == 3 and np.abs(f).max() > 1e-9:
                            n["N = 4 pair not zero"] += 1
                        continue
                    n["N = 2" if typ else "N = 1"] += 1
                    c = np.linalg.lstsq(m.T, f, rcond=None)[0]
                    bad = max(bad, np.abs(c @ m - f).max() / np.abs(f).max())
                    all_.append(f)
        x = np.array(all_)
        rest = np.abs(x - x @ base.conj().T @ base).max() / np.abs(x).max()
        print(
            "content",
            row,
            dict(n),
            "misfit with the closed form",
            bad,
            "rank",
            rank(x),
            "outside own span",
            rest,
        )
        store[row] = got
    r0 = rows[0]
    for r in rows[1:]:
        print(
            "contents",
            r0,
            r,
            "largest difference function by function",
            max(np.abs(store[r0][k] - store[r][k]).max() for k in store[r0]),
            store[r0].keys() == store[r].keys(),
        )


if __name__ == "__main__":
    main(*sys.argv[1:])
