# ruff: noqa: E501, E731, E741
r"""D = 8 with one turned plane: every string without tachyons that violates C can open the plane (task origin-9).

Right side: T_F = sum of three cos(sqrt3 x_i), so Gamma (signature (18, 3), odd unimodular) contains sqrt3 Z^3.  Replacing each sqrt3 Z by A2 gives a positive unimodular
lattice M of rank 24 that contains K = A2^3 (in dimension D: rank 4 (14 - D), K = A2^(3k)).  A vector of weight w (w of the three A2 parts non-zero) has
  p^2 = 1, w 0 / 4/3, w 1 / 5/3, w 2: tachyons t0, t1, t2 (norm 1, 2, 3 in M);  p^2 = 2, w 0: roots r;  p^2 = 2/3, w 2: u;  p = 0, w 3: right-moving free fermion f0.
f0 > 0 pairs p with -p in the same hand: no C violation.
M even (twist of order 3 on fermions): Niemeier.  Root systems are 2-designs: sum over roots of (|x_K|^2 - |x|^2/4) = 0  =>  r = 54 + t1 + 15 u + 81 f0.
No tachyon <=> no root of M has weight 1.  `components` lists the ADE systems with j orthogonal A2 and no weight 1 root; the Niemeier list leaves A2^12 and A8^3.
M odd (order 6): no norm 1 vector => N2(M) = 8 (h1 + h2) - 16, h1, h2 Coxeter numbers of the two even neighbours; two exact counts (`counts`) finish it.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from collections import Counter

import numpy as np
import sympy as sp

NIEMEIER = ["", "A1^24", "A2^12", "A3^8", "A4^6", "A5^4 D4", "D4^6", "A6^4", "A7^2 D5^2", "A8^3", "A9^2 D6", "D6^4", "E6^4", "A11 D7 E6", "A12^2", "D8^3", "A15 D9", "A17 E7", "D10 E7^2", "D12^2", "A24", "D16 E8", "E8^3", "D24"]


def ade(name):
    t, n = name[0], int(name[1:])
    if t == "A":
        return np.array([np.eye(n + 1)[i] - np.eye(n + 1)[j] for i in range(n + 1) for j in range(n + 1) if i != j])
    D = lambda m: np.array([a * np.eye(m)[i] + b * np.eye(m)[j] for i, j in itertools.combinations(range(m), 2) for a in (1, -1) for b in (1, -1)])
    if t == "D":
        return D(n)
    e8 = np.vstack([D(8), [x for x in itertools.product((0.5, -0.5), repeat=8) if np.prod(x) > 0]])
    if n == 8:
        return e8
    e7 = e8[np.abs(e8 @ np.r_[np.zeros(6), 1, 1]) < 1e-9]
    return e7 if n == 7 else e7[np.abs(e7 @ np.r_[np.zeros(5), 1, 1, 0]) < 1e-9]


def types(roots, A):
    """Numbers of roots by weight: Counter of (weight, 3 p^2) counted as vectors p (roots divided by the 3^w weights)."""
    x = np.zeros((len(roots), len(A)))
    for i, (a, b) in enumerate(A):
        q = np.array([a, b])
        c = roots @ q.T @ np.linalg.inv(q @ q.T)
        x[:, i] = ((c @ q) ** 2).sum(1)
    out = Counter()
    for y in x:
        if y.max() > 1.9:
            continue
        w = int((y > 0.1).sum())
        out[w, round(3 * (2 - y.sum()))] += 1
    return {k: v // 3 ** k[0] for k, v in out.items()}


def components(names, draws=60, seed=0):
    """{(name, j): set of root types} over random choices of j orthogonal A2; the ones without weight 1 are the tachyon-free ones."""
    rng, res = np.random.default_rng(seed), {}
    for n in names:
        R = ade(n)
        for _ in range(draws):
            A, left = [], R
            while len(A) < 3 and len(left):
                a = left[rng.integers(len(left))]
                near = left[np.abs(left @ a + 1) < 1e-9]
                if not len(near):
                    left = left[np.abs(left @ a) > 9]
                    break
                b = near[rng.integers(len(near))]
                A.append((a, b))
                left = left[(np.abs(left @ a) < 1e-9) & (np.abs(left @ b) < 1e-9)]
                res.setdefault((n, len(A)), set()).add(tuple(sorted(types(R, A).items())))
    return res


def odd_theta():
    """N2 of an odd unimodular lattice of rank 24 without norm 1 vectors against the norm 2 vectors of its shadow: (coefficient of c, constant) of N2 and of the shadow."""
    q, c = sp.symbols("q c")  # q = nome^(1/2) for theta3, powers count the norm
    th3 = 1 + 2 * q + 2 * q**4
    th4 = 1 - 2 * q + 2 * q**4
    d8 = lambda: None
    # Delta8 = theta2^4 theta4^4 / 16 = q (1 + q^2 + ...)^4 ... with theta2^4 = 16 q (1 + 4 q^2 + ...)
    D = q * (1 + 4 * q**2) * th4**4
    f = sp.expand(th3**24 - 48 * th3**16 * D + c * th3**8 * D**2)
    # tau -> 1 - 1/tau: theta3 -> theta2, Delta8 -> - theta3^4 theta4^4 / 16 up to a common factor; norm 2 term: theta2^8 / 256 = q^2
    return [sp.expand(f.coeff(q, i)) for i in (1, 2)], c


def counts(b, nl):
    """(1, r, t0, t1, t2, u, v, f0, S, x) of a Gamma with M odd: v = (p^2, R^2) = (1/3, 1/3), S = (2, 1), x = (1, 1)."""
    from origin9_gamma import short

    y = short(b, None, 3)
    k = Counter((round(3 * a), round(3 * c)) for a, c in zip((y[:, :nl] ** 2).sum(1), (y[:, nl:] ** 2).sum(1), strict=True))
    return [1] + [k.get(z, 0) for z in ((6, 0), (3, 0), (4, 1), (5, 2), (2, 2), (1, 1), (0, 3), (6, 3), (3, 3))]


I1 = np.array([900, 14, 160, -10, -16, -240, -160, -130, 1, 0])
I2 = np.array([-74, -1, -12, 1, 1, 15, 16, 17, 0, 1])


def odd_bound():
    """With t0 = t1 = t2 = v = f0 = 0: largest number N2 = 18 + 9 u + r of roots allowed by S, r >= 0, against the least 8 (h1 + h2) - 16 for the systems that give u."""
    out = []
    for name, u, h in (("A8 holds the three A2", 6, 9), ("E6 holds two A2", 6, 12), ("A5 holds two A2", 2, 6)):
        xs = [x for x in range(0, 400) if 136 + 30 * u - 14 * x >= 0 and x - 74 + 15 * u >= 0]
        out.append((name, u, max((18 + 9 * u + x - 74 + 15 * u for x in xs), default=None), 16 * h - 16))
    return out


if __name__ == "__main__":
    res = components([f"A{n}" for n in range(2, 13)] + [f"D{n}" for n in range(4, 13)] + ["E6", "E7", "E8"])
    good = {}
    for (n, j), ts in sorted(res.items()):
        for t in ts:
            if all(k[0] != 1 for k, _ in t):
                good.setdefault((n, j), []).append({k: v for k, v in t})
    print("components with j orthogonal A2 and no weight 1 root: {(weight, 3 p^2): number}")
    for k, v in good.items():
        print("  ", k, v)
    print("two theta coefficients (norm 1, norm 2) with c = norm 2 vectors of the shadow:", odd_theta()[0], "=> 24 (h1 + h2) = 2 N2 + c = 3 N2 + 48")
    print("M odd (system, u, most roots allowed, least roots needed):", odd_bound())
