# ruff: noqa: E501
"""One family is the spinor of m = 5 charge planes: which (m, D) are free of anomalies? (task origin)

Matter: one handedness in the spinor S+ of m planes (charges +-1/2, even number of minus signs), m odd (S+ complex), D = 4k (handedness flips under CPT). n = D/2 + 1 is odd.
Then ch_n(S+) = [prod 2 sinh(z_i/2)]_n / 2, because S- is the conjugate of S+. Exact, with z_i -> generic; the factorisation X4 = p1 - k sum z_i^2 is solved for k.
Run: python FILE
"""

import itertools

import sympy as sp

p1, p2, k = sp.symbols("p1 p2 k")
ROOF = {0: sp.Integer(1), 2: -p1 / 24, 4: (7 * p1**2 - 4 * p2) / 5760}


def ch(z, n):
    m = len(z)
    return sp.expand(sum(sum(s * v for s, v in zip(sg, z, strict=True)) ** n for sg in itertools.product((1, -1), repeat=m) if sp.prod(sg) == 1) / sp.Integer(2) ** n / sp.factorial(n))


def verdict(m, D):
    """'free', ('one B', k) or 'anomalous'. Five values of m >= 7 are reduced to a line z_i = fixed numbers times a few symbols: zero there is a necessary test, non-zero is a proof."""
    n = D // 2 + 1
    z = sp.symbols(f"z1:{m + 1}") if m <= 5 else [*sp.symbols("z1:4"), *range(1, m - 2)]
    parts = {g: ch(z, n - g) for g in ROOF if n - g >= 0}
    if not any(parts.values()):
        return "free"
    s2 = sum(v**2 for v in z)
    if parts.get(2, 0) == 0:                      # no p1 term: X4 X = I needs X = 0
        return "anomalous"
    if parts.get(4, 0) != 0:                      # p2 ch_{n-4} must be cancelled by X4 X with X containing p2, which then gives p1 p2
        return "anomalous"
    sol = sp.solve(sp.Poly(sp.expand(parts[0] - k * s2 * parts[2] / 24), *[v for v in z if isinstance(v, sp.Symbol)]).coeffs(), k)
    return ("one B", sol) if sol else "anomalous"


def table(ms=(1, 3, 5, 7), ds=(4, 8)):
    return {(m, D): verdict(m, D) for m in ms for D in ds}


if __name__ == "__main__":
    for key, v in table().items():
        print("m, D =", key, v)
    z = sp.symbols("z1:6")
    print("m = 5, first non-zero character:", sp.factor(ch(z, 5)))
