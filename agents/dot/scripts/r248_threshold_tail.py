"""Exact low-energy coefficient cancellation and a rational bound on higher energies."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import isqrt

import sympy as sp
from r248_plane2_probe import benchmark, lattice_two

from strings4d.leech import short_vectors_exact


def convolve(a, b, cap, order):
    out = defaultdict(F)
    for (x, i), u in a.items():
        for (y, j), v in b.items():
            if x + y <= cap:
                out[x + y, (i + j) % order] += u * v
    return {k: v for k, v in out.items() if v}


def lattice_terms(lat, forms, cap, order, moment="difference", moment_block=2):
    form = lat["form"]
    pieces = lat["comp"]
    grams = [k * form * k.T * (-1 if j == 4 else 1) for j, k in enumerate(pieces)]
    # Multiply the colour and weak Cartan vectors by 6 to get exact integer labels.
    roots = sp.Matrix([[int(round(6 * x)) for x in row] for row in forms[:2]])
    assert roots * form * roots.T == 36 * sp.diag(2, 2)
    assert all(
        (roots * form * p.T).is_zero_matrix for j, p in enumerate(pieces) if j != moment_block
    )

    @cache
    def block(j, offsets, inserted):
        g = [[F(x) for x in row] for row in grams[j].tolist()]
        off = tuple(map(F, offsets))
        h = tuple(map(F, (order * lat["W"] * form * pieces[j].T)))
        a, b = [tuple(map(F, row)) for row in (roots * form * pieces[j].T).tolist()]
        # Scale by the common denominator once, so the inner loop is integer-only.
        den = int(sp.ilcm(1, *(x.denominator for x in off)))
        gd = int(sp.ilcm(1, *(x.denominator for row in g for x in row)))
        hd = int(sp.ilcm(1, *(x.denominator for x in h)))
        gi = [[int(x * gd) for x in row] for row in g]
        hi = [int(x * hd) for x in h]
        assert all(x.denominator == 1 for x in a + b)
        ai, bi = tuple(map(int, a)), tuple(map(int, b))
        ci = [int(x * den) for x in off]
        out = defaultdict(int)
        for z in short_vectors_exact(g, 2 * cap, [-x for x in off]):
            v = [yi * den + xi for yi, xi in zip(z, ci, strict=True)]
            if inserted:
                p, rem = divmod(sum(x * y for x, y in zip(hi, v, strict=True)), hd * den)
                assert rem == 0
            else:
                p = 0
            norm = sum(
                x * sum(y * t for y, t in zip(row, v, strict=True))
                for x, row in zip(v, gi, strict=True)
            )
            if j == moment_block:
                u, w = (sum(x * y for x, y in zip(row, v, strict=True)) for row in (bi, ai))
                weight = {"difference": u * u - w * w, "weak": w * w, "count": 1}[moment]
            else:
                weight = 1
            if weight:
                out[F(norm, 2 * gd * den**2), p % order] += weight
        return {
            key: F(value, 144 * den**2) if j == moment_block and moment != "count" else F(value)
            for key, value in out.items()
            if value
        }

    total = defaultdict(lambda: [F(0)] * order)
    for name, sign in (("untwisted", -1), ("twisted", 1)):
        for coset in lat[name]:
            left = block(2, coset[2], sign < 0)
            for j in (0, 1, 3):
                left = convolve(left, block(j, coset[j], sign < 0), cap, order)
            for (r, pr), nr in block(4, coset[4], sign < 0).items():
                for (left_power, pl), nl in left.items():
                    assert (order * (left_power - r)).denominator == 1
                    if sign < 0:
                        assert (left_power - r).denominator == 1
                    if left_power + r <= cap and (left_power - r).denominator == 1:
                        total[left_power, r][(pl + pr) % order] += sign * nr * nl
    return total


def low_terms(lat, forms, cap, order):
    total = lattice_terms(lat, forms, cap, order)
    # Test the lattice polynomial before multiplying by the common oscillator factor.
    assert total and all(len(set(coeff)) == 1 for coeff in total.values())
    return len(total)


def exp_lower(x, terms):
    y = result = F(1)
    for k in range(1, terms + 1):
        y *= x / k
        result += y
    return result


def ceiling(x, scale=1000):
    return F(-((-x * scale) // 1), scale)


def tail_bound(lat, cap, order):
    # q magnitudes use x=2*pi*tau2 >= 27/5. At x*=2, the oscillator
    # partition is < exp(5) and l*exp(-l/2) < 1 bounds the charge moment.
    # With the vacuum shift, the base factor is therefore < exp(7) < 1100.
    z = F(1)
    for j, k in enumerate(lat["comp"]):
        gram = k * lat["form"] * k.T * (-1 if j == 4 else 1)
        _, diag = gram.LDLdecomposition(hermitian=False)
        for d in map(F, diag.diagonal()):
            y = F(3, 4) * d  # exp(-3*d*z^2/4)
            # Shifted theta max at zero by Poisson. Bound the centered
            # sum by a geometric series or the integral test.
            p = 1 / exp_lower(y, 16)
            big = F(22, 7) / y
            theta = min(ceiling(1 + 2 * p / (1 - p**3)), 1 + F(1 + isqrt((big * 10**6) // 1), 1000))
            z *= theta
    weights = (len(lat["untwisted"]) + len(lat["twisted"])) * (4 if order == 2 else 3)
    orbit = 6 if order == 2 else 3
    x0 = F(27, 5)
    integral = 1 / (x0 * (cap - 1) * exp_lower((x0 - 2) * (cap - 1), 80))
    # Divide by 4*pi > 12 and by the orbit normalization.
    return weights * z * 1100 * integral / (orbit * 12)


def check():
    model, shift, forms = benchmark()
    total = F(0)
    for order, power in ((2, 3), (3, 2)):
        lat = lattice_two(model, shift, power=power, exact=True)
        assert tuple(map(len, (lat["untwisted"], lat["twisted"]))) == (
            (9, 36) if order == 2 else (12, 108)
        )
        cap = 9
        bound = tail_bound(lat, cap, order)
        total += bound
        print(order, "rigorous bound", float(bound), flush=True)
        print(order, "checked exponent pairs", low_terms(lat, forms, cap, order), flush=True)
    assert total < F(1, 100)
    print("Combined absolute upper bound:", float(total))


if __name__ == "__main__":
    check()
