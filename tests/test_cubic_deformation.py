"""Symbolic checks for the residue with two order-two insertions."""

from itertools import combinations_with_replacement
from math import prod

from sympy import QQ, Matrix, Poly, Rational, expand, groebner, symbols, zeros


def test_involution_contraction_is_the_moving_determinant():
    size = 4
    entries = iter(symbols("m:10"))
    moving = zeros(size)
    exterior = zeros(2 * size)
    for i in range(size):
        moving[i, i] = next(entries)
        exterior[i, size + i] = moving[i, i]
        for j in range(i):
            value = next(entries)
            moving[i, j] = moving[j, i] = value
            exterior[i, size + j] = 2 * value
            exterior[j, i] = exterior[size + j, size + i] = value
    exterior -= exterior.T

    def top_coefficient(indices):
        if not indices:
            return 1
        first, *rest = indices
        return sum(
            (-1) ** position
            * exterior[first, second]
            * top_coefficient(rest[:position] + rest[position + 1 :])
            for position, second in enumerate(rest)
        )

    assert expand(top_coefficient(list(range(2 * size))) - moving.det()) == 0


def test_deformed_fixed_residue_has_perfect_degree_two_three_pairing():
    variables = symbols("u:5")
    loop = sum(variables[i] ** 2 * variables[(i + 1) % 5] for i in range(5))
    potential = 2 * sum(u**3 for u in variables) + Rational(1, 16) * loop
    ideal = groebner(
        [potential.diff(u) for u in variables], *variables, order="grevlex", domain=QQ
    )
    leading = tuple(p.LM(order=ideal.order).exponents for p in ideal.polys)

    def standard_monomials(degree):
        result = []
        for indices in combinations_with_replacement(range(5), degree):
            exponents = tuple(indices.count(i) for i in range(5))
            if not any(all(n >= m for n, m in zip(exponents, lm, strict=True)) for lm in leading):
                result.append(prod(variables[i] for i in indices))
        return result

    basis = [standard_monomials(d) for d in range(7)]
    assert [len(degree) for degree in basis] == [1, 5, 10, 10, 5, 1, 0]
    socle = basis[5][0]
    pairing = Matrix(
        [
            [
                Poly(ideal.reduce(left * right)[1], *variables, domain=QQ).coeff_monomial(socle)
                for right in basis[3]
            ]
            for left in basis[2]
        ]
    )
    assert pairing.det() != 0
