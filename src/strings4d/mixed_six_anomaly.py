"""Charge geometry of the 6A Leech chiral cubic anomaly."""

from itertools import combinations, product

from sympy import Matrix, Rational, zeros


def triplet_blocks(charges, inverse_gram):
    """Recover the three triplets from the actual charges, without choosing axes.

    Input charges are rows of coordinates in the dual invariant basis.
    Output is three lists of charge rows; the full shell is their Cartesian sum.
    """
    if len(charges) != 27 or len({tuple(w) for w in charges}) != 27:
        raise ValueError("expected 27 different charges")
    rows = [Matrix([w]) for w in charges]
    anchor = rows[0]

    def inner(w, v):
        return (w * inverse_gram * v.T)[0]

    neighbors = [w for w in rows[1:] if inner(w, anchor) == Rational(1, 6)]
    pairs = [(u, v) for u, v in combinations(neighbors, 2) if inner(u, v) == Rational(1, 6)]
    if len(neighbors) != 6 or len(pairs) != 3:
        raise ValueError("incompatible charge triangles")
    blocks = []
    for u, v in pairs:
        center = (anchor + u + v) / 3
        blocks.append([w - center for w in (anchor, u, v)])
    for i, triplet in enumerate(blocks):
        for j, other in enumerate(blocks):
            for a, b in product(range(3), repeat=2):
                expected = 0 if i != j else Rational(1, 9) if a == b else -Rational(1, 18)
                if inner(triplet[a], other[b]) != expected:
                    raise ValueError("triplet Gram is not orthogonal of rank six")
    if {tuple(sum(q, zeros(1, 6))) for q in product(*blocks)} != {tuple(w) for w in rows}:
        raise ValueError("the triplets do not span the given shell")
    return blocks


def fixed_charge_shell(model, k, shift, bound):
    """Full exact shell of g-fixed momenta of (Gamma^g^k)* + k h.

    Rows are gauge charges paired with the original invariant basis, not
    integer labels in the shifted shell. Uses a rational center and no
    floating-point radius test.
    """
    from math import isqrt

    from strings4d.z6ii_chirality import _reduced, fixed_momentum_lattice, invariant_basis

    b, _ = invariant_basis(model, 1)
    f = fixed_momentum_lattice(model, k)
    gram = f * model.form * f.T
    tm, reduced = _reduced(gram)
    f = tm * f
    kh = k * Matrix([shift]) * b / 6
    center = kh * model.form * f.T * reduced.inv()
    lower, diag = reduced.LDLdecomposition(hermitian=False)
    coeffs = [0] * reduced.rows
    exact_bound = Rational(bound)

    def visit(i, remaining):
        if i < 0:
            row = Matrix([coeffs]) + center
            charge = tuple(row * f * model.form * b.T)
            yield charge, exact_bound - remaining
            return
        offset = center[i] + sum(
            (coeffs[j] + center[j]) * lower[j, i] for j in range(i + 1, reduced.rows)
        )
        a, d = map(int, offset.as_numer_denom())
        m2 = remaining * d * d / diag[i, i]
        num, den = map(int, m2.as_numer_denom())
        radius = isqrt(num // den)
        for z in range(-((radius + a) // d), (radius - a) // d + 1):
            coeffs[i] = z
            yield from visit(i - 1, remaining - diag[i, i] * (z + offset) ** 2)

    return dict(visit(reduced.rows - 1, exact_bound))


def g3_fixed_massless_fibre(model, shift):
    """Trace dimensions for the half-turn momenta fixed by the full order-six action."""
    # Bare twisted vacuum at norm one; eight frequency-half oscillators at
    # zero, each with degeneracy two. Any other norm would be unaccounted for.
    dims = {0: 16, 1: 2}
    return {q: dims[n] for q, n in fixed_charge_shell(model, 3, shift, 1).items()}


def charged_half_turn_exponents(gram, shift, charges):
    """Exact unsigned Tr(g) exponents for the two Ramond helicities of g^3.

    The return order is (+1/2, -1/2), in turns. The magnitudes are one.
    This is relative to the neutral bare character at insertion +1, with
    spatial label -3 and left times conjugate right conventions.
    """
    from strings4d.mixed_six_g3_character import half_turn_gauss_data, neutral_half_turn_character

    h = Matrix([shift]) / 6
    gi = gram.inv()
    neutral, _ = neutral_half_turn_character(gram, [shift])
    _, two = half_turn_gauss_data(gram)
    for charge in charges:
        q = Matrix([charge])
        w = q * gi
        mu = w + 3 * h
        assert tuple(x % 1 for x in mu) in two
        assert (w * gram * w.T)[0] == 1
        # The finite Fourier coefficient changes by -3(mu^2-(3h)^2)/2.
        # The characteristic changes by (w,h) at insertion +1.
        phase = (neutral - Rational(3, 2) - 8 * (q * h.T)[0]) % 1
        # Removing the fermion sign, H(+1/2)-H_NS pairs trivially with
        # the right shift, and H(-1/2)-H_NS has pairing +1/3.
        yield charge, (phase, (phase - Rational(1, 3)) % 1)
