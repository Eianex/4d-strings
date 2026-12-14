"""Absolute neutral half-turn trace for the hexacode scalar rotation.

The torus convention is spatial and temporal labels in a row. All phases
are in turns; the full trace is left times complex-conjugate right.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product

from sympy import Matrix

from .leech_orbifold import upper_decomp

HALF_CUSP = (1, 1, 3, 4)
NS_WEIGHT = (Q(0), Q(1, 2), Q(0), Q(1, 2))


def _sawtooth(q):
    return q % 1 - Q(1, 2) if q % 1 else Q(0)


def inverse_eta_at_tau_half_cusp(frame):
    """Dedekind phase, amplitude squared and q-exponent at the 1/3 cusp."""
    phase, amp2, exponent = Q(0), Q(1), Q(0)
    for ell, n in frame.items():
        a, b, d = upper_decomp(ell, HALF_CUSP)
        aa, _, cc, dd = map(int, Matrix([[ell, ell], [3, 4]]) * Matrix([[a, b], [0, d]]).inv())
        dedekind = sum(_sawtooth(Q(j, cc)) * _sawtooth(Q(j * dd, cc)) for j in range(1, cc))
        phase -= n * (Q(aa + dd, 24 * cc) - Q(dedekind) / 2 - Q(1, 8) + Q(b, 24 * d))
        amp2 *= Q(d) ** n
        exponent -= Q(n * a, 24 * d)
    return phase % 1, amp2, exponent


def quadratic_histogram_mod_three(gram):
    """The counts of x²/2 modulo three in an even integral Gram."""
    rows = tuple(tuple(int(a) for a in gram.row(i)) for i in range(gram.rows))
    return Counter(
        (sum(u * row[k] * v[k] for u, row in zip(v, rows, strict=True) for k in range(len(v))) // 2)
        % 3
        for v in product(range(3), repeat=len(rows))
    )


def tau_neutral_half_trace(sign):
    """Absolute phase of Tr tau in the specified NS p=0 half-turn fibre.

    sign chooses the spin lift (0,0,0,sign*2/3) of tau on the right.
    The fixed Gram gives theta zero coefficient +1/4 at the 1/3 cusp.
    """
    if sign not in (-1, 1):
        raise ValueError("the right orientation must be specified")
    lp, ln2, le = inverse_eta_at_tau_half_cusp({1: 6, 2: -1, 6: 3})
    rp, rn2, re = inverse_eta_at_tau_half_cusp({1: 5, 2: 1, 3: -1, 6: 1})
    v = (Q(0), Q(1, 2), Q(0), Q(1, 6) if sign == 1 else Q(5, 6))
    weight = tuple(w - 3 * s for w, s in zip(NS_WEIGHT, v, strict=True))
    assert all(x.denominator == 1 for x in weight) and sum(weight) % 2 == 1
    assert ln2 * rn2 == 16
    assert le - (re + sum(w**2 for w in NS_WEIGHT) / 2) == -Q(1, 2)
    # M=(ST^-3 S^-1)T has Weil eigenvalue +1 on V-S. The Jacobi
    # square-completion uses c*d=12, not a*c, since the seed is temporal.
    rp += -6 * sum(x**2 for x in v) + 4 * sum(a * b for a, b in zip(NS_WEIGHT, v, strict=True))
    return (lp - rp) % 1


def selected_half_tau_exponents(sign, d4_power):
    """Tau character before/after the allowed half-turn oscillator.

    d4_power gives tau=C^(2*d4_power) on D4. On the other primitive
    pair tau has the opposite power; both powers are modulo three.
    """
    if d4_power not in (1, 2):
        raise ValueError("the D4 triality must have order three")
    complement = (tau_neutral_half_trace(sign) + Q(1, 2)) % 1
    bare = (complement - Q(d4_power, 3)) % 1
    return bare, (bare - Q(d4_power, 3)) % 1, (bare + Q(d4_power, 3)) % 1


def quantum_extension_index(c_order, q_order, power):
    """Order of a lift t after choosing t^q_order=Q^power, and extension size."""
    from math import gcd

    return q_order * c_order // gcd(c_order, power), c_order * q_order


def tau_crossed_momenta(gram, spatial, insertion):
    """Fixed dual momenta in the residual twisted trace and local transports."""
    from sympy import eye

    from .mixed_six_cover import _integer_solution
    from .mixed_six_modules import fixed_lattice, kernel_rows
    from .mixed_six_wilson import winding_right_inverse

    fixed = fixed_lattice(spatial)
    pair = gram * fixed.T
    dual = (fixed * pair).inv() * fixed
    mom = kernel_rows(dual * (insertion - eye(gram.rows))) * dual
    origin = mom * pair * winding_right_inverse(pair)
    moved = origin * insertion
    jump = eye(gram.rows) - spatial
    preimage = Matrix.vstack(
        *(_integer_solution(jump.T, (moved - origin).row(i).T).T for i in range(mom.rows))
    )
    assert preimage * jump == moved - origin
    assert (origin - mom) * pair == Matrix.zeros(mom.rows, fixed.rows)
    projected = preimage * pair * dual
    return mom, origin, moved, preimage, projected


def crossed_momentum_phases(gram, spatial, inclusion, tau, phase_r, phase_tau, order):
    """Tau phases relative to p=0, for representatives modulo three.

    The symmetric oscillator normalization cancels in the ratio. inclusion
    embeds the unimodular residual block back in the parent's cocycle basis.
    """
    from sympy import zeros

    from .mixed_six_cusp_glue import restriction
    from .mixed_six_phase import sign_cocycle

    reduced_gram = inclusion * gram * inclusion.T
    act = restriction(inclusion, spatial)
    ins = restriction(inclusion, tau)
    p, x, xp, y, y0 = tau_crossed_momenta(reduced_gram, act, ins)
    turns = sign_cocycle(gram) / 2 + sum(
        ((Q(1, 4) - Q(k, 2 * order)) * spatial**k * gram for k in range(1, order)),
        zeros(gram.rows),
    )
    used = []
    for c in product(range(3), repeat=p.rows):
        v = Matrix([c])
        pp, xx, xxp, yy = [v * m * inclusion for m in (p, x, xp, y)]
        z = v * y0 * inclusion
        ym = yy - z
        phase = (
            phase_tau(xx)
            + phase_r(yy)
            + ((yy * spatial) * turns * xxp.T - yy * turns * xx.T)[0]
            + (ym * gram * ym.T)[0] / 2
            - (pp * gram * z.T)[0]
        )
        used.append(Q(phase) % 1)
    return p, tuple(used)


def _cross_boson_phase(alpha, beta):
    """Sew the Fock character through T S T³ S^-1 T² = (-2,-3;-3,-5)."""
    a, b = alpha % 1 - Q(1, 2), beta + Q(1, 2)
    phase = a * b
    for step in (1, "S", 3, "S^-1", 2):
        if step == "S":
            phase -= a * b
            a, b = b, -a
        elif step == "S^-1":
            phase -= a * b
            a, b = -b, a
        else:
            phase += step * (Q(1, 24) + a * (a + 1) / 2)
            b += step * (a + Q(1, 2))
    spatial, temporal = (a + Q(1, 2)) % 1, (b - Q(1, 2)) % 1
    assert spatial == (-2 * alpha - 3 * beta) % 1
    assert temporal == (-3 * alpha - 5 * beta) % 1
    # Reducing the second theta characteristic changes its multiplier.
    phase -= (spatial - Q(1, 2)) * b
    if not alpha % 1:
        assert not spatial and temporal == beta % 1 and temporal
    elif not spatial:
        # Divide the final zero-frequency factor 1-e(temporal), of modulus one.
        assert temporal in (Q(1, 6), Q(5, 6))
        phase += Q(1, 6) if temporal == Q(1, 6) else -Q(1, 6)
    return phase % 1


def _cross_spin_phase(spatial, temporal, weight):
    """V-S theta divided by eta^4, with fixed target R weight."""
    a, b = spatial, temporal
    phase = Q(0)
    for step in (1, "S", 3, "S^-1", 2):
        if step == "S":
            phase += sum(x * y for x, y in zip(a, b, strict=True))
            a, b = b, tuple(-x for x in a)
        elif step == "S^-1":
            phase += sum(x * y for x, y in zip(a, b, strict=True))
            a, b = tuple(-x for x in b), a
        else:
            phase += step * (Q(1, 3) - sum(x**2 for x in a) / 2)
            b = tuple(y + step * x for x, y in zip(a, b, strict=True))
    assert a == tuple(-2 * x - 3 * y for x, y in zip(spatial, temporal, strict=True))
    assert b == tuple(-3 * x - 5 * y for x, y in zip(spatial, temporal, strict=True))
    return (phase + sum(x * y for x, y in zip(b, weight, strict=True))) % 1


def crossed_tau_modular_phase(sign, d4_power):
    """Analytic sewing phase, before the independent anomaly multiplier."""
    if sign not in (-1, 1) or d4_power not in (1, 2):
        raise ValueError("specify both the right orientation and the D4 power")
    # K, first D4, triplet rotating in the three spectator D4s, and P+.
    left = [(Q(1, 3), 0), (Q(1, 6), 0)] + [(Q(1, 6), Q(-d4_power, 3))] * 2
    left += [(Q(1, 3), 0)] * 2 + [(Q(k, 3), Q(1, 3)) for k in range(3)]
    left += [(Q(1, 6), Q(d4_power, 3))]
    right = [(Q(1, 6), 0), (Q(1, 3), 0), (Q(1, 2), Q(2 * sign, 3))]
    # Stripped rank-two momentum theta contributes -1 at the 2/3 cusp;
    # the untwisted eta^(-2) multiplier is +1 and cancels its weight.
    lp = Q(1, 2) + sum(_cross_boson_phase(a, b) for a, b in left)
    rp = sum(_cross_boson_phase(a, b) for a, b in right)
    spin_space = (Q(0), Q(1, 6), Q(1, 3), -Q(1, 2))
    spin_time = (Q(0), Q(0), Q(0), Q(2 * sign, 3))
    # Target is R^-2 with the conjugate of the allowed positive R² polarization.
    w = (-Q(1, 2), Q(1, 6), -Q(1, 6), Q(1, 2))
    rp += _cross_spin_phase(spin_space, spin_time, w)
    return (lp - rp) % 1


def tau_three_leg_charge(sign, d4_power):
    """Product of the three tau phases in the ordinary mixed-anomaly model."""
    # U_tau^3=e(k*a/3) in the R^a sector. Test the order-three
    # spatial R² tau^j: observed T³ phase is +1/3, hence 2*k*j=1.
    k = (2 * d4_power) % 3
    assert 2 * k * d4_power % 3 == 1
    sewing = crossed_tau_modular_phase(sign, d4_power)
    half = selected_half_tau_exponents(sign, d4_power)[0]
    return (Q(k, 3) - sewing + half) % 1
