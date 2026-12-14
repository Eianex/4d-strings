"""Exact kinematic checks on the mixed 6–3–2 channel of tilted Z6-II."""

from fractions import Fraction
from itertools import product

ORDER = 6
# Two external bosonized fermions, then the three internal complex planes.
TWIST6 = (0,0,1,2,-3)


def right_ground_charges(k, sector):
    """Minimal RNS charges and weights in the covariant NS or R convention."""
    if sector not in ("NS","R"):
        raise ValueError("sector must be NS or R")
    eta = tuple(k*a%ORDER for a in TWIST6[2:])
    boson = Fraction(sum(x*(6-x) for x in eta),72)
    ghost_bound = Fraction(1,2) if sector == "NS" else Fraction(5,8)
    # Represent q=m for NS and q=m+1/2 for R; use doubled denominators of 6.
    weights = []
    for m in product(*(range(-2-(k*a)//6,3-(k*a)//6) for a in TWIST6)):
        if sum(m)%2 != (sector == "NS"):
            continue
        v = tuple(6*n+3*(sector=="R")+k*a for n,a in zip(m,TWIST6,strict=True))
        h = boson+Fraction(sum(x*x for x in v),72)
        if h <= ghost_bound:
            weights.append((v,h))
    return tuple(weights)


def right_yukawa_triples(ns_power):
    """Neutral six-scaled H charges for one NS and two R massless vertices."""
    if ns_power not in (1,2,3):
        raise ValueError("NS leg must be one of the mixed sectors")
    states = [right_ground_charges(k,"NS" if k==ns_power else "R") for k in (1,2,3)]
    charges = (tuple(q for q,_ in triple) for triple in product(*states))
    return tuple(v for v in charges if all(sum(x) == 0 for x in zip(*v,strict=True)))


def symmetric_block_norm(p):
    """Norm in the common fixed-space coordinates, with F2=A2(2/3)^3."""
    return Fraction(4,3)*sum(p[i]**2+p[i]*p[i+1]+p[i+1]**2 for i in (0,2,4))


def _blocks(sector, sign=1):
    if sector == 1:
        points = ((1,1),(1,-2),(-2,1))
        return tuple(tuple(Fraction(sign*x,6) for x in p) for p in points)
    if sector == 3:
        return ((0,0),*(tuple(Fraction(s*x,2) for x in p)
                        for s in (-1,1) for p in ((1,1),(1,-2),(-2,1))))
    raise ValueError("use sector 1 or 3 for the fixed charged momenta")


def charged_one(signs):
    """The 27 lowest momenta of I*+h for a chiral shift."""
    return tuple(tuple(x for block in blocks for x in block)
                 for blocks in product(*(_blocks(1,s) for s in signs)))


def charged_three():
    """The 18 norm-one momenta of F3, before the final projection."""
    return tuple((0,)*i+block+(0,)*(4-i) for i in (0,2,4) for block in _blocks(3)[1:])


def in_shifted_fixed_two(p, signs):
    """2h has both coefficients equal to sign/3 in each F2 block."""
    return all((x-Fraction(signs[i//2],3)).denominator == 1 for i,x in enumerate(p))


def neutral_pair_histogram(signs):
    """Count fixed g,g^3 pairs by the norm required of the g^2 charge."""
    histogram = {}
    accepted = []
    for p,r in product(charged_one(signs),charged_three()):
        q = tuple(-x-y for x,y in zip(p,r,strict=True))
        norm = symmetric_block_norm(q)
        histogram[norm] = histogram.get(norm,0)+1
        if norm <= Fraction(2,3) and in_shifted_fixed_two(q,signs):
            accepted.append(q)
    return histogram,tuple(accepted)
