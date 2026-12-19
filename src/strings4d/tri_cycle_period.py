"""Pure E6 cycle sums at the three branch points. External glue is not included."""

from cmath import exp
from math import pi

OMEGA = complex(-0.5, 3**0.5/2)
POINT = (2 + OMEGA)/3


def cycle_blocks(cut=6):
    """Truncate the six A5 integer coordinates and the A1 label at +/-cut."""
    if cut < 1:
        raise ValueError("positive cutoff required")
    labels = range(-cut, cut+1)
    blocks = []
    for sector in range(3):
        scalar = current = 0j
        for parity in (0, 1):
            residue = (2*sector + 3*parity) % 6
            # A5 weights m - residue/6 with sum(m) = residue.
            factor = {m: exp(1j*pi*OMEGA*(m-residue/6)**2) for m in labels}
            sums = {0: 1.}
            for _ in range(6):
                updated = {}
                for total, value in sums.items():
                    for m, weight in factor.items():
                        updated[total+m] = updated.get(total+m, 0j) + value*weight
                sums = updated
            for n in labels:
                if n % 2 == parity:
                    term = sums[residue]*exp(1j*pi*(OMEGA*n*n/2 + 2*POINT*n))
                    scalar += term
                    current += (n+2/3)*term
        blocks.append((scalar, current))
    return tuple(blocks)


def refined_blocks(cut=16):
    """Sum the twelve H classes with |p+beta/3|² <= cut, using exact shell bounds."""
    from math import isqrt

    from strings4d.niemeier_e6 import E6_CARTAN

    if cut < 1:
        raise ValueError("positive cutoff required")
    # Integer rows of L^T for the LDL^T decomposition, last coordinate first.
    lower, diagonal = E6_CARTAN.LDLdecomposition()
    rows = []
    for j in reversed(range(6)):
        denom = int(max(t.q for t in lower[:, j]))
        assert all(denom % t.q == 0 for t in lower[:, j])
        row = tuple(int(t*denom) for t in lower[j+1:, j])
        factor = diagonal[j, j]*120/denom**2
        assert factor.is_Integer
        rows.append((denom, row, int(factor)))
    charge = (1, -3, -1, -3, 1, 2)
    offset = (0, 0, 0, 0, -2, -2)
    sign = (1, -1, 0, -1, 1, 1)
    shells = {}

    def visit(sector, j, coords, remaining):
        if j < 0:
            parity = sum(s*((x-o-sector*c)//6) for x, o, c, s in
                         zip(coords, offset, charge, sign, strict=True)) % 2
            n = (coords[3]-coords[4]-coords[5]-4)//6
            key = (2*sector+parity, remaining, n)
            shells[key] = shells.get(key, 0)+1
            return
        denom, row, factor = rows[5-j]
        center = sum(a*x for a, x in zip(row, coords, strict=True))
        radius = isqrt(remaining//factor)
        high = (radius-center)//denom
        low = -((radius+center)//denom)
        start = low+(sector*charge[j]+offset[j]-low) % 6
        for x in range(start, high+1, 6):
            visit(sector, j-1, (x, *coords), remaining-factor*(denom*x+center)**2)

    budget = 120*36*cut
    for sector in range(6):
        visit(sector, 5, (), budget)
    blocks = [[0j, 0j] for _ in range(12)]
    for (index, remaining, n), count in shells.items():
        norm = (budget-remaining)/(120*36)-2*n/3-2/9
        term = count*exp(1j*pi*(OMEGA*norm+2*POINT*n))
        blocks[index][0] += term
        blocks[index][1] += (n+2/3)*term
    return tuple(map(tuple, blocks))
