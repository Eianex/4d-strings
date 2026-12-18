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
