"""Connected covers for a product of geometric circles permuted by one generator."""

from math import gcd

SIX_A_INTERNAL_CYCLES = (2, 2, 3, 3, 6, 6)


def cyclic_cover(length: int, spatial: int, temporal: int) -> tuple[int, int, int, int]:
    """Return copy count and stabilizer basis (p, 0), (r, s) of a cycle."""
    copies = gcd(length, spatial, temporal)
    spatial_kernel = gcd(length, spatial)
    p = length // spatial_kernel
    s = spatial_kernel // copies
    r = next(r for r in range(p) if (spatial * r + temporal * s) % length == 0)
    return copies, p, r, s
