"""Checks for reports/core-review24.md (enemy reading of the fourth edition of the law).

1. Fast spin 1/2 in D = 4..12: signs of turn over the planes across the flight. Rotations of the
   directions across the flight act as signed permutations of the axes with determinant +1. The
   program closes the sign vectors under them and asks whether the antiparticle (all signs changed)
   can have the spin state of the particle.
2. F4: the ratio gravity / weak force between two W, and the weak force at the string.

Run: python agents/opus-5.5-high/scripts/core_review24.py   (less than a second)
"""

import math
from itertools import product


def orbits(across):
    """Orbits of (+-1)^planes under rotations of `across` directions."""
    n, odd = divmod(across, 2)
    left, out = set(product((1, -1), repeat=n)), []
    while left:
        orb, todo = set(), [next(iter(left))]
        while todo:
            s = todo.pop()
            if s in orb:
                continue
            orb.add(s)
            # exchange of planes: always a rotation (determinant +1)
            todo += [s[:i] + (s[i + 1], s[i]) + s[i + 2:] for i in range(n - 1)]
            # turning over one axis of a plane changes its sign; it needs a second axis:
            # one of another plane, or the axis left over when `across` is odd
            for i in range(n):
                if odd:
                    todo.append(s[:i] + (-s[i],) + s[i + 1:])
                for j in range(i + 1, n):
                    todo.append(tuple(-x if k in (i, j) else x for k, x in enumerate(s)))
        out.append(orb)
        left -= orb
    return out


print("1. D, planes, axis left over, classes of spin state, sign of one plane is invariant,")
print("   antiparticle can share the spin state of the particle")
for D in range(2, 13):
    n, odd = divmod(D - 2, 2)
    orb = orbits(D - 2)
    one_plane = n > 0 and all(len({s[0] for s in o}) == 1 for o in orb)
    shared = all(tuple(-x for x in s) in o for o in orb for s in o)
    prod_ok = all(len({math.prod(s) for s in o}) == 1 for o in orb)
    assert shared == ((D - 2) % 4 != 2)
    assert n == 0 or prod_ok == (not odd)
    print(f"   {D:2d}  {n}  {odd}  {len(orb)}  {one_plane!s:5}  {shared}")

print("2. scale of the string, D = 4 numbers")
MW, MPL = 80.4, 2.435e18  # GeV; MPL = (8 pi G)^(-1/2)
aW = 1 / 30  # weak force at the mass of the W
g2 = 4 * math.pi * aW
ratio = MW**2 / MPL**2 / (2 * g2)
print(f"   gravity / weak between two W, G m^2 / alpha_W = {ratio:.1e}")
ms = math.sqrt(4 * math.pi / 25) * MPL  # 8 pi G / alpha' = g^2 k, k = 1 (hep-th/9602045)
print(f"   1/sqrt(alpha') = g M_Pl = {ms:.1e} GeV (g^2/4pi = 1/25, k = 1); m_W/M = {MW / ms:.1e}")
c = 3 / (12 * (2 * math.pi) ** 4)
g_s = math.sqrt(4 * math.pi / 25)
lim = c * g_s**5
print(f"   R15584 limit on m_W/M: c g^5 = {lim:.1e}; as gravity/weak, about (m_W/M)^2/2 = "
      f"{lim**2 / 2:.0e}")
gmin = (MW / ms / c) ** 0.2
print(f"   with m_W/M as ours the step needs g(string) > {gmin:.1e}, "
      f"alpha > {gmin**2 / 4 / math.pi:.0e}")

print("3. strength of a force goes as E^(D-4) at lowest order. With alpha_W(m_W) = 1/30:")
R = ms / MW
for D in (5, 6, 7, 8, 9, 10):
    print(f"   D = {D}: alpha at the string 10^{math.log10(aW) + (D - 4) * math.log10(R):.0f}; "
          f"largest M/m_W with alpha <= 1: {(1 / aW) ** (1 / (D - 4)):.1f}")
print("   the other way, alpha(string) = 1/25 gives at the W")
for D in (5, 6, 8, 10):
    print(f"   D = {D}: 10^{math.log10(1 / 25) - (D - 4) * math.log10(R):.0f}")
WIDTH = 2.085 / MW  # width of the W over its mass, a pure number (PDG values)
print(f"   W width / mass = {WIDTH:.3f}; bound (gravity/weak)^((D-4)/2):", ", ".join(
    f"D = {D}: 10^{(D - 4) / 2 * math.log10(ratio):.0f}" for D in (4, 5, 6, 8, 10)))
print(f"   D - 4 <= {2 * math.log(WIDTH) / math.log(ratio):.2f}")
print("4. counts: 6 x 3/2 =", 6 * 3 / 2, "; 12 - 9 = 3 < 8/2 = 4")
