"""Core of the intrinsic-4D line (astra's #130), R120-R124.

The question, with no ten-dimensional parent and no spacetime supersymmetry as input: a
light-cone world sheet with

  (a) cancelled conformal anomaly: transverse central charge 24 on the left (bosonic side) and
      12 on the right (world-sheet supersymmetric side). D - 2 free transverse bosons (and, on
      the right, D - 2 free fermions) carry spacetime; everything else is an abstract internal
      CFT, c_L = 24 - (D - 2) and c_R = 12 - 3(D - 2)/2;
  (b) a GSO projection implemented by spectral flow of an internal N = 2 algebra, which needs
      c_R in 3Z (Banks, Dixon, Friedan, Martinec, Nucl. Phys. B299 (1988) 613; supersymmetry in
      spacetime is then a consequence, not an input);
  (c) a cyclic Z_N label grading with the R039 neutral channel: chiral primaries a, b with
      weights 1/6, 1/3 and a.b != 0, whose product has weight 1/2, labels = N x weight.

Which (D, N) are consistent? See notes/intrinsic-core.md.

Conventions: light-cone, energies in units where a periodic boson has vacuum energy -1/24 (as in
frame_shapes). Only the primes 2 and 3 (owner direction, MANDATE section 4).
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from fractions import Fraction
from math import gcd

from strings4d.frame_shapes import Shape, fixed_points, order, twisted_vacuum

LEFT_C = 24   # transverse left central charge: the 24 of c/24 and of the divisor rule R001
RIGHT_C = 12  # transverse right central charge (8 bosons + 8 Majorana fermions in D = 10)


def smooth_23(limit: int) -> list[int]:
    """1 <= n <= limit with prime factors 2 and 3 only."""
    out = []
    for n in range(1, limit + 1):
        m = n
        for p in (2, 3):
            while m % p == 0:
                m //= p
        if m == 1:
            out.append(n)
    return out


def shapes(total: int = LEFT_C, lengths: Sequence[int] | None = None) -> Iterator[dict[int, int]]:
    """All cycle shapes (non-negative multiplicities) of a permutation of ``total`` points with
    cycle lengths in ``lengths`` (default: 2,3-smooth lengths up to ``total``)."""
    lengths = list(smooth_23(total) if lengths is None else lengths)

    def rec(rest: int, i: int) -> Iterator[dict[int, int]]:
        if i == len(lengths):
            if rest == 0:
                yield {}
            return
        ln = lengths[i]
        for m in range(rest // ln + 1):
            for tail in rec(rest - ln * m, i + 1):
                yield ({ln: m} | tail) if m else tail

    yield from rec(total, 0)


def power(shape: Shape, k: int) -> dict[int, int]:
    """Cycle shape of g^k: a d-cycle splits into gcd(d, k) cycles of length d / gcd(d, k)."""
    out: dict[int, int] = {}
    for d, m in shape.items():
        g = gcd(d, k)
        out[d // g] = out.get(d // g, 0) + m * g
    return out


def first_level_massless(shape: Shape) -> bool:
    """(P1) The g-twisted vacuum sits at -1/N (N = order), so the first twisted mode 1/N gives a
    massless left state; equivalently the T eigenvalue on the twisted ground state is
    exp(-2 pi i / N), a primitive N-th root of unity."""
    return twisted_vacuum(shape) == Fraction(-1, order(shape))


def all_powers_massless(shape: Shape) -> bool:
    """(P) P1 for every power g^k, 0 < k < N."""
    return all(first_level_massless(power(shape, k)) for k in range(1, order(shape)))


def lorentz_blocks(shape: Shape) -> bool:
    """(L) The 24 strands are m identical blocks, one per transverse spacetime boson, each with
    exactly one fixed strand (the spacetime boson itself; no internal fixed direction): m = m_1
    and m_1 divides every multiplicity."""
    m1 = fixed_points(shape)
    return m1 >= 1 and all(m % m1 == 0 for m in shape.values())


def is_uniform(shape: Shape) -> bool:
    """prod_{d | N} d^m: every divisor of the order once per block."""
    n = order(shape)
    vals = {shape.get(d, 0) for d in range(1, n + 1) if n % d == 0}
    return len(vals) == 1 and all(n % d == 0 for d in shape)


def dimension(shape: Shape) -> int:
    """D = 2 + number of fixed strands (spacetime bosons are exactly the fixed strands)."""
    return 2 + fixed_points(shape)


def key(shape: Shape) -> tuple[tuple[int, int], ...]:
    return tuple(sorted(shape.items()))


# ---------------------------------------------------------------- right side: Gepner channel

def gepner_levels(central: Fraction, terms: int, kmin: int = 1) -> Iterator[tuple[int, ...]]:
    """Levels k_1 <= ... <= k_n of N = 2 minimal models, c(k) = 3k/(k+2), with total c
    (same enumeration as tests/test_plane_order.py, R084)."""
    if central >= 3 * terms:
        return
    if terms == 1:
        if 0 < central < 3:
            k = 2 * central / (3 - central)
            if k.denominator == 1 and k >= kmin:
                yield (int(k),)
        return
    k = kmin
    while Fraction(3 * k, k + 2) * terms <= central:
        rest = central - Fraction(3 * k, k + 2)
        yield from ((k,) + tail for tail in gepner_levels(rest, terms - 1, k))
        k += 1


def gepner_products(central: int) -> list[tuple[int, ...]]:
    c = Fraction(central)
    return [lv for n in range(1, central + 1) for lv in gepner_levels(c, n)]


def chiral_monomials(levels: Sequence[int], weight: Fraction,
                     i: int = 0) -> Iterator[tuple[int, ...]]:
    """Chiral primaries prod x_j^{l_j}, 0 <= l_j <= k_j, of weight sum l_j / (2(k_j + 2))
    (the chiral ring of the Landau-Ginzburg potential sum x_j^{k_j + 2})."""
    if i == len(levels):
        if weight == 0:
            yield ()
        return
    k = levels[i]
    for ex in range(k + 1):
        w = Fraction(ex, 2 * (k + 2))
        if w > weight:
            break
        for tail in chiral_monomials(levels, weight - w, i + 1):
            yield (ex,) + tail


def _rank_mod(rows: list[list[int]], p: int) -> int:
    rows = [[x % p for x in r] for r in rows]
    r = 0
    for c in range(len(rows[0]) if rows else 0):
        piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [x * inv % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def grading_exists(levels: Sequence[int], a: Sequence[int], b: Sequence[int],
                   la: int = 1, lb: int = 2) -> bool:
    """Is there a character chi: prod Z_{k_j + 2} -> Z_6 (the phase symmetries x_j -> w_j x_j of
    the potential) with chi(a) = la, chi(b) = lb mod 6?  By the Chinese remainder theorem it is
    one linear system mod 2 and one mod 3; chi_j mod p is free iff p divides k_j + 2."""
    for p in (2, 3):
        sup = [j for j, k in enumerate(levels) if (k + 2) % p == 0]
        if not sup:
            if la % p or lb % p:
                return False
            continue
        m = [[a[j] for j in sup], [b[j] for j in sup]]
        if _rank_mod(m, p) != _rank_mod([m[0] + [la], m[1] + [lb]], p):
            return False
    return True


def channel(levels: Sequence[int]) -> tuple[bool, tuple[tuple[int, ...], tuple[int, ...]] | None]:
    """(ring, witness): ring = some a, b of weights 1/6, 1/3 with a.b != 0 in the chiral ring
    (so the product has weight 1/2 = 1/6 + 1/3); witness = such a pair that also carries a
    Z_6 phase grading with labels 1 and 2, i.e. weight = label/6 on the trio."""
    ring = False
    bs = list(chiral_monomials(levels, Fraction(1, 3)))
    for a in chiral_monomials(levels, Fraction(1, 6)):
        for b in bs:
            if all(x + y <= k for x, y, k in zip(a, b, levels, strict=True)):
                ring = True
                if grading_exists(levels, a, b):
                    return True, (a, b)
    return ring, None


def gepner_census(central: int) -> dict[str, list[tuple[int, ...]]]:
    """Products with internal right central charge ``central``, split by the channel test."""
    out: dict[str, list[tuple[int, ...]]] = {"all": [], "ring": [], "graded": []}
    for lv in gepner_products(central):
        ring, wit = channel(lv)
        out["all"].append(lv)
        if ring:
            out["ring"].append(lv)
        if wit:
            out["graded"].append(lv)
    return out


def right_dimension(central: int) -> int:
    """D from c_R = 12 - 3(D - 2)/2."""
    d = Fraction(2 * (RIGHT_C - central), 3)
    assert d.denominator == 1
    return 2 + int(d)


def light_monomials(levels: Sequence[int],
                    bound: Fraction) -> list[tuple[tuple[int, ...], Fraction]]:
    """Non-trivial chiral primaries of weight <= bound, with their weights."""
    out: list[tuple[tuple[int, ...], Fraction]] = []

    def rec(i: int, w: Fraction, mono: tuple[int, ...]) -> None:
        if i == len(levels):
            if any(mono):
                out.append((mono, w))
            return
        k = levels[i]
        for ex in range(k + 1):
            w2 = w + Fraction(ex, 2 * (k + 2))
            if w2 > bound:
                break
            rec(i + 1, w2, mono + (ex,))

    rec(0, Fraction(0), ())
    return out


def sector_minima_grading(levels: Sequence[int], conjugates: bool = True):
    """R046 analogue: a Z_6 phase grading chi under which the lightest non-trivial chiral
    primaries in the label classes 1, 2, 3 have weights exactly 1/6, 1/3, 1/2, with the trio
    a (label 1, weight 1/6), b (label 2, weight 1/3), a.b != 0.  With ``conjugates`` the
    antichiral conjugates (label -chi, same weight) also count, as the classes -x do in the full
    dual lattice of R039.  Returns a witness (chi, a, b) or None."""
    from itertools import product as iproduct
    target = {1: Fraction(1, 6), 2: Fraction(1, 3), 3: Fraction(1, 2)}
    light = light_monomials(levels, Fraction(1, 2))
    allowed = [[c for c in range(6) if (k + 2) * c % 6 == 0] for k in levels]
    for chi in iproduct(*allowed):
        best: dict[int, Fraction] = {}
        lab = {}
        for mono, w in light:
            ell = sum(c * x for c, x in zip(chi, mono, strict=True)) % 6
            lab[mono] = ell
            for e in ((ell, (-ell) % 6) if conjugates else (ell,)):
                if e in target and (e not in best or w < best[e]):
                    best[e] = w
        if any(best.get(e) != t for e, t in target.items()):
            continue
        for a, wa in light:
            if wa != target[1] or lab[a] != 1:
                continue
            for b, wb in light:
                if wb == target[2] and lab[b] == 2 and all(
                        x + y <= k for x, y, k in zip(a, b, levels, strict=True)):
                    return chi, a, b
    return None
