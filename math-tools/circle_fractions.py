"""Circle problem versus our fractions: small checks for notes/math/circle-fractions.md.

Author: opus-5.5-high (2026-12-29).  Run: python math-tools/circle_fractions.py

r_sq(n)  = number of integer pairs with a^2 + b^2 = n          (square grid)
r_hex(n) = number of integer pairs with a^2 + a b + b^2 = n    (triangular grid)
chi4, chi3 = +1, -1, 0 for remainders (1, 3, even) mod 4 and (1, 2, 0) mod 3.
"""

from __future__ import annotations

import math
from fractions import Fraction as F

import mpmath as mp
import numpy as np

CHI4 = (0, 1, 0, -1)
CHI3 = (0, 1, -1)


# ---------------------------------------------------------------- counting on the two grids
def shells(n_max: int, cross: int) -> np.ndarray:
    """Direct count of a^2 + cross*a*b + b^2 = n for n <= n_max (cross = 0 or 1)."""
    out = np.zeros(n_max + 1, dtype=np.int64)
    lim = math.isqrt(4 * n_max // 3 + 1) + 1
    b = np.arange(-lim, lim + 1, dtype=np.int64)
    for a in range(-lim, lim + 1):
        v = a * a + cross * a * b + b * b
        out += np.bincount(v[v <= n_max], minlength=n_max + 1)
    return out


def divisor_sum(n_max: int, weight) -> np.ndarray:
    """out[n] = sum over d | n of weight(d, n // d), exact integers."""
    out = np.zeros(n_max + 1, dtype=object)
    for d in range(1, n_max + 1):
        for e in range(1, n_max // d + 1):
            out[d * e] += weight(d, e)
    return out


def r_square(n: int) -> int:
    return 4 * sum(CHI4[d % 4] for d in range(1, n + 1) if n % d == 0)


def r_hex(n: int) -> int:
    return 6 * sum(CHI3[d % 3] for d in range(1, n + 1) if n % d == 0)


# ---------------------------------------------------------------- series in q^(1/den), exact ints
def mul(a: list[int], b: list[int], n: int) -> list[int]:
    """Exact product of two integer series, kept to n + 1 terms (one big-integer product)."""
    top = max(max(map(abs, a)), 1) * max(max(map(abs, b)), 1) * (n + 1)
    size = top.bit_length() // 8 + 2
    half = 1 << (8 * size - 1)

    def pack(v):
        pos = b"".join(max(x, 0).to_bytes(size, "little") for x in v)
        neg = b"".join(max(-x, 0).to_bytes(size, "little") for x in v)
        return int.from_bytes(pos, "little") - int.from_bytes(neg, "little")

    total = 2 * (n + 2) + max(len(a), len(b))
    bias = int.from_bytes(half.to_bytes(size, "little") * total, "little")
    raw = (pack(a) * pack(b) + bias).to_bytes(size * (total + 1), "little")
    return [int.from_bytes(raw[size * i : size * (i + 1)], "little") - half for i in range(n + 1)]


def power(a: list[int], k: int, n: int) -> list[int]:
    out = [1] + [0] * n
    while k:
        if k & 1:
            out = mul(out, a, n)
        a, k = mul(a, a, n), k >> 1
    return out


def lattice_series(n: int) -> dict[str, list[int]]:
    """Theta series of E6 (through A2 x A2 x A2) and E8 (through theta constants), direct count."""
    a = [int(x) for x in shells(n, 1)]
    # A2 weights of class 1 have norm 2/3 (3k + 1): half the points of the finer grid at 3k + 1
    fine = shells(3 * n + 3, 1)
    c = [0] + [int(fine[3 * k + 1]) // 2 for k in range(n)]  # c^3 starts at q^(3/3)
    c3 = power(c[1:], 3, n)  # q^1 taken out
    e6 = [x + 2 * (c3[i - 1] if i else 0) for i, x in enumerate(power(a, 3, n))]
    # E8 = (th3^8 + th4^8 + th2^8)/2 in q^(1/2); keep whole powers
    m = 2 * n
    th3 = [0] * (m + 1)
    for k in range(-math.isqrt(m), math.isqrt(m) + 1):
        th3[k * k] += 1
    p3 = power(th3, 8, m)
    odd = [0] * (n + 1)  # th2 = 2 q^(1/8) sum q^(k(k+1)/2)
    k = 0
    while k * (k + 1) // 2 <= n:
        odd[k * (k + 1) // 2] = 1
        k += 1
    p2 = [256 * x for x in power(odd, 8, n)]
    e8 = [p3[2 * i] + (p2[i - 1] // 2 if i else 0) for i in range(n + 1)]
    return {"E6": e6, "E8": e8}


# ---------------------------------------------------------------- waves
def hardy_waves(t: float, shell: np.ndarray, scale: float) -> float:
    """sqrt(t) sum_m r(m) J1(2 pi sqrt(scale m t)) / sqrt(m), smoothed (Riesz weight, order 2)."""
    from scipy.special import j1

    m = np.nonzero(shell)[0][1:]
    w = (1 - m / len(shell)) ** 2
    return float(
        math.sqrt(t) * np.sum(w * shell[m] * j1(2 * np.pi * np.sqrt(scale * m * t)) / np.sqrt(m))
    )


# ---------------------------------------------------------------- energies of turned planes
def turn_energy(x: F) -> F:
    """Extra zero-point energy of one complex boson turned by the fraction x: x(1 - x)/2."""
    x = x % 1
    return x * (1 - x) / 2


def turn_energy_waves(x: float, terms: int) -> float:
    n = np.arange(1, terms + 1)
    return 1 / 12 - float(np.sum(np.cos(2 * np.pi * n * x) / n**2)) / (2 * np.pi**2)


# ---------------------------------------------------------------- the torus threshold as a grid sum
def torus_l(tau) -> mp.mpf:
    """-log(Im tau |eta(tau)|^4)."""
    q = mp.exp(2j * mp.pi * tau)
    eta = mp.exp(2j * mp.pi * tau / 24) * mp.qp(q)
    return -mp.log(mp.im(tau) * abs(eta) ** 4)


def l_from_constant(const, y) -> mp.mpf:
    """L from c = lim [ (y/pi) sum_{0<n<=N} r(n)/n - log N ]:  L = c - 2 gamma + log(4 y)."""
    return const - 2 * mp.euler + mp.log(4 * y)


def direct_constant(shell: np.ndarray, y: float) -> float:
    n = np.arange(1, len(shell))
    return y / math.pi * math.fsum(shell[1:] / n) - math.log(len(shell) - 1)


def ewald_constant(shell: np.ndarray, y, terms: int) -> mp.mpf:
    """The same constant from sum r(n)[E1(a n) + exp(-a n)/(a n)], a = pi/y (Poisson summation)."""
    a = mp.pi / y
    s = mp.mpf(0)
    for n in range(1, terms + 1):
        if shell[n]:
            s += int(shell[n]) * (mp.e1(a * n) + mp.exp(-a * n) / (a * n))
    return s - 1 + mp.euler + mp.log(a)


# ---------------------------------------------------------------- SO(16) x SO(16) heterotic string
def so16_levels(n_half: int, dim: int = 10) -> dict[F, int]:
    """Bosons minus fermions at each level n (left energy = right energy = n).

    dim = 10: the non-supersymmetric SO(16) x SO(16) string.  dim = 4: the same string on the
    six-torus at its SO(12) point, whose lattice sum is |O12|^2 + |V12|^2 + |S12|^2 + |C12|^2.
    """
    n = n_half + 4
    th3, th2, euler = [0] * (n + 1), [0] * (n + 1), [0] * (n + 1)  # series in q^(1/2)
    for k in range(-math.isqrt(n), math.isqrt(n) + 1):
        th3[k * k] += 1
    k = 0
    while k * (k + 1) <= n:  # th2 / (2 q^(1/8))
        th2[k * (k + 1)] = 1
        k += 1
    alt = [(-1) ** i * x for i, x in enumerate(th3)]
    k = 0
    while k * (3 * k - 1) <= n:
        for g in {k * (3 * k - 1), k * (3 * k + 1)}:
            if g <= n:
                euler[g] = (-1) ** k
        k += 1
    inv, m = [1], 1  # 1/prod(1 - q^i), Newton
    while m <= n:
        m = min(2 * m, n + 1)
        inv += [0] * (m - len(inv))
        e = mul(euler[:m], inv, m - 1)
        inv = mul(inv, [2 - e[0]] + [-x for x in e[1:]], m - 1)
        if m == n + 1:
            break

    def chars(p, drop):
        """O, V, S of SO(p); S has q^(p/16) removed and is then moved up by `drop` half steps."""
        a, b = power(th3, p // 2, n), power(alt, p // 2, n)
        s = [2 ** (p // 2 - 1) * x for x in power(th2, p // 2, n)]
        return (
            [(x + y) // 2 for x, y in zip(a, b, strict=False)],
            [(x - y) // 2 for x, y in zip(a, b, strict=False)],
            ([0] * drop + s)[: n + 1],
        )

    o, v, s = chars(16, 2)
    ro, rv, rs = chars(8, 1)
    left = {
        "O": [2 * x for x in mul(v, s, n)],
        "V": [x + y for x, y in zip(mul(o, o, n), mul(s, s, n), strict=False)],
        "S": [2 * x for x in mul(o, s, n)],
        "C": [x + y for x, y in zip(mul(v, v, n), mul(s, s, n), strict=False)],
    }
    right = {"O": ro, "V": rv, "S": rs, "C": rs}
    d24, d12 = power(inv, 24, n), power(inv, 12, n)
    left = {k: mul(x, d24, n) for k, x in left.items()}  # starts at q^(-1)
    right = {k: mul(x, d12, n) for k, x in right.items()}  # starts at q^(-1/2)
    if dim == 10:
        classes = [(F(0), 1, None)]
    else:
        to, tv, ts = chars(12, 0)
        classes = [(F(0), 1, to), (F(0), 1, tv), (F(3, 4), 2, ts)]  # S12 and C12 are equal
    out: dict[F, int] = {}
    for shift, copies, ser in classes:
        for key, sign in (("O", 1), ("V", 1), ("S", -1), ("C", -1)):
            a = left[key] if ser is None else mul(left[key], ser, n)
            b = right[key] if ser is None else mul(right[key], ser, n)
            for j in range(-1, n_half + 1):
                c = sign * copies * a[j + 2] * b[j + 1]
                if c:
                    lev = F(j, 2) + shift
                    out[lev] = out.get(lev, 0) + c
    return dict(sorted(out.items()))


def so16_z(tau: complex, dim: int = 10) -> complex:
    """Partition function including tau2^(1 - D/2), from theta constants (double precision)."""
    k = np.arange(-9, 10)
    q = np.exp(1j * np.pi * tau)
    t3, t4 = np.sum(q ** (k * k)), np.sum((-1.0) ** k * q ** (k * k))
    t2 = np.sum(np.exp(1j * np.pi * tau * (k + 0.5) ** 2))
    eta = np.exp(1j * np.pi * tau / 12) * np.prod(1 - np.exp(2j * np.pi * tau * np.arange(1, 40)))

    def ch(p):
        h = p // 2
        return (t3**h + t4**h) / 2, (t3**h - t4**h) / 2, t2**h / 2

    o, v, s = ch(16)
    ro, rv, rs = np.conj(ch(8))
    num = ro * 2 * v * s + rv * (o * o + s * s) - rs * (2 * o * s + v * v + s * s)
    if dim == 4:
        a, b, c = ch(12)
        num = num * (abs(a) ** 2 + abs(b) ** 2 + 2 * abs(c) ** 2)
    return num / (eta**24 * np.conj(eta) ** 12) / tau.imag ** (dim // 2 - 1)


def so16_integral(levels: dict[F, int], dim: int = 10, order: int = 48, cut: float = 2.0) -> float:
    """I = int_F d^2tau/tau2^2 Z: quadrature below tau2 = cut, equal levels only above it."""
    x, w = np.polynomial.legendre.leggauss(order)
    tot = 0.0
    for xi, wi in zip(x, w, strict=False):
        t1 = 0.25 * (xi + 1)  # 0..1/2, doubled
        lo = math.sqrt(1 - t1 * t1)
        t2 = 0.5 * (cut - lo) * x + 0.5 * (cut + lo)
        tot += (
            0.5
            * wi
            * 0.5
            * (cut - lo)
            * sum(
                vi * so16_z(complex(t1, y), dim).real / y**2 for vi, y in zip(w, t2, strict=False)
            )
        )
    tail = sum(
        c
        * mp.quad(
            lambda y, n=n: mp.exp(-4 * mp.pi * float(n) * y) * y ** (-1 - dim // 2),
            [cut, 2 * cut, mp.inf],
        )
        for n, c in levels.items()
        if n <= 6
    )
    return tot + float(tail)


def smooth_sum(levels: dict[F, int], t2: float) -> mp.mpf:
    """S(tau2) = sum over levels of (bosons - fermions) exp(-4 pi n tau2), all digits kept."""
    with mp.workdps(40 + int(4.8 / t2)):
        top, t = 5 / t2**2 + 30, mp.mpf(t2)
        q = mp.exp(-mp.pi * t)  # levels are multiples of 1/4
        pw, last, s = mp.mpf(1), 0, mp.mpf(0)
        for n, c in levels.items():
            if n > top:
                break
            e = int(4 * n)
            pw *= q ** (e - last)
            last = e
            s += c * pw
        return +s


def graviton_term(t2: float, dim: int, copies: int) -> mp.mpf:
    """Part of (pi/3) tau2^(1 - D/2) S(tau2) due to `copies` states with energies (-1, 0).

    Sum over the images of copies * tau2^(1-D/2) exp(-2 pi i tau) with the power continued
    analytically (heuristic derivation, checked numerically in main and in the test).
    """
    a = dim // 2 - 1
    out = mp.mpf(0)
    for k in range(a + 1, 2 * a + 2):
        r = 2 * a + 1 - k
        out += (
            (2 * mp.pi) ** k
            / mp.factorial(k)
            / mp.zeta(2 * k - 2 * a)
            * 2
            * mp.pi
            * (2 * mp.mpf(t2)) ** r
            * (-1) ** (r + a)
            * mp.factorial(a)
            / mp.factorial(r)
            / mp.gamma(k - a)
        )
    return copies * mp.pi / 3 * out * mp.mpf(t2) ** (-a)


def level_report(dim: int, copies: int, n_half: int, times) -> None:
    lev = so16_levels(n_half, dim)
    ref = so16_integral(lev, dim)
    print(
        f"D = {dim}: first levels",
        [(str(n), c) for n, c in list(lev.items())[:4]],
        "| integral over F:",
        ref,
    )
    rows = []
    for t in times:
        s = smooth_sum(lev, t)
        v = mp.pi / 3 * s * mp.mpf(t) ** (1 - dim // 2)
        rest = v - graviton_term(t, dim, copies)
        rows.append((t, float(rest)))
        print(
            f"  tau2 {t:.4f}  S {mp.nstr(s, 10)}  naive {mp.nstr(v, 10)}"
            f"  minus graviton term {mp.nstr(rest, 8)}"
        )
    t, v = np.array([r for r in rows if r[0] <= 0.15]).T
    for zeros in range(1, 6):
        cols = [np.ones_like(t)]
        for j in range(1, zeros + 1):
            g = float(mp.im(mp.zetazero(j)))
            cols += [t**0.75 * np.cos(g / 2 * np.log(t)), t**0.75 * np.sin(g / 2 * np.log(t))]
        m = np.array(cols).T
        co, *_ = np.linalg.lstsq(m, v, rcond=None)
        print(
            f"  fit constant + waves of {zeros} zeta zeros: constant {co[0]:.2f},"
            f" rms left {np.std(v - m @ co):.3g}"
        )


def main() -> None:
    mp.mp.dps = 30
    n = 400
    sq, hx = shells(n, 0), shells(n, 1)
    assert all(sq[k] == r_square(k) and hx[k] == r_hex(k) for k in range(1, n + 1))
    print("Jacobi mod 4 and mod 3 checked to", n, "| r_sq(65) =", sq[65], "| r_hex(91) =", hx[91])
    print("square grid, t = 65:", sq[:66].sum(), "points, area", 65 * math.pi)
    print("hex grid, N = 91:", hx[:92].sum(), "points, area", 2 * math.pi / math.sqrt(3) * 91)

    lat = lattice_series(200)
    e6 = divisor_sum(200, lambda d, e: 81 * CHI3[e % 3] * d * d - 9 * CHI3[d % 3] * d * d)
    e8 = divisor_sum(200, lambda d, e: 240 * d**3)
    assert lat["E6"][1:] == list(e6[1:]) and lat["E8"][1:] == list(e8[1:])
    print("E6:", lat["E6"][:6], " E8:", lat["E8"][:6], " divisor formulas checked to 200")

    big = 1_000_000
    sq, hx = shells(big, 0), shells(big, 1)
    k = np.arange(big + 1)
    for name, sh, dens in (("square", sq, math.pi), ("hex", hx, 2 * math.pi / math.sqrt(3))):
        cum = np.cumsum(sh)
        err = np.maximum(np.abs(cum - dens * k), np.abs(cum - dens * (k + 1)))
        print(
            name,
            "max |error| for N in dyadic blocks / N^(1/4):",
            [
                round(float(err[b // 2 : b].max() / b**0.25), 2)
                for b in (10**3, 10**4, 10**5, 10**6)
            ],
            "mean square / N^(1/2):",
            round(float(np.mean((cum - dens * (k + 0.5))[1:] ** 2) / (2 / 3 * big**0.5)), 3),
        )
    t = 1000.5
    print(
        "waves t = 1000.5: square",
        hardy_waves(t, sq[:200001], 1.0),
        sq[:1001].sum() - math.pi * t,
        "| hex",
        hardy_waves(t, hx[:200001], 4 / 3),
        hx[:1001].sum() - 2 * math.pi / math.sqrt(3) * t,
    )
    for name, d, vol in (
        ("E6", 6, 8 * math.pi**3 / 6 / math.sqrt(3)),
        ("E8", 8, 16 * math.pi**4 / 24),
    ):
        ser = divisor_sum(
            4000,
            (lambda a, e: 81 * CHI3[e % 3] * a * a - 9 * CHI3[a % 3] * a * a)
            if d == 6
            else (lambda a, e: 240 * a**3),
        )
        ser[0] = 1
        cum = np.cumsum(ser).astype(float)
        m = np.arange(4001, dtype=float)
        err = np.maximum(np.abs(cum - vol * m ** (d / 2)), np.abs(cum - vol * (m + 1) ** (d / 2)))
        print(
            name,
            "max|error| / N^(d/2-1):",
            [round(float(err[b // 2 : b].max() / b ** (d / 2 - 1)), 2) for b in (100, 1000, 4000)],
        )

    for x in (F(1, 2), F(1, 3), F(1, 4), F(1, 6)):
        print("turn", x, "energy", turn_energy(x), "waves", turn_energy_waves(float(x), 100000))

    rho, i = mp.mpc(-0.5, mp.sqrt(3) / 2), mp.mpc(0, 1)
    closed = -mp.log(9 * mp.gamma(mp.mpf(1) / 3) ** 12 / (4 * (2 * mp.pi) ** 8))
    closed4 = -mp.log(mp.gamma(mp.mpf(1) / 4) ** 8 / (256 * mp.pi**6))
    print(
        "X hex:",
        2 * torus_l(rho),
        "closed",
        closed,
        "| X square:",
        2 * torus_l(i),
        "closed",
        closed4,
    )
    for name, sh, y in (("hex", hx, mp.sqrt(3) / 2), ("square", sq, mp.mpf(1))):
        print(
            name,
            "X from grid: raw 10^6 shells",
            2 * l_from_constant(direct_constant(sh, float(y)), y),
            "| Poisson 4, 9, 16 shells",
            [mp.nstr(2 * l_from_constant(ewald_constant(sh, y, c), y), 16) for c in (4, 9, 16)],
        )

    level_report(10, 8, 7000, np.exp(np.linspace(math.log(0.3), math.log(0.038), 60)))
    level_report(4, 8, 7000, np.exp(np.linspace(math.log(0.3), math.log(0.038), 60)))


if __name__ == "__main__":
    main()
