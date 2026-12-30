"""core-nobind: constants and checks, a weak force makes no body of light quarks (R14920-39).

Units: string length = 1, hbar = c = 1; d = D - 1 space dimensions.
Pair energy >= -kappa * min(1, r^(2-d)).  The program checks constants and examples;
the proofs are by hand in reports/core-nobind.md.
"""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betainc, gamma, jn_zeros, jv, kv

CHECKS = []


def check(name, ok):
    CHECKS.append(bool(ok))
    print(f"  [{'ok' if ok else 'FAILS'}] {name}")


def ball(d):
    """Volume of the unit ball."""
    return np.pi ** (d / 2) / gamma(d / 2 + 1)


def kato(d):
    """Sharp constant in |p| >= c / |x| (Kato, Herbst)."""
    return 2 * (gamma((d + 1) / 4) / gamma((d - 1) / 4)) ** 2


def overlap(u, d):
    """Common volume of two unit balls at distance u, over the volume of one."""
    return betainc((d + 1) / 2, 0.5, 1 - u * u / 4) if u < 2 else 0.0


def ball_wave(s, d):
    """Mean of a plane wave over a ball of radius s wavelengths / 2 pi."""
    return gamma(d / 2 + 1) * (2 / s) ** (d / 2) * jv(d / 2, s)


def constants(d):
    """A (kernel of |p|), k (ball form of |p|), w0 (value at r = 0 of the force shape)."""
    a = gamma((d + 1) / 2) / (2 * np.pi ** ((d + 1) / 2))
    j = ball(d) * quad(lambda s: s ** (-d - 2) * overlap(1 / s, d), 0.5, np.inf)[0]
    k = 2 * a * ball(d) / j
    b = 1 / quad(lambda s: s ** (1 - d) * overlap(1 / s, d), 0.5, np.inf)[0]
    return a, k, b * 2 ** (d - 2) / (d - 2)


def neighbour(d, q):
    """c in sum |p_i| >= c sum 1/delta_i, fermions with q states each (section 3)."""
    a, k, _ = constants(d)
    a1 = k * ball(d) / (2 * (d + 1))
    e = 4 * a * d * ball(d)
    h = kato(d) / (4 * q)
    return h / (1 + (5 * h + 2 * e) / a1)


def kappa_any(d, q):
    """Any number of quarks: epsilon = kappa / kappa_any."""
    return 2 * neighbour(d, q) / constants(d)[2]


def critical(d, m, box=30.0, n=420, kappa=None):
    """Smallest kappa that binds two equal pieces, s wave, V = -kappa min(1, r^(2-d)).

    With kappa given, the lowest total energy instead.
    """
    nu = d / 2 - 1
    if d % 2:
        grid = np.arange(nu, (n + nu) * np.pi, 0.5)
        z = [brentq(lambda x: jv(nu, x), lo, lo + 0.5) for lo in grid
             if jv(nu, lo) * jv(nu, lo + 0.5) < 0][:n]
        z = np.array(z)
    else:
        z = jn_zeros(int(nu), n)
    p = z / box
    x, wt = np.polynomial.legendre.leggauss(1500)
    r = np.concatenate([(x + 1) / 2, 1 + (box - 1) * (x + 1) / 2])
    wt = np.concatenate([wt / 2, wt * (box - 1) / 2])
    f = np.sqrt(2 * r) * jv(nu, np.outer(p, r)) / (box * np.abs(jv(nu + 1, z)))[:, None]
    w = (f * (wt * np.minimum(1, r ** (2.0 - d)))) @ f.T
    if kappa is not None:
        return np.linalg.eigvalsh(np.diag(2 * np.sqrt(p * p + m * m)) - kappa * w)[0]
    t = 2 * (np.sqrt(p * p + m * m) - m)
    return 1 / np.linalg.eigvalsh(w / np.sqrt(np.outer(t, t)))[-1]


def colour_swaps(n):
    """T_i.T_j = (swap - 1/3)/2 for n quarks of SU(3)."""
    idx = np.arange(3**n).reshape((3,) * n)
    out = {}
    for i in range(n):
        for j in range(i):
            mat = np.zeros((3**n, 3**n))
            mat[np.arange(3**n), np.swapaxes(idx, i, j).ravel()] = 1
            out[i, j] = (mat - np.eye(3**n) / 3) / 2
    return out


def colour_margin(d, swaps, rng):
    """Bound over lowest colour energy at random positions; w is a sum of balls."""
    n = 1 + max(i for i, _ in swaps)
    x = rng.normal(size=(n, d)) * 10 ** rng.uniform(-1, 1) / np.sqrt(d)
    dist = np.linalg.norm(x[:, None] - x[None], axis=2)
    w0 = constants(d)[2]
    b = w0 * (d - 2) / 2 ** (d - 2)
    energy = 0
    for (i, j), mat in swaps.items():
        r = dist[i, j]
        shape = r ** (2 - d) if r >= 1 else b * quad(
            lambda t, r=r: t ** (1 - d) * overlap(r / t, d), 0.5, np.inf)[0]
        energy = energy + shape * mat
    near = (dist + np.diag([np.inf] * n)).min(axis=1)
    bound = 4 / 3 * w0 / 2 * np.sum(np.maximum(1, near) ** (2 - d))
    return bound / -np.linalg.eigvalsh(energy)[0]


def halo(d, x):
    """Two slow clusters, square well of radius 1, energy just below zero: <r^2>, P(r > 3)."""
    # outside: K_nu(x r) r^(-nu), nu = d/2 - 1; inside J matched at r = 1
    nu = d / 2 - 1
    out = lambda r: r * kv(nu, x * r) ** 2  # noqa: E731
    top = 60 / x
    pts = np.geomspace(1, top, 40)

    def tail(g, lo):
        e = [lo, *[p for p in pts if p > lo]]
        return sum(quad(g, i, j)[0] for i, j in zip(e[:-1], e[1:], strict=True))

    ld = -x * kv(nu + 1, x) / kv(nu, x)
    first = jn_zero(nu)
    y = brentq(lambda s: -s * jv(nu + 1, s) / jv(nu, s) - ld, 1e-6, first - 1e-9)
    amp = (kv(nu, x) / jv(nu, y)) ** 2
    ins = [amp * quad(lambda r, g=g: r ** (1 + g) * jv(nu, y * r) ** 2, 0, 1)[0] for g in (0, 2)]
    n0, n2 = tail(out, 1), tail(lambda r: r * r * out(r), 1)
    return (ins[1] + n2) / (ins[0] + n0), tail(out, 3) / (ins[0] + n0), n2 / n0


def jn_zero(nu):
    s = np.arange(nu + 0.1, nu + 8, 0.05)
    v = jv(nu, s)
    i = np.where(v[:-1] * v[1:] < 0)[0][0]
    return brentq(lambda t: jv(nu, t), s[i], s[i + 1])


def main():
    print("1. Few quarks. |p| >= c/r, and the critical strength by computer (two massless pieces)")
    print("   D   c_d    2 c_d  theorem kappa<1   computed critical kappa")
    for dd in (5, 6, 7, 8, 10):
        d = dd - 1
        kc = critical(d, 0.0)
        print(f"  {dd:2d}  {kato(d):.3f}  {2 * kato(d):.3f}      1             {kc:.2f}")
        check(f"D={dd}: critical {kc:.2f} > 2 c_d > 1", kc > 2 * kato(d) > 1)
    check("c_3 = 2/pi", abs(kato(3) - 2 / np.pi) < 1e-14)
    check("c_d >= (d-2)/2 for d = 3..12", all(kato(d) >= (d - 2) / 2 for d in range(3, 13)))

    print("2. Massive: binding needs kappa^2 (1 + (2m/(D-3))^2) > 1")
    for dd in (5, 6, 8):
        for m in (1.0, 5.0, 20.0):
            d = dd - 1
            low = 1 / np.sqrt(1 + (2 * m / (d - 2)) ** 2)
            kc = critical(d, m)
            check(f"D={dd} m={m:4.0f}: theorem {low:.4f} < computed {kc:.4f}", low < kc)

    print("3. Any number of fermions, q states each: kappa_any (sufficient, far from sharp)")
    print("   D    q=1       q=72      q=288     needed if neighbours are 10^18 apart (q=72)")
    for dd in range(4, 11):
        d = dd - 1
        a, k, w0 = constants(d)
        val = sum(quad(lambda s, d=d: (1 - ball_wave(s, d) ** 2) / s**2, i, i + 5, limit=200)[0]
                  for i in np.arange(1e-4, 200, 5))
        val = k * ball(d) * (val + 1 / 200)
        ks = [kappa_any(d, q) for q in (1, 72, 288)]
        far = ks[1] * 1e18 ** (dd - 4)
        print(f"  {dd:2d}  " + "  ".join(f"{x:.1e}" for x in ks) + f"   {far:.0e}")
        check(f"D={dd}: ball form gives |p| (found {val:.4f})", abs(val - 1) < 2e-3)

    print("4. Colour: sum T_i.T_j w >= -(C/2) w(0) sum max(1, delta)^(2-d), 5 quarks")
    rng = np.random.default_rng(14920)
    swaps = colour_swaps(5)
    for dd in (4, 5, 8):
        worst = min(colour_margin(dd - 1, swaps, rng) for _ in range(150))
        check(f"D={dd}: bound/(largest attraction) >= {worst:.3f}, 150 positions", worst > 1)
    print("   Weight of a bound pair against sqrt(1 - eps^2) times its pieces")
    for dd, m, kap in ((5, 5.0, 0.5), (5, 20.0, 0.2), (6, 20.0, 0.5), (8, 20.0, 1.5)):
        eps = kap / (2 * kato(dd - 1))
        weight = critical(dd - 1, m, kappa=kap) / (2 * m)
        low = np.sqrt(1 - eps**2)
        check(f"D={dd} m={m:.0f} kappa={kap}: {low:.4f} < {weight:.4f} < 1", low < weight < 1)

    print("5. Halo of two slow clusters tuned to zero energy (square well, radius 1)")
    print("   D   x = 0.1, 0.01, 0.001: rms            P(r>3) at 0.001   bound 3^-(D-5)")
    for dd in (4, 5, 6, 7, 8, 9, 10):
        d = dd - 1
        h = [halo(d, x) for x in (0.1, 0.01, 0.001)]
        bound = 3.0 ** -(dd - 5) if dd > 5 else 1.0
        print(f"  {dd:2d}   " + "  ".join(f"{np.sqrt(v[0]):9.3f}" for v in h)
              + f"        {h[2][1]:.4f}          {bound:.4f}")
        check(f"D={dd}: P(r>3) below bound", h[2][1] <= bound)
        if dd >= 8:
            lim = (dd - 5) / (dd - 7)
            check(f"D={dd}: rms < sqrt({lim:.3f}), outer part tends to it",
                  h[2][0] < lim and abs(h[2][2] / lim - 1) < 0.02)

    print("6. Three quarks: eps = (4/3) g^2 G_d / (2 c_d), G_d = Gamma(d/2-1)/(4 pi^(d/2))")
    for dd in (4, 5, 6, 7, 8, 9, 10):
        d = dd - 1
        eps = 4 / 3 * gamma(d / 2 - 1) / (4 * np.pi ** (d / 2)) / (2 * kato(d))
        print(f"  {dd:2d}  eps = {eps:.2e} g^2; massless quarks need g^2 > {1 / eps:.0f}")
        if dd > 4:
            kap = 4 * np.pi * 4 / 3 * gamma(d / 2 - 1) / (4 * np.pi ** (d / 2))
            gap = [(kap / kappa_any(d, q)) ** (1 / (dd - 4)) for q in (72, 288)]
            print(f"      with g^2 = 4 pi: eps = {eps * 4 * np.pi:.3f}; any number is covered"
                  f" once neighbours are {gap[0]:.0f} (q=72) or {gap[1]:.0f} (q=288) strings apart")
            check(f"D={dd}: that distance is far below 10^18 strings", gap[1] < 1e6)
    print(f"{sum(CHECKS)} of {len(CHECKS)} checks")
    if not all(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
