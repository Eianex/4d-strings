"""core-lumps: does a lump of ANY number of light charged pieces bind in D >= 5?

Units hbar = c = l = 1 (l = string length), d = D-1 space dimensions, n = D-3 = d-2.
Pair energy +-(a/n) v(r); every charge is spread on a sphere of diameter 1, so v = 1/r^n for
r >= 1 and v is bounded below that. The spread charge has positive field energy.

Theorem checked here (constants only; the proof is in reports/core-lumps.md):
  negative pieces: fermions with q states, |charge| <= 1, mass m;
  positive pieces: any number, any mass (even fixed), any statistics, charge <= Z.
  H >= 0 for every number of pieces if a <= a_max(D, q, Z, m).
Steps: (E) electrostatic inequality of Lieb-Yau type in d dimensions with spread charges;
(K) relativistic kinetic energy >= slow one of mass M below a momentum P; (H) Hardy inside the
ball of each nucleus; (LT) Lieb-Thirring with the constant 1.456 x semiclassical.
"""

import math

import numpy as np

CHECKS = []


def check(name, ok):
    CHECKS.append(bool(ok))
    print(f"[{'ok' if ok else 'FAIL'}] {name}")


def sphere(d):
    """Area of the unit sphere in d space dimensions."""
    return 2 * math.pi ** (d / 2) / math.gamma(d / 2)


def lt(d):
    """Lieb-Thirring constant used: 1.456 x classical."""
    return 1.456 * 2 / (d + 2) * sphere(d) / d / (2 * math.pi) ** d


def kappa(d):
    """Repulsion left between nuclei: kappa Z^2 / D_j^(d-2), D_j = half nearest distance."""
    b = math.gamma((d - 1) / 2) ** 2 / math.gamma(d - 1)
    return sphere(d - 1) * b / (4 * sphere(d))


def excess(a, D, q, Z, m, M, t):
    """Left side / right side of the sufficient condition; <= 1 means H >= 0."""
    d, n = D - 1, D - 3
    g = a / n * (Z + 0.5) * 2**n
    high = 2 * (M - m)
    if high <= g:
        return math.inf
    k = 2 * M * g / (1 - g / high)
    th = k / (t * (2 - t))
    if th >= 1:
        return math.inf
    e = 1 + d / 2
    box = (d / (2 - t)) ** e / d + 1 / (n * e - d)
    left = q / (2 * M) * lt(d) * sphere(d) * k**e * box * (1 - th) ** (-d / 2)
    return left / (a / n * kappa(d) * Z * Z)


def a_max(D, q, Z=1.0, m=0.0):
    best = 0.0
    for t in np.linspace(0.05, 1, 39):
        for M in m + np.geomspace(1e-3, 20, 160):
            if excess(best * 1.0001 + 1e-12, D, q, Z, m, M, t) > 1:
                continue
            lo, hi = best, 4.0
            for _ in range(40):
                mid = (lo + hi) / 2
                if excess(mid, D, q, Z, m, M, t) <= 1:
                    lo = mid
                else:
                    hi = mid
            best = lo
    return best


# ---------- independent numerical attacks on the steps ----------
def shell_pot(r, d):
    """Potential of a unit charge on a sphere of radius 1/2."""
    return np.maximum(r, 0.5) ** (2.0 - d)


def averages(d, nodes=400):
    """Nodes cos(theta) and weights of the average over a sphere in d dimensions."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    th = (x + 1) * math.pi / 2
    w = w * np.sin(th) ** (d - 2)
    return np.cos(th), w / w.sum()


def pair(r, d, c, w):
    """Interaction of two spread charges."""
    r = np.asarray(r)[..., None]
    return (shell_pot(np.sqrt(r * r + 0.25 + r * c), d) * w).sum(-1)


def attack_electrostatic(d, trials, rng):
    """Smallest value of V - lower bound over random and clustered configurations."""
    c, w = averages(d)
    grid = np.linspace(0, 60, 24001)
    tab = pair(grid, d, c, w)

    def v(r):
        return np.interp(r, grid, tab)

    worst = math.inf
    for _ in range(trials):
        N, K, Z = rng.integers(1, 9), rng.integers(1, 7), rng.choice([0.5, 1, 2, 5])
        size = 10 ** rng.uniform(-1, 0.9)
        R = rng.normal(size=(K, d)) * size
        near = rng.random(N) < 0.7
        x = np.where(near[:, None], R[rng.integers(0, K, N)], 0)
        x = x + rng.normal(size=(N, d)) * np.where(near, 0.3, size)[:, None]
        en = np.linalg.norm(x[:, None] - R[None], axis=-1)
        ee = np.linalg.norm(x[:, None] - x[None], axis=-1)[np.triu_indices(N, 1)]
        rr = np.linalg.norm(R[:, None] - R[None], axis=-1)
        tot = v(ee).sum() - Z * v(en).sum() + Z * Z * v(rr[np.triu_indices(K, 1)]).sum()
        low = -(Z + 0.5) * 2 ** (d - 2) * np.minimum(1, en.min(1) ** (2.0 - d)).sum()
        if K > 1:
            half = (rr + np.eye(K) * 1e9).min(1) / 2
            low += kappa(d) * Z * Z * (np.maximum(half, 0.5) ** (2.0 - d)).sum()
        worst = min(worst, tot - low)
    return worst


def attack_hardy(d, R, t):
    """Lowest eigenvalue (radial, Neumann) of -Lap - t(2-t) chi + 2t avg(chi) in a ball."""
    n, N = d - 2, 1200
    r = np.linspace(0, R, N + 1)
    mid = (r[1:] + r[:-1]) / 2
    h = R / N
    mass = mid ** (d - 1) * h
    st = r[1:-1] ** (d - 1) / h
    chi = np.minimum(1, mid ** (-float(n)))
    avg = d / R**d * (1 / d + (R * R - 1) / 2)
    diag = np.zeros(N)
    diag[:-1] += st
    diag[1:] += st
    diag = diag / mass - t * (2 - t) * chi + 2 * t * avg
    off = -st / np.sqrt(mass[1:] * mass[:-1])
    return np.linalg.eigvalsh(np.diag(diag) + np.diag(off, 1) + np.diag(off, -1))[0]


def main():
    rng = np.random.default_rng(1)
    check("d = 3 gives back the known 1/8 of Lieb-Yau", abs(kappa(3) - 1 / 8) < 1e-12)
    check("d = 4: kappa = 1/16", abs(kappa(4) - 1 / 16) < 1e-12)
    grav, pres = 2 / 3, 8 / 3
    # uniform 4-ball: (2/3)(a m^2/2) N^2/R^2 against (8/3) N (N/q)^(1/2)/(m R^2)
    check("d = 4: collapse number 64/(q a^2 m^6)", abs((2 * pres / grav) ** 2 - 64) < 1e-9)
    check("d = 4: classical constant 1/(96 pi^2)", abs(lt(4) / 1.456 * 96 * math.pi**2 - 1) < 1e-12)
    for d in (4, 5, 6):
        w = attack_electrostatic(d, 4000, rng)
        check(f"electrostatic inequality, d = {d}, 4000 random lumps, least margin {w:.3f}", w > 0)
    for d, R, t in ((4, 1, 1), (4, 6, 1), (4, 30, 0.5), (5, 8, 1), (9, 5, 0.7)):
        e = attack_hardy(d, R, t)
        check(f"Hardy in a ball, d = {d}, R = {R}, t = {t}: least eigenvalue {e:.4f}", e > 0)

    print("\nD, spin states q of one charged fermion, a_max for light pieces (m -> 0), Z = 1")
    spin = {5: 2, 6: 4, 7: 4, 8: 8, 9: 8, 10: 16}
    am = {}
    for D, q in spin.items():
        am[D] = a_max(D, q)
        print(f"  {D:2d}  q = {q:2d}  a_max = {am[D]:.4f}   (1/a_max = {1 / am[D]:.1f})")
    check("a = 1/25 is covered in D = 5 and 6", min(am[5], am[6]) > 1 / 25)
    print("Same bound if the charge is spread on a sphere of diameter s l, a still taken at l")
    for D in spin:
        need = max(1.0, (1 / 25 / am[D]) ** (1 / (D - 4)))
        two = am[D] * 2 ** (D - 4)
        print(f"  {D:2d}  s = 2: a_max = {two:.3f}   s needed for a = 1/25: {need:.2f}")
    print("D = 5, q = 2, other cases")
    for Z, m in ((2, 0), (3, 0), (6, 0), (1, 0.1), (1, 1)):
        print(f"  Z = {Z}, m = {m}: a_max = {a_max(5, 2, Z, m):.4f}")
    for q in (4, 8, 16):
        print(f"  q = {q}: a_max = {a_max(5, q):.4f}")

    print("\nGravity in D = 5, slow fermions, uniform ball, attraction a m^2 (imposed)")
    a, m, q = 1 / 25, 1e-18, 2
    N = 64 / (q * a * a * m**6)
    print(f"  collapse above N = {N:.1e}, mass {N * m * 1e18 / 1.1e57:.1e} suns")
    light = 2 * (1 - a / am[5]) / (a * m * m)
    print(f"  proved unbound with charges and Newton up to N = {light:.1e}")
    print(f"  size where pieces become fast {2.83 * (N / q) ** 0.25 / m:.1e},"
          f" horizon {math.sqrt(a * N * m):.1e} string lengths")
    rng_l = math.sqrt(32 / (a * m**3))
    print(f"  star held by a screened repulsion: range above about {rng_l:.1e} string lengths"
          f" = {2e-34 * rng_l:.1e} m (l = 2e-34 m)")
    print(f"  bosons of both signs, pair model: collapse from N ~ a^-5 = {a**-5:.0e}")
    print(f"  boson lump of a light scalar (Q-ball): at least ~1/(a m) = {1 / (a * m):.0e} strings")
    print(f"\n{sum(CHECKS)} of {len(CHECKS)} checks passed")


if __name__ == "__main__":
    main()
