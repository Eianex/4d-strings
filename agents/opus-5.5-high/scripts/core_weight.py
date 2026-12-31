"""core-weight: second reading of core-nobind (R14980-99).  Own code, nothing imported from it.

Units: string length = 1, hbar = c = 1; d = D - 1 space dimensions.
1. eps for three quarks.  2. Weakness in heterotic units.  3. Lattice thresholds against g^2 = 4 pi.
4. Control: a tiny linear force obeys the floor and confines.  5. The smooth cut of section 4B.
"""

import numpy as np
from scipy.special import gamma, gammaln

OK = []


def check(name, ok):
    OK.append(bool(ok))
    print(f"  [{'ok' if ok else 'FAILS'}] {name}")


def eps1(dim):
    """eps / g^2 for three quarks in a singlet: (4/3) G_d / (2 c_d)."""
    d = dim - 1
    c = 2 * np.exp(2 * (gammaln((d + 1) / 4) - gammaln((d - 1) / 4)))
    return 4 / 3 * gamma(d / 2 - 1) / (4 * np.pi ** (d / 2)) / (2 * c)


def phi(r):
    return np.where(r < 1, 1 - r * r, 0.0)


def cut_error(d):
    """max of phi |p| phi on the unit ball, over 4 A d vol; phi = 1 - r^2."""
    vol = np.pi ** (d / 2) / gamma(d / 2 + 1)
    sphere = 2 * np.pi ** ((d - 1) / 2) / gamma((d - 1) / 2)
    g, w = np.polynomial.legendre.leggauss(160)
    th, wt = np.pi * (g + 1) / 2, np.pi * w / 2
    # u = distance to the second point, up to 2; beyond it phi = 0 exactly
    u, wu = g + 1, w
    best = 0.0
    for x in np.linspace(0, 0.995, 80):
        a = np.sqrt(x * x + u[:, None] ** 2 + 2 * x * u[:, None] * np.cos(th))
        ang = ((phi(x) - phi(a)) * np.sin(th) ** (d - 2)) @ wt
        # the angle average removes the first order, so the integrand is regular at u = 0
        val = sphere * (ang / u**2) @ wu + d * vol * phi(x) / 2
        best = max(best, 2 * phi(x) * val)
    return best / (4 * d * vol)


def main():
    print("1. eps for three quarks, g^2 in string units")
    for dim in (5, 6, 8):
        e = 4 * np.pi * eps1(dim)
        print(f"  D={dim}: eps = {eps1(dim):.3e} g^2; at 4 pi {e:.3f}, missing weight at most "
              f"{1 - np.sqrt(1 - e * e):.1e}")
    check("0.194, 0.068, 0.020 as in core-nobind",
          np.allclose([4 * np.pi * eps1(x) for x in (5, 6, 8)], [.194, .068, .020], atol=6e-4))

    print("2. Heterotic, tree level: g^2 = 2 (2 pi)^(D-3) g_s^2 / V, units sqrt(alpha')")
    print("   smallest cut (in sqrt(alpha')) with eps < 1:  g_s^2/V = 1    1/25")
    for dim in (5, 6, 8, 10):
        g2 = 2 * (2 * np.pi) ** (dim - 3)
        s = [(g2 * a * eps1(dim)) ** (1 / (dim - 4)) for a in (1, 1 / 25)]
        print(f"  D={dim}: g^2 = {g2:.3g} g_s^2/V      {s[0]:.2f}    {s[1]:.2f}")
        check(f"D={dim}: with length 2 pi sqrt(alpha') it is 4 pi g_s^2/V",
              abs(g2 / (2 * np.pi) ** (dim - 4) - 4 * np.pi) < 1e-9)

    print("3. Lattice threshold g_c^2 (spacing = 1); above it colour confines")
    data = {("SU(3)", 5): (6 / 4.50, 6 / 4.20), ("SU(2)", 5): (4 / 1.657, 4 / 1.627),
            ("SU(2)", 6): (4 / 1.45, 4 / 1.29), ("SU(2)", 7): (4 / 1.27, 4 / 1.07),
            ("SU(2)", 8): (4 / 1.04, 4 / 0.86)}
    for (grp, dim), (lo, hi) in data.items():
        print(f"  {grp} D={dim}: {lo:.2f} to {hi:.2f};  SU(3) model bound eps = 1 at "
              f"{1 / eps1(dim):.0f}")
        check(f"{grp} D={dim}: 4 pi is on the confining side, eps < 1 there too",
              hi < 4 * np.pi < 1 / eps1(dim))

    print("4. Two massless pieces with sigma r and no other force (kappa = 0)")
    # 2|p| + sigma r <= p^2/m + m + sigma r <= p^2/m + m + sigma (L/2 + r^2/2L): upper bound on M
    for dim in (5, 8):
        d, vals = dim - 1, []
        for sigma in (1e-2, 1e-4, 1e-6):
            ms = np.sqrt(sigma) * np.linspace(1.0, 5, 81)
            ls = np.linspace(0.5, 6, 111) / np.sqrt(sigma)
            m, lng = np.meshgrid(ms, ls)
            top = (m + sigma * lng / 2 + d * np.sqrt(sigma / (2 * lng * m))).min()
            vals.append(top / np.sqrt(sigma))
            print(f"  D={dim} sigma={sigma:.0e}: weight below {top:.1e} strings")
        check(f"D={dim}: weight / sqrt(sigma) constant ({vals[0]:.3f})", np.ptp(vals) < 1e-9)
        check(f"D={dim}: it is 2 sqrt(d sigma)", abs(vals[0] - 2 * np.sqrt(d)) < 1e-3)

    print("5. Smooth cut: phi |p| phi / (4 A d vol) on the unit ball, must be <= 1")
    # |p| on the ball >= c phi^2 / r - phi|p|phi >= (c/2)/r - e on r < 1/2
    for dim in range(5, 11):
        v = cut_error(dim - 1)
        check(f"D={dim}: {v:.4f}", v <= 1 + 1e-6)
    check("phi^2 >= 1/2 for r <= 1/2", phi(0.5) ** 2 >= 0.5 - 1e-12)

    print("6. Proton against its quarks, PDG 2024, masses at 2 GeV")
    tot = 2 * 2.16 + 4.70
    print(f"  sum {tot:.2f} MeV, {tot / 938.272:.2%} of the proton, ratio {938.272 / tot:.0f}")
    print(f"{sum(OK)} of {len(OK)} checks")
    if not all(OK):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
