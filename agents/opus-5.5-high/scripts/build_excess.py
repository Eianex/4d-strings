# ruff: noqa: B023, E501, E731
"""build-excess: the matter excess after the dilaton of the brake decays (R17790-R17819).

Units: GeV, reduced Planck mass MP. m = gravitino mass, dilaton r m, loose size 1.9 m.
Widths are written as Gamma = C M^3 / MP^2. Run: python build_excess.py
"""
import numpy as np
from scipy.integrate import solve_ivp

MP, MS, YOBS, PI = 2.435e18, 5.0e17, 8.7e-11, np.pi
R, RS = 55.0, 1.9                     # dilaton and loose size over m (build-brake)
M1, M2, M3 = 0.03, 0.05, 0.10         # gauginos over m, low scale (build-brake)
MASSES = (1e6, 1e7, 1e8, 1e9)
ATM, VH = 0.05e-9, 174.0


def gstar(T):
    return 106.75 if T > 100 else 86.25 if T > 5 else 61.75 if T > 0.2 else 10.75


def temp(gamma):
    """Temperature when H = gamma, radiation."""
    T = 1.0
    for _ in range(60):
        T = (90 / (PI**2 * gstar(T))) ** 0.25 * np.sqrt(gamma * MP)
    return T


# dilaton: gauge c^2/(64 pi) per boson with c = sqrt 2, gauginos equal, gravitinos kappa^2/(288 pi)
def dilaton(loose=1, kappa=3.0):
    u = 1 / (32 * PI)
    return {"gauge": 12 * u, "gauginos": 12 * u, "gravitinos": kappa**2 / (288 * PI),
            "loose phases": loose * u / 2, "loose sizes": loose * u / 2}


def grav_width(scalars=False):
    return (193 if scalars else 144) / (384 * PI)


def toric(n, q, A=50.0):
    """Cubic couplings (c/2) x_i d a_j d a_k of the loose multiplets for W ~ prod phi^n e^{-aS}."""
    n, q = np.array(n, float), np.array(q, float)
    phi = np.sqrt(n / A)
    goldstone = np.append((q @ n) / A, q * phi)          # S first
    hold = np.append(-A, np.sqrt(n * A))
    basis = np.linalg.svd(np.array([goldstone, hold]))[2][2:]
    k = lambda a, b, c: np.sqrt(2) * np.sum(a[1:] * b[1:] * c[1:] / phi) - 2 * np.sqrt(2) * a[0] * b[0] * c[0]
    out = []
    for w in basis:
        out.append(sum(k(w, a, b) ** 2 for a in basis for b in basis) / (128 * PI))
    h = hold / np.linalg.norm(hold)
    return out, [k(h, w, w) for w in basis]


def history(share, Ca, Ch, B32=None, loose=1):
    """Dilaton, loose size (energy share at start), gravitinos, axions, radiation; comoving, rates in Gamma_S.
    The new sizes made by the dilaton itself (2 per cent) are counted as radiation."""
    d = dilaton(loose)
    CS = sum(d.values())
    B32 = d["gravitinos"] / CS if B32 is None else B32
    Ba = d["loose phases"] / CS
    gs = (Ca + Ch) * RS**3 / (CS * R**3)
    gg = grav_width() / (CS * R**3)
    # variables are comoving: S, s (matter), n32, P32, ax, rad, lna ; H^2 = rho/3 with rho in Gamma_S units
    H0 = 1e3
    rho0 = 3 * H0**2

    floor = 1e-14 * rho0

    def f(x, y):
        S, s, n, P, ax, rad = y
        a = np.exp(x)
        live = n > floor
        mean = P / n if live else 0.0                    # comoving momentum of a gravitino, mass 1
        en = np.sqrt(1 + (mean / a) ** 2)
        rho = (max(S, 0) + max(s, 0) + (n * en if live else 0)) / a**3 + (ax + rad) / a**4
        H = np.sqrt(rho / 3)
        dS, ds, dn = max(S, 0) / H, gs * max(s, 0) / H, (gg * n / en / H if live else 0)
        return [-dS, -ds, 2 * B32 * dS / R - dn, B32 * dS * a - dn * mean,
                a * (Ba * dS + Ca / (Ca + Ch) * ds), a * ((1 - Ba - B32) * dS + Ch / (Ca + Ch) * ds + dn * en)]

    sol = solve_ivp(f, (0, 22), [rho0 * (1 - share), rho0 * share, 0, 0, 0, 1e-6 * rho0],
                    method="LSODA", rtol=1e-8, atol=1e-12 * rho0, max_step=0.05)
    S, s, n, P, ax, rad = sol.y[:, -1]
    assert max(S, s, n) < 1e-6 * rho0 * max(B32 / R, 1e-4), (S, s, n)
    return rad**0.75, 43 / 7 * (10.75 / 86.25) ** (1 / 3) * ax / rad   # comoving entropy up to a constant


def f2(x):
    return 1 - 8 * x + 8 * x**3 - x**4 - 12 * x**2 * np.log(x)


def flavour_check(seed=1, n=200):
    """Im of lambda* (products of propagator matrices) lambda summed over flavours, and with a random product."""
    rng = np.random.default_rng(seed)
    worst, control = 0, 0
    for _ in range(n):
        def herm():
            a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
            return np.linalg.inv(a @ a.conj().T + np.eye(3))
        U, D = herm(), herm()
        lam = rng.normal(size=(3, 3, 3)) + 1j * rng.normal(size=(3, 3, 3))
        lam = lam - lam.transpose(0, 2, 1)
        op = lambda a, b, c: np.einsum("ijk,ia,jb,kc,abc", lam.conj(), a, b, c, lam, optimize=True)
        one = np.eye(3)
        for z in (op(one, D @ D, D), op(one, D @ D @ D, one), op(U, D @ D, one), op(U @ U, D, one), op(U, D, D)):
            worst = max(worst, abs(z.imag) / abs(z))
        control = max(control, abs(op(one, D @ herm(), one).imag) / abs(op(one, D, one)))
    return worst, control


def spiral(c, a, theta, H0=1.5, tmax=400.0):
    """Flat direction with W = phi^6/6: n_phi/(3 H^2) at late times, units m = 1."""
    t0 = 2 / (3 * H0)
    x = max((c * H0**2 - 1) / 5, 0) ** 0.125
    if x == 0:
        return 0.0, 0.0
    p = x * np.exp(1j * theta)

    def f(t, y):
        z, v = y[0] + 1j * y[1], y[2] + 1j * y[3]
        H = 2 / (3 * t)
        w = -3 * H * v - z * (1 - c * H * H) - 5 * abs(z) ** 8 * z - a * np.conj(z) ** 5
        return [v.real, v.imag, w.real, w.imag]

    s = solve_ivp(f, (t0, tmax), [p.real, p.imag, 0, 0], method="DOP853", rtol=1e-8, atol=1e-12)
    z, v = s.y[0, -1] + 1j * s.y[1, -1], s.y[2, -1] + 1j * s.y[3, -1]
    H = 2 / (3 * tmax)
    return 2 * (np.conj(z) * v).imag / (3 * H * H), x


def main():
    d = dilaton()
    CS = sum(d.values())
    print("1. DILATON  C =", round(CS, 4), {k: round(v / CS, 4) for k, v in d.items()})
    print("   gravitino share for kappa 1, 3, 5:", [round(k * k / 288 / PI / sum(dilaton(1, k).values()), 4) for k in (1, 3, 5)])
    print("   dNeff from the dilaton per massless phase:", round(43 / 7 * (10.75 / 106.75) ** (1 / 3) * d["loose phases"] / CS, 3))
    print("2. LOOSE SIZES: C into own phases; dilaton coupling to each phase (sqrt 2 expected)")
    for n, q in (((1, 1), (1, 1)), ((1, 2), (1, 1)), ((1, 5), (1, 1)), ((1, 2), (1, 3)), ((3, 3, 3), (1, 1, 1)), ((1, 2, 3), (1, 1, 2)), ((2,) * 6, (1,) * 6)):
        c, h = toric(n, q)
        print("   n", n, "q", q, "C", np.round(c, 4), "dilaton c", np.round(h, 3))
    print("3. TEMPERATURES (GeV): m, dilaton, size C=0.05, size C=0.35, size loop only 1e-4, gravitino")
    for m in MASSES:
        G = lambda C, M: temp(C * M**3 / MP**2)
        print(f"   {m:.0e}", *[f"{x:.3g}" for x in (G(CS, R * m), G(.05, RS * m), G(.35, RS * m), G(1e-4, RS * m), G(grav_width(), m))])
    print("4. HISTORY: share of loose size, C_a, C_h -> dilution against no size and no gravitino, dNeff")
    e0 = history(0, .05, .3, B32=0)[0]
    for share, ca, ch in ((0, .05, .3), (.007, .05, .3), (.007, .05, .05), (.007, .05, 1e-4), (.007, .12, .3), (.001, .05, 1e-4), (1e-4, .05, 1e-4),
                          (.75, .05, 1e-4), (.75, .05, .3), (.75, .05, 1.0), (.75, .13, .3)):
        e, dn = history(share, ca, ch)
        print(f"   {share:7.4f} {ca:5.2f} {ch:7.4f}  entropy {e / e0:7.2f}  dNeff {dn:6.3f}")
    dil = history(0, .05, .3)[0] / e0
    print("   dilaton share at the start if inflation stops at H = 1.5 m: 3 (H/r m)^2 =", round(3 * (1.5 / R) ** 2, 4), "; loose size, value 0.2 MP: 0.2^2/6 =", round(.04 / 6, 4))
    print("5. STABLE GAUGINO (exact matter parity): Omega h^2 / 0.12, best case wino, one per gravitino")
    for m in MASSES:
        TS, Tg = temp(CS * (R * m) ** 3 / MP**2), temp(grav_width() * m**3 / MP**2)
        Y = 2 * d["gravitinos"] / CS * .75 * TS / (R * m) / dil
        M, g = M1 * m, gstar(Tg)
        Yann = np.sqrt(PI**2 * g / 90) * Tg**2 / MP / (2 * PI**2 / 45 * g * Tg**3 * 3 * PI * .033**2 / M**2)
        print(f"   {m:.0e} Y32 {Y:.1e} Yann {Yann:.1e} excess {2.74e8 * M * min(Y, Yann) / .12:.1e}")
    print("6. ROAD A, heavy neutrinos. alpha = 1 + values in the mass; eps needed against the hierarchical bound")
    x = np.linspace(.01, .499, 500)
    for al in (1, 5, 10):
        w = al**2 * x**2 * ((1 - 4 * x**2) ** 1.5 + (1 - 4 * x**2) ** .5) / (32 * PI)
        B = w / (CS + w)
        for m in MASSES:
            TS = temp(CS * (R * m) ** 3 / MP**2)
            eps = np.minimum(2 * 3 * ATM * x * R * m / (8 * PI * VH**2), 1)
            Y = .35 * 2 * B * .75 * TS / (R * m) / dil
            i = np.argmax(Y * eps)
            print(f"   alpha {al:2d} m {m:.0e} M_N {x[i] * R * m:.1e} B {B[i]:.3f} TS {TS:.2g} eps needed {YOBS / Y[i]:.1e} bound {eps[i]:.1e} missing {YOBS / Y[i] / eps[i]:.1e}")
    print("7. ROAD B, gluino -> u d d. flavour sum Im:", "{:.1e}, control {:.1e}".format(*flavour_check()))
    for m in MASSES:
        TS = temp(CS * (R * m) ** 3 / MP**2)
        Y = 2 * 8 / (32 * PI) / CS * .75 * TS / (R * m) / dil
        eps = 2 * .0105 * M1 * M3 * f2((M1 / M3) ** 2)
        print(f"   {m:.0e} gluinos/s {Y:.1e} eps max {eps:.1e} Y {Y * eps:.1e} sine needed {YOBS / Y / eps:.2g}")
    print("8. SMALL VIOLATION of matter parity: least coupling for the bino, and the proton product")
    for m in MASSES:
        M = M1 * m
        TS = temp(CS * (R * m) ** 3 / MP**2)
        Tdom = 4 / 3 * 2 * d["gravitinos"] / CS * .75 * TS / (R * m) / dil * M
        w = .0105 / (16 * PI**2) * M**5 / m**4
        lam = [np.sqrt(np.sqrt(PI**2 * gstar(T) / 90) * T**2 / MP / w) for T in (4.1e-3, Tdom)]
        print(f"   {m:.0e} dominates at {Tdom:.2g} GeV; least lambda {lam[0]:.1e} (nuclei) {lam[1]:.1e} (no dilution); proton l'l'' < {2.5e-27 * (m / 100) ** 2:.1e}")
    print("9. ROAD C, flat direction with W = C6 (udd)^2/Ms^3")
    th = (np.arange(12) + .5) * 2 * PI / 6 / 12
    ys = {}
    for c in (.4, .6, 1, 2, 4):
        for a in (1, 3):
            v = [spiral(c, a, t, H0=1.5) for t in th]
            ys[c, a] = np.sqrt(np.mean([u[0] ** 2 for u in v]))
            print(f"   c {c} a {a} start {v[0][1]:.2f} rms n m/(rho) {ys[c, a]:.3f} largest {max(abs(u[0]) for u in v):.3f}")
    y = ys[1, 3]
    for m in MASSES:
        TS = temp(CS * (R * m) ** 3 / MP**2)
        phi2 = np.sqrt(m * MS**3)                            # C6 = 1
        Y = .35 / 3 * y * phi2 / (m * MP**2) * .75 * TS / dil
        for share in (1, 2e-3):
            C6 = (Y / share / YOBS) ** 2
            print(f"   m {m:.0e} dilaton share {share:g} Y(C6=1) {Y / share:.1e} C6 asked {C6:.1e} = {np.log(C6) / np.log(.37):.1f} values of 0.37; phi0/MP {np.sqrt(phi2 / np.sqrt(C6)) / MP:.1e}")
    for m in MASSES:                                     # n = 4: L Hu, W = (L Hu)^2/M, phi0^2 = m M
        TS = temp(CS * (R * m) ** 3 / MP**2)
        need = YOBS / (.35 / 2 * y / m / MP**2 * .75 * TS / dil)
        print(f"   L Hu: m {m:.0e} phi0^2/MP^2 needed {need / MP**2:.1e}, lightest neutrino {VH**2 * m / need * 1e9:.1e} eV (share 1), {VH**2 * m / need / 2e-3 * 1e9:.1e} (share 2e-3)")


if __name__ == "__main__":
    main()
