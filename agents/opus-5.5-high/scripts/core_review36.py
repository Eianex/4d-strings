"""core-review36: exact element of one spectator vibration on a joining (free direction f).

Lengths 1 and eps -> 1 + eps, map rho = ln z + eps ln(1 - z), joint z0 = 1/(1+eps).
C(N, Nout): vibration N in, Nout out, short string without f vibrations, momentum f zero.
phi(l, k): the same vibration read by the local field d^l X at the joint (z frame).
"""
from mpmath import binomial, log, mp, mpf

mp.dps = 40


def data(eps):
    z0 = 1 / (1 + eps)
    return z0, log(z0) + eps * log(1 - z0)


def coef_in(n_in, j, eps):
    """Coefficient of z^j in (1-z)^(-N eps)."""
    return (-1) ** j * binomial(-n_in * eps, j)


def coef_out(n_out, j, eps):
    """Coefficient of w^(-j) in (1-1/w)^(Nout eps/(1+eps))."""
    return (-1) ** j * binomial(n_out * eps / (1 + eps), j)


def contraction(n_in, n_out, eps):
    _, r0 = data(eps)
    s = sum(n * coef_in(n_in, n_in - n, eps) * coef_out(n_out, n_out - n, eps)
            for n in range(1, min(n_in, n_out) + 1))
    return s * mp.exp(n_in * r0 - n_out * r0 / (1 + eps))


def phi_in(lev, n_in, eps):
    """Residue at 0 of e^(-N(rho-rho0)) / (z0-z)^(lev+1)."""
    z0, r0 = data(eps)
    s = sum(coef_in(n_in, n_in - 1 - j, eps) * binomial(lev + j, lev) * z0 ** (-lev - 1 - j)
            for j in range(n_in))
    return s * mp.exp(n_in * r0)


def phi_out(lev, n_out, eps):
    """The same for a vibration that goes out: coefficient at w = infinity, 1/(w-z0)^(lev+1)."""
    z0, r0 = data(eps)
    s = sum(coef_out(n_out, n_out - lev - i, eps) * binomial(lev + i, i) * z0**i
            for i in range(n_out - lev + 1))
    return s * mp.exp(-n_out * r0 / (1 + eps))


def expand(values, basis):
    """Coefficients of a function of N = 1, 2, ... on basis functions, and the misfit beyond."""
    size = len(basis)
    mat = mp.matrix(size, size)
    for i in range(size):
        for j in range(size):
            mat[i, j] = basis[j](i + 1)
    sol = mp.lu_solve(mat, mp.matrix([values(i + 1) for i in range(size)]))
    miss = max(abs(values(n) - sum(sol[j] * basis[j](n) for j in range(size)))
               for n in range(size + 1, size + 9))
    return list(sol), miss


def poly_in(lev, n):
    return binomial(n + lev - 1, lev)


def poly_out(lev, n):
    return binomial(n, lev)


def commutators():
    """Energy difference times the free overlap is a local field at the joint; with L0 it is not."""
    print("LINE c: (energy difference) x C / (phi_1 phi_1), over eps: must not depend on N, Nout")
    e = mpf(10) ** -3
    for n_in, n_out in ((5, 3), (12, 10), (3, 5), (7, 1), (9, 9)):
        c = contraction(n_in, n_out, e)
        den = phi_in(1, n_in, e) * phi_out(1, n_out, e) * e
        print("  ", n_in, n_out, "with H:", mp.nstr((n_in - n_out / (1 + e)) * c / den, 15),
              " with L0:", mp.nstr((n_in - n_out) * c / den, 8))


def remainder():
    """V = eps^-s [H, field (dX dX Y)], zero on every flying pair, with no element without f.

    Line b would give M_m = O(eps^2 ln eps V).  Read M_m from the exact coefficients.
    """
    print("LINE b: M_m read from exact coefficients of an invisible V of size 1 (V_m = 0)")
    m = 2
    for p in (2, 4, 6):
        e = mpf(10) ** -p
        cin, miss1 = expand(lambda n, e=e: n * phi_in(1, n, e),
                            [lambda n, lev=lev, e=e: phi_in(lev, n, e) for lev in (1, 2, 3)])
        cout, miss2 = expand(lambda n, e=e: n * phi_out(1, n, e),
                             [lambda n, lev=lev, e=e: phi_out(lev, n, e) for lev in (1, 2, 3)])

        def flying(n_out, cin=cin, cout=cout, e=e):
            # element with polynomials P_l in place of phi_l, on N = Nout + m, over N Nout
            n = n_out + m
            left = sum(c * poly_in(i + 1, n) for i, c in enumerate(cin)) * n_out
            right = n * sum(c * poly_out(i + 1, n_out) for i, c in enumerate(cout))
            rest = n - n_out / (1 + e)  # both states have total level 0
            return (left - right / (1 + e) - rest * n * n_out) / (n * n_out)

        def exact(n_out, cin=cin, cout=cout, e=e):
            n = n_out + m
            left = sum(c * phi_in(i + 1, n, e) for i, c in enumerate(cin)) * phi_out(1, n_out, e)
            right = phi_in(1, n, e) * sum(c * phi_out(i + 1, n_out, e) for i, c in enumerate(cout))
            rest = n - n_out / (1 + e)
            return left - right / (1 + e) - rest * phi_in(1, n, e) * phi_out(1, n_out, e)

        x = [flying(n) / e for n in (3, 5, 9)]
        second = ((x[2] - x[1]) / 4 - (x[1] - x[0]) / 2) / 6
        slope = (x[1] - x[0]) / 2 - 8 * second
        const = x[0] - 9 * second - 3 * slope
        miss, zero = max(miss1, miss2), max(abs(exact(n)) for n in range(3, 9))
        print(f"   eps 1e-{p}: misfit {mp.nstr(miss, 2)}, exact element {mp.nstr(zero, 2)}, "
              f"M_m / eps = {mp.nstr(const, 8)}, "
              f"so line b reads V_m = {mp.nstr(-m * const, 8)}, true 0")


def hidden_graviton():
    """A free graviton plus an invisible eps^-2 [H, dX^g G]: is the rung read right?

    u holds one quantum r of dX^g, u' none.  V_m is the hidden element without f.
    """
    print("RUNG on a free string: -(m/eps) M_m against the hidden V_m; difference / V_m / eps")
    r = 3
    for p in (3, 5, 7):
        e = mpf(10) ** -p
        out = []
        for n_in in (4, 9, 20):
            n_out = n_in + r  # flying: both total levels vanish
            hidden = phi_in(1, r, e) * (n_out / (1 + e) - n_in) / e**2
            const = (n_in - n_out / (1 + e)) * contraction(n_in, n_out, e) / (
                phi_in(1, n_in, e) * phi_out(1, n_out, e))
            touching = const * phi_in(1, r, e) * phi_in(1, n_in, e) * phi_out(1, n_out, e) / e**2
            read = touching / (n_in * n_out) * r / e
            out.append(mp.nstr((read / hidden - 1) / e, 8))
        print(f"   eps 1e-{p}", out)


if __name__ == "__main__":
    commutators()
    remainder()
    hidden_graviton()
    print("contraction / (N N' eps / m); then (ratio - 1)/eps - m ln eps")
    for n_in, n_out in ((5, 3), (12, 10), (40, 38), (3, 5), (7, 1)):
        m = n_in - n_out
        for p in (3, 5, 7):
            e = mpf(10) ** -p
            r = contraction(n_in, n_out, e) * m / (n_in * n_out * e)
            print(n_in, n_out, p, mp.nstr(r, 12), mp.nstr((r - 1) / e - m * log(e), 10))
    print("phi_1(N)/N: (ratio - 1)/eps - N ln eps, against N ln N (not a polynomial)")
    for n_in in (1, 2, 4, 8, 16, 32):
        e = mpf(10) ** -9
        x = (phi_in(1, n_in, e) / n_in - 1) / e - n_in * log(e)
        print(n_in, mp.nstr(x, 10), mp.nstr(x - n_in * log(n_in), 10))
