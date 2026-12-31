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


if __name__ == "__main__":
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
