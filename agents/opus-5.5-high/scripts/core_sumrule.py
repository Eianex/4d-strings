# ruff: noqa: E501, E741
r"""Sum over all masses, bosons minus fermions, of a closed string: S(y) = sum over physical states (-1)^F exp(-pi alpha' M^2 y)   (report core-sumrule.md)

Published rule (Kutasov-Seiberg; Dienes-Moshe-Myers): S(y) -> (3/pi) I y^m when y -> 0, m = D/2 - 1, I = int_F d^2tau tau2^(-1-D/2) Zhat, V = -(1/2) (4 pi^2 alpha')^(-D/2) I.
Result here: a heterotic string has N = D - 2 states q^-1 (left vacuum with the right side of the graviton); they add N x a fixed polynomial `graviton(D)`, whose first term is
24, -240, 504, -480, 264 for D = 2, 4, 6, 8, 10, so S(0) is not zero.
Physical states only (left energy = right energy): S(y) = mean over tau1 of Zhat(tau1 + i y), a sum over M equal points, exact up to states with left - right = M, 2M, ...
Strings: SO(16) x SO(16) in D = 10, and M50 at the E6 point of its torus in D = 4 (blocks of core_m50_energy.py written again with arbitrary precision).
Run (each under two minutes): PYTHONPATH=src:agents/opus-5.5-high/scripts python core_sumrule.py terms|levels|ten|four
"""
import sys

from mpmath import exp, mp, mpc, mpf, nstr, pi

mp.dps = 1000                                                              # the shifts are exact to any precision used below
TW = [mpf(1), mpf(1) / 3, mpf(1) / 3, -mpf(2) / 3]
W8 = [mpf(k) / 12 for k in (-1, 1, 1, 1, 1, 1, 3, 9)]                      # its cube is the sign of SO(16) x SO(16)
V2 = 2 * sum(x * x for x in W8) - sum(x * x for x in TW)
mp.dps = 25


def ei(x):
    return exp(2j * pi * x)


def ROOT(k):
    return ei(mpf(k % 36) / 36)


def th(tau, a, b, scale=1):
    """sum over x in Z + a of exp(i pi scale tau x^2 + 2 pi i b x)"""
    a = a - mp.nint(a)
    cut = mp.sqrt((mp.dps + 5) * mp.log(10) / (pi * scale * tau.imag)) + 1
    q, z = exp(2j * pi * scale * tau), ei(b)
    out = mpc(0)
    for s in (1, -1):                                                      # x = a + n, n >= 0; then x = a - n, n >= 1
        x = a if s == 1 else a - 1
        t = exp(1j * pi * scale * tau * x * x + 2j * pi * b * x)
        r = exp(1j * pi * scale * tau * (1 + 2 * s * x)) * z**s
        while abs(x) < cut:
            out += t
            t *= r
            r *= q
            x += s
    return out


def eta(tau):
    """Euler's pentagonal sum"""
    q, out, n = exp(2j * pi * tau), mpc(1), 1
    lim = (mp.dps + 5) * mp.log(10) / (2 * pi * tau.imag)
    while n * (3 * n - 1) // 2 < lim:
        out += (-1)**n * (q**(n * (3 * n - 1) // 2) + q**(n * (3 * n + 1) // 2))
        n += 1
    return exp(2j * pi * tau / 24) * out


def lattice(T, w, half, a, b, sign):
    """as in core_m50_energy: P in (Z^n + half) + a w, parity of the integers projected on sign, phase exp(2 pi i b w.P)"""
    out = 0
    for e in (0, 1):
        z = mpc(1)
        for x in sorted(set(w)):
            z *= T(half + a * x, b * x + mpf(e) / 2)**w.count(x)
        out += z * exp(-1j * pi * e * sum(half + a * x for x in w)) * sign**e
    return out / 2


class Theta:
    """theta values at one tau, each computed once"""
    def __init__(self, tau):
        self.tau, self.d = tau, {}

    def __call__(self, a, b):
        i, j = int(mp.nint(36 * a)) % 36, int(mp.nint(36 * b))
        k, w = (i, j % 36), (j - j % 36) // 36 * i % 36                     # b -> b + 1 gives exp(2 pi i a)
        if k not in self.d:
            v = th(self.tau, mpf(i) / 36, mpf(k[1]) / 36)
            self.d[k] = v
            i2, j2 = -i % 36, -k[1] % 36                                     # x -> -x
            self.d[i2, j2] = v * ROOT(-((-k[1] - j2) // 36) * i2)
        return self.d[k] * ROOT(w) if w else self.d[k]


def left(T, a, b):
    """one E8 with the element W8"""
    return lattice(T, W8, mpf(0), a, b, 1) + lattice(T, W8, mpf(1) / 2, a, b, 1)


def right(T, a, b):
    return mp.conj(lattice(T, TW, mpf(0), a, b, -1) - lattice(T, TW, mpf(1) / 2, a, b, 1))


def matter(T, e):
    """the four unturned pieces: Zhat of SO(16) x SO(16) without the bosons of position, times 3 (projection on order 6 restored outside)"""
    out = 0
    for a in (0, 3):
        for b in (0, 3):
            out += left(T, a, b)**2 / e**16 * right(T, a, b) / mp.conj(e)**4 * exp(-1j * pi * a * b * V2)
    return out / 2


def ten(tau):
    e = eta(tau)
    return matter(Theta(tau), e) / abs(e)**16


def e6(tau):
    """momenta of the torus at the E6 point: classes 0, 1, 2 of E6*/E6 on both sides; E6 = three A2 glued"""
    a = th(tau, 0, 0, 2) * th(tau, 0, 0, 6) + th(tau, mpf(1) / 2, 0, 2) * th(tau, mpf(1) / 2, 0, 6)
    c = 3 * eta(3 * tau)**3 / eta(tau)
    return abs(a**3 + 2 * c**3)**2 + 2 * abs(3 * a * c * c)**2


PAIRS = [(a, b) for a in range(4) for b in range(6) if (a % 3 or b % 3) and (a, b) < (-a % 6, -b % 6)]


def m50(tau):
    T, e = Theta(tau), eta(tau)
    n2 = abs(e)**2
    out = matter(T, e) / 3 * e6(tau) / n2**8
    for a, b in PAIRS:
        z = left(T, a, b)**2 / e**16 * right(T, a, b) / mp.conj(e)**4 * exp(-1j * pi * a * b * V2) / n2**2
        q = T(mpf(1) / 2 + mpf(a) / 3, mpf(b) / 3 + mpf(1) / 2)
        out += z * (3 * n2 / abs(q)**2)**3 / 3                          # (a, b) and (-a, -b) are equal
    return out


def mean(f, y, M):
    """mean over tau1 in [0, 1) with M points; f(-tau1) is the conjugate"""
    s = f(mpc(0, y)).real
    for k in range(1, (M + 1) // 2):
        s += 2 * f(mpc(mpf(k) / M, y)).real
    if M % 2 == 0:
        s += f(mpc(mpf(1) / 2, y)).real
    return s / M


def fast(f, m, y, M):
    """the same mean, each point first moved to the fundamental domain (Zhat tau2^(-m) is invariant, checked in `modular check`); few theta terms and only the digits needed"""
    import core_m50_energy as E
    import nosusy_torus as N
    import numpy as np
    out, full, low, wt = mpf(0), mp.dps, [], []
    for k in range(M // 2 + 1):
        t = mpc(mpf(k) / M, y)
        while True:
            t -= mp.nint(t.real)
            if abs(t) >= 1:
                break
            t = -1 / t
        c = 1 if k == 0 or 2 * k == M else 2
        if t.imag < 1.8:                                                   # double precision is enough here (error below 1e-6)
            low.append(complex(t))
            wt.append(float((y / t.imag)**m) * c)
            continue
        mp.dps = int(4 * pi * t.imag / mp.log(10)) + 20
        v = f(+t).real
        mp.dps = full
        out += v * (y / t.imag)**m * c
    for z, w in zip(np.array_split(np.array(low), 1 + len(low) // 400), np.array_split(np.array(wt), 1 + len(low) // 400), strict=True):
        out += float((w * (N.matter(z) if f is ten else N.matter(z) * E.torus_e6(z) / 3 + E.turned(z)).real).sum())
    return out / M


def points(y):
    """states with left - right = M weigh at most about exp(4 pi sqrt(M) - 2 pi y M)"""
    M, need = 8, 18
    while 2 * pi * y * M - 4 * pi * mp.sqrt(M) < need:
        M = M * 9 // 8 + 1
    return M


def graviton(D):
    """what one state q^-1 (left vacuum, right side massless) adds to S(y): coefficients of y^0 ... y^m, m = D/2 - 1.
    Arcs around the rationals of denominator c, a = 1/(c^2 y): -2 pi i y^(2m+1) c^(2m) x (coefficient of 1/u in (u^2 - 2 i u)^m exp(2 pi i a/u)), and sum_c r_c(1) c^(-2k) = 1/zeta(2k)"""
    m = D // 2 - 1
    out = []
    for j in range(m + 1):
        n = 2 * m + 1 - j                                                    # a^n goes with u^(n - 1) = u^(2m - j)
        out.append((-2j * pi * mp.binomial(m, j) * (-2j)**j * (2j * pi)**n / mp.factorial(n) / mp.zeta(2 * (n - m))).real)
    return out


def table(f, D, I, ys, N=None):
    N = D - 2 if N is None else N
    m, g = D // 2 - 1, [N * x for x in graviton(D)]
    print(f"D = {D}: (3/pi) I = {nstr(3 * I / pi, 10)};  part of the {N} states q^-1: " + " + ".join(f"({nstr(x, 9)}) y^{i}" for i, x in enumerate(g)))
    print("      y points        S(y)    published: (3/pi) I y^m    with the q^-1 part    rest")
    rest = []
    for y in ys:
        y = mpf(y)
        mp.dps = int(2 * pi / y / mp.log(10)) + 20
        M = points(y)
        s = fast(f, m, y, M)
        old = 3 * I / pi * y**m
        new = old + sum(x * y**i for i, x in enumerate(g))
        print(f"  {float(y):5.3f}  {M:5d} {nstr(s, 9):>14s} {nstr(old, 8):>18s} {nstr(new, 9):>22s} {nstr(s - new, 4):>12s}", flush=True)
        rest.append(float(s - new))
    mp.dps = 30
    return rest


def integral(D, n=32, top=3.):
    """I over the fundamental domain in double precision, with the stored functions; above 1 the tau1 mean (physical states only)"""
    import core_m50_energy as E
    import nosusy_torus as N
    import numpy as np
    f = (lambda t: N.matter(t)) if D == 10 else (lambda t: N.matter(t) * E.torus_e6(t) / 3 + E.turned(t))  # noqa: E731
    p, gap = -1 - D / 2, 1 / 2 if D == 10 else 1 / 6
    x, w = np.polynomial.legendre.leggauss(n)
    u, a = (x + 1) / 2, w / 2
    t1 = np.repeat(u / 2, n)
    lo = np.sqrt(1 - t1**2)
    t2 = lo + np.tile(u, n) * (1 - lo)
    cap = (2 * np.repeat(a / 2, n) * np.tile(a, n) * (1 - lo) * f(t1 + 1j * t2).real * t2**p).sum()
    line = np.arange(48) / 48
    S = lambda y: f(line + 1j * y).real.mean()  # noqa: E731
    n0 = round(S(3.6) * 3) / 3 if D == 10 else round(np.linalg.lstsq(np.stack([np.exp(-4 * np.pi * gap * k * np.linspace(2, 3.25, 7)) for k in range(5)], 1), [S(y) for y in np.linspace(2, 3.25, 7)], rcond=None)[0][0])
    ys = 1 + u * (top - 1)
    mid = sum(b * (top - 1) * S(y) * y**p for y, b in zip(ys, a, strict=True))
    r = S(top) - n0                                                          # first massive level only: its weight at top is below 1e-2 of n0 top^p
    v = np.arange(0, 12, .001) + .0005
    tail = n0 * top**(p + 1) / (-p - 1) + r * (np.exp(-4 * np.pi * gap * v) * (top + v)**p).sum() * .001
    return mpf(cap + mid + tail), n0


def series_ten(n):
    """net physical numbers of SO(16) x SO(16) level by level, exact integers: list of (L0, net)"""
    N = 2 * n + 4 + (-2 * n - 4) % 8                                                      # powers of q^(1/2)

    def mul(a, b):
        w = 4 * N                                                            # bits per coefficient, more than enough; signs by splitting
        pack = lambda c: sum(x << (w * i) for i, x in enumerate(c)) if N < 60 else int.from_bytes(b"".join(x.to_bytes(w // 8, "little") for x in c), "little")  # noqa: E731
        parts = lambda c: ([max(x, 0) for x in c], [max(-x, 0) for x in c])  # noqa: E731
        (a1, a2), (b1, b2) = parts(a), parts(b)
        p, q = pack(a1) * pack(b1) + pack(a2) * pack(b2), pack(a1) * pack(b2) + pack(a2) * pack(b1)
        mask = (1 << (w * N)) - 1
        p, q = ((z & mask).to_bytes(w * N // 8, "little") for z in (p, q))
        g = lambda z, i: int.from_bytes(z[i * w // 8:(i + 1) * w // 8], "little")  # noqa: E731
        return [g(p, i) - g(q, i) for i in range(N)]

    def pw(a, k):
        out = [1] + [0] * (N - 1)
        while k:
            out, a, k = (mul(out, a) if k & 1 else out), mul(a, a), k // 2
        return out

    def ferm(s):
        """prod (1 + s q^(m - 1/2))^2 / (1 - q^m)... written as theta/prod(1 - q^m): sum s^j q^(j^2/2)"""
        out = [0] * N
        for j in range(-N, N + 1):
            if j * j < N:
                out[j * j] += s**abs(j)
        return out
    t2 = [0] * N                                                             # theta2 / q^(1/8)
    for j in range(-N, N + 1):
        if j * (j + 1) < N:
            t2[j * (j + 1)] += 1
    p = [1] + [0] * (N - 1)
    for m in range(2, N, 2):
        for k in range(m, N):
            p[k] += p[k - m]
    i24, i12 = pw(p, 24), pw(p, 12)
    t3, t4 = ferm(1), ferm(-1)

    def ch(k):
        a, b, c = pw(t3, k), pw(t4, k), pw(t2, k)
        return [(x + z) // 2 for x, z in zip(a, b, strict=True)], [(x - z) // 2 for x, z in zip(a, b, strict=True)], [x // 2 for x in c]
    O, V, C = ch(8)                                                          # C starts at q^1 (in q: 16/16)
    o, v, s = ch(4)                                                          # s starts at q^(1/2)
    sh = lambda a, k: [0] * k + a[:N - k]  # noqa: E731
    C, s = sh(C, 2), sh(s, 1)
    add = lambda a, b: [x + z for x, z in zip(a, b, strict=True)]  # noqa: E731
    pairs = [(add(mul(O, O), mul(C, C)), v, 1), (mul(V, C), o, 2), (mul(O, C), s, -2), (add(mul(V, V), mul(C, C)), s, -1)]
    net = [0] * N
    for a, b, k in pairs:
        a, b = mul(a, i24), mul(b, i12)
        for i in range(N):                                                   # left energy i/2 - 1, right i/2 - 1/2
            if i + 1 < N:
                net[i] += k * a[i + 1] * b[i]
    return [(mpf(i - 1) / 2, net[i]) for i in range(N - 1)]


def levels():
    L = series_ten(400)
    print("SO(16) x SO(16), D = 10: alpha' M^2 / 4 and net number, bosons minus fermions")
    for h, n in L[:8]:
        print("   ", nstr(h, 3), n)
    mp.dps = 60
    for y in ("0.2", "0.1"):
        y = mpf(y)
        t = [n * exp(-4 * pi * h * y) for h, n in L]
        print(f"y = {nstr(y, 3)}: sum over exact levels {nstr(sum(t), 13)}; mean over tau1 {nstr(fast(ten, 4, y, points(y)), 13)}; last level kept adds {nstr(t[-1], 3)}")
        print("    stopping after level alpha' M^2/4 = 0, 1, 2, 4, 8, 16, 32, 64:", *(nstr(sum(t[:2 * k + 2]), 6) for k in (0, 1, 2, 4, 8, 16, 32, 64)))


def terms():
    print("what N = D - 2 states q^-1 add to S(y), coefficients of y^0 ... y^m;  first one against 2 D N / B_D")
    for D in (2, 4, 6, 8, 10):
        g = graviton(D)
        print(f"  D = {D}: one state", *(nstr(x, 9) for x in g), f"; all: S(0) = {nstr((D - 2) * g[0], 8)}, 2 D (D - 2)/B_D = {nstr(2 * D * (D - 2) / mp.bernoulli(D), 8)}")


def inputs():
    """the two integrals used by hand in D = 4: R Phi, Phi = E4 E6/Delta, and J = E4^3/Delta - 744; above 1 the tau1 means are 480/y and 0"""
    import numpy as np
    x, w = np.polynomial.legendre.leggauss(60)
    u, a = (x + 1) / 2, w / 2
    t1 = np.repeat(u / 2, 60)
    lo = np.sqrt(1 - t1**2)
    t2 = lo + np.tile(u, 60) * (1 - lo)
    W = np.repeat(a, 60) * np.tile(a, 60) * (1 - lo) / t2**2
    n = np.arange(1, 40)
    q = np.exp(2j * np.pi * (t1 + 1j * t2))
    Q = q[:, None]**n
    E2, E4, E6 = (1 + c * (Q @ np.array([sum(d**k for d in range(1, m + 1) if m % d == 0) for m in n], float)) for c, k in ((-24, 1), (240, 3), (-504, 5)))
    D = q * np.prod((1 - Q)**24, -1)
    dP = ((E2 * E4 - E6) / 3 * E6 + E4 * (E2 * E6 - E4**2) / 2 - E2 * E4 * E6) / D     # q d/dq of E4 E6/Delta
    r = (W * (2j * 2j * np.pi * dP - 2 * E4 * E6 / D / t2).real).sum() + 480 / 2
    j = (W * (E4**3 / D - 744).real).sum()
    print(f"hand derivation, D = 4: integral of R Phi {r:.1e} (used: 0), integral of J + 8 pi {j + 8 * np.pi:.1e} (used: 0)")


def ten_table():
    import numpy as np
    I, n0 = integral(10)
    x, w = np.polynomial.legendre.leggauss(40)
    u, a = (x + 1) / 2, w / 2
    t1, b = np.repeat(u, 40) / 2, np.repeat(a, 40) / 2
    lo = np.sqrt(1 - t1**2)
    t2 = lo + np.tile(u, 40) * (1 - lo)
    cap = (2 * b * np.tile(a, 40) * (1 - lo) * np.exp(2 * np.pi * t2) * np.cos(2 * np.pi * t1) * t2**-6).sum()
    print("SO(16) x SO(16): net massless", n0, " I =", nstr(I, 10), " V alpha'^5 =", nstr(-I / 2 / (4 * pi * pi)**5, 8), "; I without the 8 states q^-1:", nstr(I - 8 * cap, 6))
    table(ten, 10, I, [.5, .2, .1, .05, .03])


def four_table():
    import numpy as np
    I, n0 = integral(4, 24)
    V = -I / 2 / (2 * pi)**4
    print("M50, E6 point: net massless", n0, " I =", nstr(I, 9), " V alpha'^2 =", nstr(V, 6), "(stored 0.1158);  Str M^2 alpha' = 96 pi^2 V alpha'^2 - 96 =", nstr(96 * pi**2 * V - 96, 6))
    ys = [.2, .15, .1315, .115, .1, .087, .075, .066, .057]
    R = np.array(table(m50, 4, I, ys))
    ln, Y = np.log(ys), np.array(ys)**1.75
    A = np.stack([h(g / 2 * ln) for g in (14.134725, 21.022040) for h in (np.cos, np.sin)], 1)
    c = np.linalg.lstsq(A, R / Y, rcond=None)[0]
    print("rest / y^(7/4):          ", *np.round(R / Y).astype(int))
    print("two first Riemann zeros: ", *np.round(A @ c).astype(int), " (four fitted numbers, nine points)")


def main():
    mp.dps = 25
    what = sys.argv[1:] or ["terms", "levels", "ten", "four"]
    p = mpc(".13", "1.07")
    if "terms" in what:
        terms()
        inputs()
    if "levels" in what:
        levels()
    if "ten" in what:
        print("modular check D = 10: Zhat at tau, tau + 1, -1/tau:", *(nstr(x, 12) for x in (ten(p), ten(p + 1), ten(-1 / p) * abs(p)**8)))
        ten_table()
    if "four" in what:
        print("modular check D = 4: Zhat at tau, tau + 1, -1/tau:", *(nstr(x, 12) for x in (m50(p), m50(p + 1), m50(-1 / p) * abs(p)**2)))
        four_table()


if __name__ == "__main__":
    main()
