# ruff: noqa: E501, E741
r"""Number of heavy strings against a formula that knows only the costs of the two sides and D   (report core-heat.md)

rho(N) = (2 pi)^2 (aL aR)^(D/4) N^(-D/2) I_{D/2}(4 pi sqrt(aL N)) I_{D/2}(4 pi sqrt(aR N)),  N = alpha' M^2 / 4, bosons plus fermions.
Run (parts are independent): PYTHONPATH=src:agents/opus-5.5-high/scripts python core_heat.py modes|ten|turn|towers|size|four Y
"""
import sys

import core_sumrule as C
from mpmath import besseli, exp, mp, mpc, mpf, nstr, pi, quad, sqrt

mp.dps = 25


def bessel(a, N, nu, p=1):
    """growth of one side: polar term p q^-a, order nu"""
    return 2 * pi * p * (mpf(a) / N)**(mpf(nu) / 2) * besseli(nu, 4 * pi * sqrt(mpf(a) * N))


def modes():
    """step 1: heat of one vibration at small beta, with and without a turn; (2 pi/beta)^2 / 24 or / 48"""
    b = mpf('0.05')
    top = int(70 / b)
    print('one vibration, beta = 0.05: energy x (beta/2 pi)^2, the 1/(2 beta) term of bosons removed; 1/24 = 0.0416667, 1/48 = 0.0208333')
    for name, first, stat, zero in (('boson, whole modes', mpf(1), 1, -mpf(1) / 24), ('fermion, half modes', mpf(1) / 2, -1, -mpf(1) / 48),
                                    ('fermion, whole modes', mpf(1), -1, mpf(1) / 24)):
        s = sum((first + n) / (exp((first + n) * b) - stat) for n in range(top)) + zero
        s += 1 / (2 * b) if stat == 1 else 0
        print(f'  {name:32s} zero-point {nstr(zero, 6):>10s}   heat coefficient {nstr(s * (b / (2 * pi))**2, 10)}')
    for t in (mpf(1) / 6, mpf(1) / 3, mpf(1) / 2):
        s = sum((t + n) / (exp((t + n) * b) - 1) + (1 - t + n) / (exp((1 - t + n) * b) - 1) for n in range(top)) / 2 - mpf(1) / 24 + t * (1 - t) / 4
        print(f'  boson turned {nstr(t, 4):18s} zero-point {nstr(-mpf(1) / 24 + t * (1 - t) / 4, 6):>10s}   heat coefficient {nstr(s * (b / (2 * pi))**2, 10)}')
    print('towers of step 1, 1/2, 1/3, 1/6: zero-point s/24 and heat 1/(24 s)')
    for d in (1, 2, 3, 6):
        s = sum(mpf(n) / d / (exp(mpf(n) / d * b) - 1) for n in range(1, top * d)) - mpf(1) / (24 * d) + 1 / (2 * b)
        print(f'  step 1/{d}: zero-point -1/{24 * d}   heat {nstr(s * (b / (2 * pi))**2, 10)} = {d}/24')


def mul(a, b, n):
    out = [mpf(0)] * n
    for i, x in enumerate(a):
        if x:
            for j in range(n - i):
                out[i + j] += x * b[j]
    return out


def geo(z, n, start, step, sign=1):
    """product over k >= 0 of (1 - z q^(start + k step))^-1 (sign 1) or (1 + z q^...) (sign -1)"""
    out = [mpc(1)] + [mpc(0)] * (n - 1)
    k = start
    while k < n:
        if sign == 1:
            for i in range(k, n):
                out[i] += z * out[i - k]
        else:
            for i in range(n - 1, k - 1, -1):
                out[i] += z * out[i - k]
        k += step
    return out


def power(a, k, n):
    out = [mpf(1)] + [mpf(0)] * (n - 1)
    for _ in range(k):
        out = mul(out, a, n)
    return out


def ten():
    """supersymmetric E8 x E8 string in D = 10: exact states of each level against the formula"""
    n = 61
    e4 = [mpf(1)] + [240 * mpf(sum(d**3 for d in range(1, k + 1) if k % d == 0)) for k in range(1, n)]
    p1 = [x.real for x in geo(mpf(1), n, 1, 1)]
    p24 = power(power(p1, 8, n), 3, n)
    left = mul(mul(e4, e4, n), p24, n)                                       # level N = index - 1
    f = [x.real for x in geo(mpf(1), n, 1, 1, -1)]
    right = [16 * x for x in mul(power(p1, 8, n), power(f, 8, n), n)]        # level N = index, 8 + 8 and their towers
    print('D = 10, E8 x E8:   N   exact left x right      formula          ratio     ratio with 1/6 in place of 1/2')
    for N in (1, 2, 3, 5, 10, 20, 40, 59):
        ex = left[N + 1] * right[N]
        fo = bessel(1, N, 5) * bessel(mpf(1) / 2, N, 5)
        print(f'  {N:3d}  {nstr(ex, 12):>22s}  {nstr(fo, 12):>22s}  {nstr(ex / fo, 10):>14s}  {nstr(ex / (bessel(1, N, 5) * bessel(mpf(1) / 6, N, 5)), 4)}')


def turn():
    """phase of the turn (1,1,-2)/6 with exp(2 pi i Y) in both E8, traced over the strings NOT turned of E8 x E8 x E6"""
    mp.dps = 70
    n = 41
    V = [mpf(x) / 6 for x in (0, 0, 1, 1, 1, 1, 1, 5)]

    def line(v, half, sgn, scale):
        """sum over x in Z + half of sgn^(x - half) e(v x) q^(scale x^2 / 2), returned as dict exponent*8 -> value"""
        out = {}
        for k in range(-13, 14):
            x = mpf(k) + (mpf(1) / 2 if half else 0)
            e = int((2 * k + (1 if half else 0))**2)
            out[e] = out.get(e, 0) + (sgn**k) * exp(2j * pi * v * x)
        return out

    def prod(vs, half, sgn, size):
        out = {0: mpc(1)}
        for v in vs:
            l, new = line(v, half, sgn, 1), {}
            for a, x in out.items():
                for b, y in l.items():
                    if a + b <= 8 * size:
                        new[a + b] = new.get(a + b, 0) + x * y
            out = new
        return out

    def e8():
        parts = [prod(V, h, s, n) for h in (0, 1) for s in (1, -1)]
        return [sum(p.get(8 * k, 0) for p in parts).real / 2 for k in range(n)]
    th8 = e8()
    R = 8                                                                    # E6 root lattice from three A2: a^3 + 2 c^3
    A, c = [mpf(0)] * n, [mpf(0)] * n
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            q = i * i + i * j + j * j
            if q < n:
                A[q] += 1
            q3 = q + i + j                                                   # (norm - 1/3) of the shifted lattice: i^2 + i j + j^2 + i + j
            if q3 < n:
                c[q3] += 1
    e6 = [x + 2 * y for x, y in zip(power(A, 3, n), [mpf(0)] + power(c, 3, n)[:n - 1], strict=True)]
    p1 = [x.real for x in geo(mpf(1), n, 1, 1)]
    left = mul(mul(mul(th8, th8, n), e6, n), power(power(p1, 8, n), 3, n), n)
    tw = [mpf(0), mpf(1) / 6, mpf(1) / 6, -mpf(1) / 3]
    vec, spi = [prod(tw, 0, s, n + 1) for s in (1, -1)], [prod(tw, 1, s, n + 1) for s in (1, -1)]
    # bosons: odd sum of the four charges, start -1/2; fermions: one spinor class; every state counted with +
    ferm = [(vec[0].get(8 * k + 4, 0) - vec[1].get(8 * k + 4, 0)).real / 2 for k in range(n)]
    ferm = [x + (spi[0].get(8 * k + 4, 0) + spi[1].get(8 * k + 4, 0)).real / 2 for k, x in enumerate(ferm)]
    osc = power(p1, 4 + 2, n)                                                # four charge towers and the two space bosons
    for t in (mpf(1) / 6, mpf(1) / 6, mpf(1) / 3):
        w = exp(2j * pi * t)
        osc = [x.real for x in mul(mul(osc, geo(w, n, 1, 1), n), geo(1 / w, n, 1, 1), n)]
    right = mul(ferm, osc, n)
    print('first left coefficients with the phase:', [nstr(x, 8) for x in left[:5]], ' E6:', [int(x) for x in e6[:4]])
    print('first right coefficients with the phase:', [nstr(x, 8) for x in right[:5]])
    plain8 = [mpf(1)] + [240 * mpf(sum(d**3 for d in range(1, k + 1) if k % d == 0)) for k in range(1, n)]
    allL = mul(mul(mul(plain8, plain8, n), e6, n), power(power(p1, 8, n), 3, n), n)
    f = [x.real for x in geo(mpf(1), n, 1, 1, -1)]
    allR = [16 * x for x in mul(power(p1, 8, n), power(f, 8, n), n)]
    print('  N   left/formula(1/6)   right/formula(1/6)   phase-weighted / all')
    for N in (1, 2, 3, 5, 10, 15, 20, 30, 38):
        l, r = left[N + 1] / bessel(mpf(1) / 6, N, 2, 36 / sqrt(3)), right[N] / bessel(mpf(1) / 6, N, 2, sqrt(3))
        print(f'  {N:3d}  {nstr(l, 8):>14s}  {nstr(r, 8):>14s}   {nstr(left[N + 1] * right[N] / (allL[N + 1] * allR[N]), 4)}')
    mp.dps = 25


def towers():
    """the list 1, 2, 7, 16, 39, 80 of core-invariant (two towers each of steps 1, 1/2, 1/3, 1/6): bottom -1/6, growth of cost 1"""
    n = 601
    f = [mpf(1)] + [mpf(0)] * (n - 1)
    for d in (1, 1, 2, 2, 3, 3, 6, 6):
        f = tower(f, d, n)
    print('towers 1, 1/2, 1/3, 1/6, twice:', [int(x) for x in f[:7]], ' level = (k - 1)/6')
    for k in (7, 31, 61, 121, 301, 600):
        L = mpf(k - 1) / 6
        print(f'  level {nstr(L, 5):>6s}  exact/formula with cost 1: {nstr(f[k] / (bessel(1, L, 5) / 216), 8):>12s}   with cost 1/6: {nstr(f[k] / (bessel(mpf(1) / 6, L, 5) / 216), 4)}')


def tower(f, d, n):
    """times the product over k of (1 - p^(d k))^-1"""
    f = list(f)
    for k in range(d, n, d):
        for i in range(k, n):
            f[i] += f[i - k]
    return f


def size():
    """mean square size per direction of a free heavy string, exact level counts against (pi alpha'/12) sqrt(N) (1/sqrt aL + 1/sqrt aR)"""
    n = 201
    p1 = [x.real for x in geo(mpf(1), n, 1, 1)]
    p8 = power(p1, 8, n)
    f8 = power([x.real for x in geo(mpf(1), n, 1, 1, -1)], 8, n)
    sides = {'24': (mul(mul(p8, p8, n), p8, n), 1, mpf(1)), '12': (mul(p8, f8, n), 0, mpf(1) / 2)}
    print('per side: sum over modes of 2 n_k / k (exact) over (pi/6) sqrt(N/a); next term -log(N/a)/2; share of the level in one position (exact) against 1/content')
    for N in (10, 25, 50, 100, 198):
        row = []
        for name, (d, off, a) in sides.items():
            L = N + off
            occ = [sum(d[L - k * j] for j in range(1, L // k + 1)) / d[L] for k in range(1, L + 1)]
            s = sum(2 * o / k for k, o in enumerate(occ, 1))
            e = sum(k * o for k, o in enumerate(occ, 1)) / L
            rest = s - pi / 6 * sqrt(N / a) + mp.log(N / a) / 2
            row.append(f'side {name}: size {nstr(s / (pi / 6 * sqrt(N / a)), 6)}, size - leading + log(N/a)/2 = {nstr(rest, 4)}, share x content {nstr(e * int(name), 6)}')
        print(f'  N = {N:3d}   ' + '   '.join(row))


def rightp(T, a, b):
    """as core_sumrule.right, fermions counted with +"""
    return mp.conj(C.lattice(T, C.TW, mpf(0), a, b, -1) + C.lattice(T, C.TW, mpf(1) / 2, a, b, 1))


GROUP = {'no operation': 6, 'sign alone': 3, 'third alone': 2, 'sign and third (M50)': 1}


def block(T, e, a, b, torus):
    z = C.left(T, a, b)**2 / e**16 * rightp(T, a, b) / mp.conj(e)**4 * exp(-1j * pi * a * b * C.V2)
    n2 = abs(e)**2
    if a % 3 == 0 and b % 3 == 0:
        return z * torus / n2**8
    q = T(mpf(1) / 2 + mpf(a) / 3, mpf(b) / 3 + mpf(1) / 2)
    return z * (3 / abs(q)**2)**3 * n2


def four(y):
    """D = 4 at the E6 point of the torus: total of all states with weight exp(-pi alpha' M^2 y), against the formula with only 1, 1/2 and D"""
    mp.dps = 18
    y = mpf(y)
    M = 8
    while 2 * pi * y * M - 4 * pi * sqrt(mpf(M)) < 12:
        M = M * 9 // 8 + 1
    grid = {}
    for k in range(M // 2 + 1):
        tau = mpc(mpf(k) / M, y)
        T, e, tor = C.Theta(tau), C.eta(tau), C.e6(tau)
        c = 1 if k == 0 or 2 * k == M else 2
        for a in range(6):
            for b in range(6):
                grid[a, b] = grid.get((a, b), 0) + c * (block(T, e, a, b, tor) if a < 4 else block(T, e, 6 - a, -b % 6, tor)).real / M
    u = quad(lambda x: 2 * ((x * x + y * y) * exp(2j * pi / mpc(x, y) - 1j * pi / mpc(x, -y))).real, [0, y / 4, y / 2, y, 2 * y, mpf(1) / 2])
    print(f'y = {nstr(y, 4)}, {M} points, formula {nstr(u, 10)}')
    for name, s in GROUP.items():
        n = 6 // s
        cl = [sum(grid[a, b] for b in range(0, 6, s)) / n for a in range(0, 6, s)]
        print(f'  {name:22s} total/formula {nstr(sum(cl) / u, 8):>11s}   share of each class ' + ' '.join(nstr(x / sum(cl), 6) for x in cl))


if __name__ == '__main__':
    {'modes': modes, 'ten': ten, 'turn': turn, 'size': size, 'towers': towers, 'four': lambda: four(sys.argv[2])}[sys.argv[1]]()
