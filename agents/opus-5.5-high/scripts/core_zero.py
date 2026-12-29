# ruff: noqa: E501, E741
r"""Why the turned sectors of M50 add no one-loop vacuum energy  (report core-zero.md)

The four pieces (sign s, third w) unfold to ONE block, w in time and s in time, over the domain of Gamma0(6):
    I_turned = (2/3) x (-1) x int_{Gamma0(6)} d^2tau tau2^-3 F(tau) conj(G(tau)),    V = -(1/2)(2 pi)^-4 I   (sign: G counts fermions as +)
    F = theta_E8 theta_E8 / eta^18 x (eta(tau)/eta(3 tau))^3  = q^-1 + ...   left side, depends on the shift
    G = eta1^2 eta6^3 / (eta2 eta3^6) = 1 + ...                              right side, always the same
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_zero.py [forms|zero|classes|ladder|all]
"""
import itertools
import math
import sys
from fractions import Fraction as Q

import numpy as np

UNIT = -.5 / (2 * np.pi)**4
D6 = (1, 2, 3, 6)
G = {1: 2, 2: -1, 3: -6, 6: 3}


def al(r, e):
    """eta quotient after the Atkin-Lehner exchange W_e of level 6: delta -> delta * e"""
    return {d * e // math.gcd(d, e)**2: x for d, x in r.items()}


PINF, P0, PH = al(G, 2), al(G, 3), al(G, 6)          # one simple pole at i oo, at 0, at 1/2; G has it at 1/3
CUSP = {"unturned, sign in time (oo)": 6, "turned and sign (0)": 1, "turned, no sign (1/2)": 2, "sign only (1/3)": 3}


def order(r, c):
    """order of the eta quotient at the cusp 1/c in its own width"""
    return sum(Q(math.gcd(c, d)**2 * x, d) for d, x in r.items()) * Q(6, math.gcd(c, 6 // c) * c * 24)


def eta(t):
    """eta for an array of points of the upper half plane, by reduction"""
    t = np.array(t, complex)
    ph = np.ones(t.shape, complex)
    for _ in range(60):
        n = np.round(t.real)
        t = t - n
        ph = ph * np.exp(1j * np.pi * n / 12)
        k = np.abs(t) < .9999
        if not k.any():
            break
        ph[k] /= np.sqrt(-1j * t[k])
        t[k] = -1 / t[k]
    q = np.exp(2j * np.pi * t)
    s = 1 + sum((-1)**k * (q**(k * (3 * k - 1) // 2) + q**(k * (3 * k + 1) // 2)) for k in range(1, 8))
    return ph * np.exp(1j * np.pi * t / 12) * s


def quot(r, t):
    out = 1
    for d, x in r.items():
        out = out * eta(d * t)**x
    return out


def cosets():
    out = []
    for c, d in itertools.product(range(7), range(-6, 7)):
        if math.gcd(c, d) == 1 and (c or d > 0) and all((c * y - d * x) % 6 for x, y in out):
            out.append((c, d))
    out2 = []
    for c, d in out:
        a, b = next((a, b) for a in range(-9, 10) for b in range(-9, 10) if a * d - b * c == 1)
        out2.append((a, b, c, d))
    assert len(out2) == 12
    return out2


COS = cosets()


def block(f, t):
    """sum over the 12 copies of the ordinary domain of f(tau) conj(G(tau)) / tau2, for a list of functions f"""
    out = np.zeros((len(f), *np.shape(t)), complex)
    for a, b, c, d in COS:
        s = (a * t + b) / (c * t + d)
        g = np.conj(quot(G, s)) / s.imag
        for i, h in enumerate(f):
            out[i] += h(s) * g
    return out


def integral(f, const, n=40, top=9.):
    """over the ordinary domain, tau1 first; const = matched constant term of each function"""
    x, w = np.polynomial.legendre.leggauss(n)
    t1 = x / 2
    lo = np.sqrt(1 - t1**2)
    t2 = lo[:, None] + (x[None] + 1) / 2 * (1 - lo[:, None])
    cap = np.einsum("i,ij,kij->k", w / 2, w / 2 * (1 - lo[:, None]) / t2**2, block(f, t1[:, None] + 1j * t2))
    line = np.arange(64) / 64
    const = np.asarray(const, float)
    tail = np.zeros(len(f), complex)
    for lo_, hi in ((1, 1.6), (1.6, 2.6), (2.6, 4.)):
        y = lo_ + (x + 1) / 2 * (hi - lo_)
        m = block(f, line[:, None] + 1j * y[None]).mean(1) * y
        tail += ((m - const[:, None]) / y**3 * w / 2 * (hi - lo_)).sum(1)
    # beyond 4: one more level, exp(-4 pi y/6) and exp(-4 pi y/3), fitted
    y = np.linspace(2.6, 4., 8)
    m = (block(f, line[:, None] + 1j * y[None]).mean(1) * y).real - const[:, None]
    A = np.stack([np.exp(-4 * np.pi * k * y / 6) for k in (1, 2, 3, 4)], 1)
    c = np.linalg.lstsq(A, m.T, rcond=None)[0]
    z = np.linspace(4, 16, 4001)
    B = np.stack([np.exp(-4 * np.pi * k * z / 6) for k in (1, 2, 3, 4)], 1) / z[:, None]**3
    far = np.trapezoid(B, z, axis=0) @ c
    return (cap + tail + far + const / 2)


def constant(f):
    line = np.arange(64) / 64
    y = np.linspace(2.4, 4., 9)
    m = (block(f, line[:, None] + 1j * y[None]).mean(1) * y).real
    A = np.stack([np.exp(-4 * np.pi * k * y / 6) for k in range(5)], 1)
    return np.linalg.lstsq(A, m.T, rcond=None)[0][0]


def forms():
    for nm, r in (("F0", PINF), ("G", G), ("P0", P0), ("P1/2", PH)):
        print(nm, r, "weight", Q(sum(r.values()), 2), {k: str(order(r, c)) for k, c in CUSP.items()})
    import core_m50 as M
    import core_m50_energy as E
    t = np.array([.13 + .81j, -.31 + 1.2j, .4 + .55j])
    f = left(M.V)(t)
    print("M50 left block / F0:", np.round(f / quot(PINF, t), 12))
    # right block of core_m50_energy: a = 0, b = 1 (sign and third in time)
    r = np.conj(E.fermions(t, 0, 1)) / eta(t)**4 / eta(t)**2 * (eta(t) / eta(3 * t))**3
    print("right block / G:", np.round(r / quot(G, t), 12))
    W = lambda z: (2 * z - 1) / (6 * z - 2)  # noqa: E731
    u = quot(PINF, W(t)) * (6 * t - 2) / quot(G, t)
    v = quot(G, W(t)) * (6 * t - 2) / quot(PINF, t)
    print("F0(W t)(6t - 2)/G(t) =", np.round(u, 12), " G(W t)(6t - 2)/F0(t) =", np.round(v, 12), " product / det =", np.round(u * v / 2, 12))


def zero():
    f = [lambda t: quot(PINF, t), lambda t: quot(P0, t), lambda t: quot(PH, t)]
    c = constant(f)
    print("constant terms", np.round(c, 6))
    for n in (30, 44):
        z = integral(f, np.round(c), n)
        print(n, "nodes: L(F0), L(P0), L(P1/2) =", z)
    print("M50: V_turned / M_s^4 =", z[0].real * -2 / 3 * UNIT)


def left(v):
    import core_m50_energy as E
    return lambda t: E.e8(t, v[0], 0, 1) * E.e8(t, v[1], 0, 1) / eta(t)**18 * (eta(t) / eta(3 * t))**3


def basis():
    h0 = {d: P0.get(d, 0) - G[d] for d in D6}
    hh = {d: PH.get(d, 0) - G[d] for d in D6}
    out = [lambda t: quot(PINF, t)]
    for j in range(4):
        out.append(lambda t, j=j: quot(P0, t) * quot(h0, t)**j)
    for j in range(2):
        out.append(lambda t, j=j: quot(PH, t) * quot(hh, t)**j)
    return out


def classes():
    """all 705 classes of V + A: F = F0 + poles in the turned sectors, V_turned from the coefficients"""
    import core_m50 as M
    B = basis()
    c = np.round(constant(B))
    L = integral(B, c, 44).real
    print("basis: F0; pole of order 1..4 at 0 (left energy -1/6 .. -2/3, sector 1); order 1, 2 at 1/2 (-1/3, -2/3, sector 2)")
    print("constants", c, "\nL", np.round(L, 6))
    t = np.array([.11 + .6j, .23 + .7j, -.37 + .5j, .45 + .62j, -.2 + .55j, .05 + .8j, .31 + .45j, -.44 + .75j, .17 + .5j, -.09 + .48j])
    A = np.stack([b(t) for b in B], 1)
    A2 = np.r_[A.real, A.imag]
    orb, prs = M.lines()
    seen, worst = {}, 0
    for i, j in prs:
        v = M.V + np.array([orb[i][0], orb[j][0]]) / 3
        f = left(v)(t)
        x, *_ = np.linalg.lstsq(A2, np.r_[f.real, f.imag], rcond=None)
        worst = max(worst, np.abs(A @ x - f).max() / np.abs(f).max(), abs(x[0] - 1), np.abs(x - np.round(x)).max())
        fl = tuple(str(Q(z).limit_denominator(6)) for z in M.floors([v]).values())
        k = (fl, tuple(np.round(x[1:]).astype(int).tolist()))
        seen[k] = seen.get(k, 0) + 1
    print("largest misfit (fit, leading 1, whole poles)", worst)
    zeros = 0
    for (fl, x), n in sorted(seen.items()):
        V = float(np.dot(x, L[1:])) * -2 / 3 * UNIT
        if fl[0][0] == "-" or fl[1][0] == "-":
            zeros += n * (abs(V) < 1e-8)
        print(f"floors {fl}: poles {x}: {n} classes, constant {-2 / 3 * (240 + np.dot(x, c[1:])):.0f}, V_turned / M_s^4 = {V:+.6f}")
    print("classes with a turned sector below zero and V_turned = 0:", zeros)


def psi(n):
    """number of ways to close the torus kept apart by an operation of order n: n x product of (1 + 1/p)"""
    out = Q(n)
    for p in range(2, n + 1):
        if n % p == 0 and all(p % d for d in range(2, p)):
            out *= 1 + Q(1, p)
    return int(out)


def ladder():
    print("largest D with no class of the operation below zero on the left: D - 2 <= 24/psi(N)")
    for n in (1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 14):
        print(f"  order {n}: psi {psi(n)}, D - 2 <= {Q(24, psi(n))}")
    # step 2: SO(16) x SO(16) in D = 10, weight -4, level 2
    F = {1: 8, 2: -16}
    H = {1: -16, 2: 8}
    t = np.array([.13 + .81j, -.31 + 1.2j])
    W = lambda z: (z - 1) / (2 * z - 1)  # noqa: E731
    W2 = lambda z: -1 / (2 * z)  # noqa: E731
    assert np.allclose(quot(F, W(t)), quot(F, t) * (2 * t - 1)**-4.)                       # level 2
    u = quot(F, W2(t)) * (2 * t)**4 / quot(H, t)
    v = quot(H, W2(t)) * (2 * t)**4 / quot(F, t)
    print("D = 10: product of the two exchange factors / det^4 =", np.round(u * v / 2**4, 10), "(+1: no zero; D = 4 gives -1)")
    x, w = np.polynomial.legendre.leggauss(40)
    z = lambda t: sum(quot(F, s) * np.conj(quot(H, s)) * s.imag**-4. for s in (t, -1 / t, -1 / (t + 1)))  # noqa: E731
    t1 = x / 2
    lo = np.sqrt(1 - t1**2)
    t2 = lo[:, None] + (x[None] + 1) / 2 * (1 - lo[:, None])
    I = np.einsum("i,ij,ij->", w / 2, w / 2 * (1 - lo[:, None]) / t2**2, z(t1[:, None] + 1j * t2))
    line = np.arange(48) / 48
    for a, b in ((1, 1.6), (1.6, 2.6), (2.6, 4.)):
        y = a + (x + 1) / 2 * (b - a)
        I += (z(line[:, None] + 1j * y[None]).mean(0) / y**2 * w / 2 * (b - a)).sum()
    m = z(line + 4j).mean() * 4**4
    I += m / (5 * 4**5)
    I *= 16 / 2                                                                            # sixteen fermion states of the block, half of the sum
    print("D = 10: N_b - N_f =", round(float((m * 8).real), 3), " integral", np.round(I, 6), " V / M_s^10 =", -.5 * (2 * np.pi)**-10. * I.real)


if __name__ == "__main__":
    w = sys.argv[1:] or ["all"]
    for k in ("forms", "zero", "classes", "ladder"):
        if k in w or "all" in w:
            print("==", k, flush=True)
            globals()[k]()
