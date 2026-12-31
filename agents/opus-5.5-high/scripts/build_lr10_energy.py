# ruff: noqa: E501, E741
r"""One-loop vacuum energy of the strings of build_nosusytop.NoSusy (order-three turns t, w and s = (-1)^F exp 2 pi i d.p on E8 + E8 + E6* against the E6 torus; report build-lr10.md)

Z(tau) = 1/18 sum over g, h of  c[g, h] x left lattice sum / eta^24 x conj(right fermions x three planes / eta^4) x tau_2^-1 ...;   V = -(1/2)(2 pi)^-4 int_F d^2tau / tau_2^3 Z   in units of M_s^4 (as in core_m50_energy).
The traces with g = 1 are exact.  The constants c of all the other pairs follow from tau -> tau + 1 and tau -> -1/tau; that they exist and agree is the control.
The two disconnected orbits (t, w), (t, w^-1), without and with s, get the phases that reproduce the massless count of NoSusy.
"""
import collections
import functools
import itertools

import numpy as np

FT, FW = np.array([0, 1, 1, -2]), np.array([0, 0, 1, -1])                    # thirds
UNIT = -.5 / (2 * np.pi)**4
G = list(itertools.product(range(3), range(3), range(2)))
e = lambda x: np.exp(2j * np.pi * np.asarray(x))                              # noqa: E731


def eta(t):
    return e(t / 24) * np.prod([1 - e(n * t) for n in range(1, 30)], 0)


@functools.lru_cache(None)
def shells(six, v, norm):
    from build_nosusytop import block
    P, c = block(v, six, 36 * norm)
    return P, c, (P * P).sum(1)


class Energy:
    def __init__(self, st):
        self.st = st
        self.v = {g: [2 * (g[0] * st.V1[b] + g[1] * st.V2[b]) + 9 * g[2] * st.d[b] for b in range(3)] for g in G}     # units 1/36
        self.f = {g: g[0] * FT + g[1] * FW for g in G}
        self.hist = {}
        self.n = 2 * (22 + len(st.roots)) + 4 + 2 * int(st.b.m.sum()) - 2 * int(st.f.m.sum())      # massless bosons minus fermions, counted by NoSusy
        self.right_lattices()

    def right_lattices(self):
        P, c, n = shells(True, (0,) * 8, 7)
        self.e6 = [collections.Counter((n[c == j] / 108**2).round(6).tolist()) for j in range(3)]
        r1, r2 = np.array([2**.5, 0]), np.array([-.5**.5, 1.5**.5])
        w = (2 * r1 + r2) / 3
        g = np.array([a * r1 + b * r2 for a in range(-8, 9) for b in range(-8, 9)])
        self.a2 = [collections.Counter(x for x in ((g + l * w)**2).sum(1).round(6).tolist() if x < 14) for l in range(3)]

    def left(self, g, h, js, t):
        """[sum over the class j of exp 2 pi i (P.V_h - V_g.V_h / 2) q^(P^2/2)] for j in js"""
        out = []
        for b in range(3):
            key = g, h, b
            if key not in self.hist:
                P, c, n = shells(b == 2, tuple(self.v[g][b].tolist()), 8 if b < 2 else 7)
                ph = e((P @ self.v[h][b]) / 3888 - (self.v[g][b] @ self.v[h][b]) / 2592)
                H = []
                for j in range(3) if b == 2 else (0,):
                    u, i = np.unique(n[c == j], return_inverse=True)
                    H.append((u / 108**2 / 2, np.bincount(i, ph[c == j].real, len(u)) + 1j * np.bincount(i, ph[c == j].imag, len(u))))
                self.hist[key] = H
            out.append([a @ e(np.multiply.outer(u, t)) for u, a in self.hist[key]])
        return [out[0][0] * out[1][0] * out[2][j] for j in js]

    def fermions(self, g, h, t):
        """complex conjugate of the right side: classes V, S without s (V - S, or V + S with s in h); O, C with s in g"""
        a, b = self.f[g] / 3, self.f[h] / 3
        x = np.arange(-6, 7)
        out = 0
        for spin in (0, 1):
            for proj in (0, 1):
                z = 1
                for i in range(4):
                    r = x - round(a[i]) + spin / 2 + a[i]
                    n = r - a[i] - spin / 2                                    # integer part of the vector of the class
                    z = z * (np.exp(2j * np.pi * r * b[i] - 1j * np.pi * a[i] * b[i] + 1j * np.pi * proj * n) @ e(np.multiply.outer(r * r / 2, t)))
                # V: odd; O: even; S: sum r even (integers sum even, 4 halves = 2); C: odd
                odd = (1 if spin == 0 else 0) if g[2] == 0 else (0 if spin == 0 else 1)
                sg = 1 if spin == 0 else (-1 if h[2] == 0 else 1)
                out = out + sg * z * (-1)**(odd * proj) / 2
        return out

    def plane(self, a, b, t):
        """eta / theta with characteristics (turn a in space, b in time)"""
        n = np.arange(-7, 8) - round(a) + .5 + a
        return eta(t) / (np.exp(2j * np.pi * n * (b + .5) - 1j * np.pi * a * b) @ e(np.multiply.outer(n * n / 2, t)))

    def W(self, g, h, t):
        """one pair without its constant c"""
        t = np.asarray(t, complex)
        R = self.fermions(g, h, t) / eta(t)**6                                # four fermion pairs and the two transverse directions
        fg, fh = self.f[g] / 3, self.f[h] / 3
        still = [i for i in (1, 2, 3) if g and abs(fg[i] - round(fg[i])) < 1e-9 and abs(fh[i] - round(fh[i])) < 1e-9]
        for i in (1, 2, 3):
            if i not in still:
                R = R * self.plane(fg[i], fh[i], t)
        g3, h3 = g[:2], h[:2]
        sp = lambda N: sum(m * e(n / 2 * t) for n, m in N.items())            # noqa: E731
        if len(still) == 3:
            th = self.left(g, h, (0, 1, 2), t)
            L = sum(x * np.conj(sp(self.e6[j]) / eta(t)**6) for j, x in enumerate(th))
        elif len(still) == 1:
            if g3 == (0, 0):
                L = 3 * self.left(g, h, (0,), t)[0] * np.conj(sp(self.a2[0]) / eta(t)**2)
            else:
                k = next(k for k in range(3) if tuple(k * x % 3 for x in g3) == h3)
                th = self.left(g, h, (0, 1, 2), t)
                L = sum(e(2 / 3 * k * (j > 0)) * x for j, x in enumerate(th)) * np.conj(sum(e(k / 3 * (l > 0)) * sp(self.a2[l]) for l in range(3)) / eta(t)**2)
        else:
            free = lambda x: all(abs(y - round(y)) > 1e-9 for y in x[1:])     # noqa: E731
            if g3 == (0, 0):
                L = 27**.5 * self.left(g, h, (0,), t)[0]
            else:
                k = next((k for k in range(3) if tuple(k * x % 3 for x in g3) == h3), None)
                if k is None and free(fg):
                    L = 3 * self.left(g, h, (0,), t)[0]
                else:
                    m = 3 if k is not None else 3**.5
                    if k is None:                                             # h = t^m g^k
                        k = next(k for k in range(3) if free(np.array([0, *(h3[0] * FT[1:] + h3[1] * FW[1:] - k * (g3[0] * FT[1:] + g3[1] * FW[1:]))]) / 3))
                    L = m * sum(e(2 / 3 * k * (j > 0)) * x for j, x in enumerate(self.left(g, h, (0, 1, 2), t)))
        return L / eta(t)**24 * np.conj(R)

    def constants(self, reps, t0=0.23 + 1.07j):
        """c[g, h] from c = 1 on (1, h) and the given phases on the disconnected orbits; Z x tau_2^1 invariant: |eta|^-4 carries it"""
        add = lambda g, h: ((g[0] + h[0]) % 3, (g[1] + h[1]) % 3, (g[2] + h[2]) % 2)            # noqa: E731
        inv = lambda g: (-g[0] % 3, -g[1] % 3, g[2])                          # noqa: E731
        T = [(a, b, complex(self.W(a, b, np.array([t0 + 1]))[0]) / complex(self.W(a, add(a, b), np.array([t0]))[0])) if abs(self.W(a, add(a, b), np.array([t0]))[0]) > 1e-9 else (a, b, None) for a in G for b in G]
        S = [(a, b, complex(self.W(a, b, np.array([-1 / t0]))[0]) / complex(self.W(b, inv(a), np.array([t0]))[0]) * abs(t0)**2) if abs(self.W(b, inv(a), np.array([t0]))[0]) > 1e-9 else (a, b, None) for a in G for b in G]
        def sign(h):                                                         # the trace over the oscillators of a turned plane is positive: 1 / (2 sin) with the sign taken out
            z = [np.conj(complex(self.plane(0, b / 3, np.array([5j]))[0])) for b in self.f[h][1:] if b % 3]
            return complex(np.prod([abs(x) / x for x in z])) if z else 1.
        c = {(G[0], h): sign(h) for h in G if h[2]} | dict(reps)             # pairs without s cancel (superpartners) and are left out
        todo, bad, zero = list(c), 0., 0
        nT, nS = {(a, b): x for a, b, x in T}, {(a, b): x for a, b, x in S}
        while todo:
            a, b = todo.pop()
            for to, x in (((a, add(a, b)), nT[a, b]), ((b, inv(a)), nS[a, b])):
                if x is None:
                    zero += 1
                    continue
                y = c[a, b] * x
                if to in c:
                    bad = max(bad, abs(c[to] - y))
                else:
                    c[to] = y
                    todo.append(to)
        self.c, self.bad, self.missing = c, bad, [(a, b) for a in G for b in G if (a, b) not in c]
        return bad

    def Z(self, t):
        t = np.asarray(t, complex)
        return sum(c * self.W(a, b, t) for (a, b), c in self.c.items()) / 18

    def low(self, y=3.):
        """constant and tachyonic part of int d tau_1 Z at large tau_2:  N_b - N_f"""
        x = np.arange(36) / 36 - .5
        return [complex(self.Z(x + 1j * y).mean()) for y in (y, y + 1)]

    def value(self, n1=8, n2=18, top=3.5):
        """(V, massless part of it)"""
        x, wx = np.polynomial.legendre.leggauss(n1)
        u, wu = np.polynomial.legendre.leggauss(n2)
        x, wx = x / 4 + .25, wx / 4
        lo = np.sqrt(1 - x**2)
        I = 0
        for X, w, y0 in zip(x, wx, lo, strict=True):
            y = (top - y0) / 2 * u + (top + y0) / 2
            I += 2 * w * (self.Z(X + 1j * y).real * wu / y**3).sum() * (top - y0) / 2
        n = self.n
        return UNIT * (I + n / 2 / top**2), UNIT * n * np.arctanh(.5)
