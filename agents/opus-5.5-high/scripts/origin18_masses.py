# ruff: noqa: E501, E741
r"""One-loop masses of every massless scalar of the two D = 8 strings with one right plane turned by 120 degrees and no tachyon  (task origin-18).

Both are read from a Niemeier lattice M that contains K = A2^3 (origin9_eight.py): left momenta = M projected away from K, and the class c = (c1, c2, c3) of K*/K fixes the three
right letters x_a = sqrt3 (n_a + c_a/3) (NS) or sqrt3 (n_a + 1/2 + c_a/3) (R).  M = A2^12 (Golay code): SU(3)^9.  M = A8^3 with K inside one A8: SU(9)^2 x U(1)^2.
Scalars: p^2 = 2, right part (e1, e2, e3)/sqrt3 with four sign patterns up to the conjugate.  Vertex in the picture 0: each letter in turn goes from e/sqrt3 to -2 e/sqrt3.
    F(z) = tau2^-3 |eta|^-.. |theta1'/theta1(z)|^4 sum_c L_c(z q) conj R_c(z w),   m^2 = -(3/(4 pi^4)) int d^2tau/tau2^2 tau2 int d^2z F,
units g_a^2 M_s^6/(48 pi^2)/(2 pi)^4: the D = 4 formula of nosusy_z3_masses.py with tau2^-(D-2)/2 from the momenta of the loop.
Run: python FILE [check | masses | lemma]
"""
import itertools
import sys

import e6_vacuum_energy as ve
import e6_z6i_masses as ms
import numpy as np
from e6_z6i_twopoint import th1x
from nosusy_z3_masses import FAC, plane, theta1
from nosusy_z3_model import AL, WL
from origin13_eight import golay

PI = np.pi
F3 = list(itertools.product(range(3), repeat=3))
SIGNS = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]


def right(e, z, tau, plain=False):
    """{c: R_c(z)}, mean over the three lifted letters of the pattern e (e = None: vacuum; plain: source e/sqrt3 itself, for the current)."""
    t0 = np.zeros(1, complex)
    st = [th1x(h, s, t0, tau, 0, 0)[0]**3 for h, s in ((0, 1), (0, -1), (.5, 1))]          # six transverse fermions
    val = {}
    for c in range(3):
        sh = (0, 1 / 3, -1 / 3)[c]
        for m in (0, 1, -1, 2, -2):
            val[c, m] = [th1x(h, s, m * z, 3 * tau, sh, 0) * (-1 if s < 0 and c else 1) for h, s in ((0, 1), (0, -1), (.5, 1))]
    out = {}
    for c in F3:
        r = 0
        for a in range(3) if e and not plain else (None,):
            m = [0, 0, 0] if e is None else [-2 * e[j] if j == a else e[j] for j in range(3)]
            for k, w in enumerate((.5, -.5, -.5)):
                r = r + w * st[k] * val[c[0], m[0]][k] * val[c[1], m[1]][k] * val[c[2], m[2]][k] / (3 if e and not plain else 1)
        out[c] = r
    return out


class Golay:
    """SU(3)^9: left momenta = nine A2 planes glued by the words of the ternary Golay code."""
    name = "SU(3)^9"

    def __init__(self):
        W = np.array(golay()[1]) % 3
        assert W.shape == (729, 12) and min((w != 0).sum() for w in W if w.any()) == 6
        k = next(k for k in itertools.combinations(range(12), 3))
        self.W = np.c_[W[:, k], np.delete(W, k, 1)]
        self.scalars = []
        for e in SIGNS:
            for w in self.W:
                if tuple(w[:3]) == tuple(x % 3 for x in e) and (w != 0).sum() == 6:
                    self.scalars.append((e, np.concatenate([(0, 1, -1)[x] * WL for x in w[3:]]), "x".join("3" if x == 1 else "3b" for x in w[3:] if x), 27))

    def left(self, q, z, tau):
        t = [plane(AL, WL, z[:, None] * q[3 * j:3 * j + 3], tau, np.zeros(3), np.zeros(3)) for j in range(9)]
        out = dict.fromkeys(F3, 0)
        for w in self.W:
            p = 1
            for j in range(9):
                p = p * t[j][w[3 + j]]
            out[tuple(w[:3])] = out[tuple(w[:3])] + p
        return out


class A8:
    """SU(9)^2 x U(1)^2: M = A8^3 with glue <(1,1,4), (1,4,1), (4,1,1)>, K = A2^3 in the third A8; vectors as integers minus the mean, 27 coordinates."""
    name = "SU(9)^2 x U(1)^2"

    def __init__(self):
        g = {tuple((a * np.array([1, 1, 4]) + b * np.array([1, 4, 1]) + c * np.array([4, 1, 1])) % 9) for a in range(9) for b in range(9) for c in range(9)}
        assert len(g) == 27
        self.glue = g
        s = []
        w3 = np.r_[np.ones(3), np.zeros(6)] - 1 / 3
        w1 = np.r_[1, np.zeros(8)] - 1 / 9
        o = np.zeros(9)
        s += [((1, 1, 1), np.r_[-w3, o, o], "(84,1)", 84), ((1, 1, 1), np.r_[o, -w3, o], "(1,84)", 84)]
        # third A8: vectors of norm 4 or class 3, 1 with every A2 part a minimal weight
        for third in itertools.product(range(-2, 3), repeat=3):                    # n = content of each block of three: 1 -> 3, 2 or -1 -> 3b
            for k1, k2, k3 in g:
                for d1, d2, x1, x2 in ((1, 1, w1, w1), (8, 8, -w1, -w1), (1, 8, w1, -w1), (8, 1, -w1, w1), (0, 0, o, o)):
                    if (k1, k2) != (d1, d2) or sum(third) % 9 != k3:
                        continue
                    u = np.repeat([t / 3 for t in third], 3) - sum(third) / 9          # K part removed: the block mean stays
                    q = np.r_[x1, x2, u]
                    if abs(q @ q - 2) > 1e-9 or any(t % 3 == 0 for t in third):
                        continue
                    e = tuple(1 if t % 3 == 1 else -1 for t in third)
                    if e in SIGNS:
                        s.append((e, q, "(" + ",".join({1: "9", 8: "9b", 0: "1"}[d] for d in (d1, d2)) + ")", 81 if d1 else 1))
        seen = {}
        for x in s:
            seen.setdefault(tuple(np.round(x[1], 6) + 0.), x)
        self.scalars = list(seen.values())

    def left(self, q, z, tau, n=36):
        """theta of A8[k] by a discrete Fourier sum over a common phase; the third one by blocks (content t = class of A2 mod 3)."""
        al = np.arange(n) / n

        def fam(src, blocks):
            """{content: sum over integers of each block with this content}."""
            f = 1
            for j in range(src.shape[1]):
                f = f * th1x(0, 1, src[:, j:j + 1] + al, tau, 0, 0)
            f = np.fft.fft(f, axis=1) / n                                          # content t -> column t mod n
            return f
        a = []
        for i in range(2):
            src = z[:, None] * (q[9 * i:9 * i + 9] - q[9 * i:9 * i + 9].mean())
            f = fam(src, 1)
            a.append([sum(f[:, t % n] * np.exp(-1j * PI * tau * t * t / 9) for t in (k,)) for k in (0, 1, 2, 3, 4, -4, -3, -2, -1)])
        out = dict.fromkeys(F3, 0)
        u = q[18:].reshape(3, 3).mean(1)
        m = np.arange(-9, 10)
        for t in itertools.product(m, repeat=3):                                   # K part of the third A8 carried by the right side: only the U(1)^2 part here
            tot = sum(t)
            v = np.array(t) / 3 - tot / 9
            nn = 3 * v @ v
            if nn * PI * tau.imag > 60 or not (-4 <= tot <= 4):
                continue
            c = tuple(x % 3 for x in t)
            w = np.exp(1j * PI * tau * nn + 2j * PI * z * 3 * (v @ u))
            for k1, k2, k3 in self.glue:
                if (tot - k3) % 9 == 0:
                    out[c] = out[c] + a[0][k1] * a[1][k2] * w
        return out


def etas(tau):
    e = complex(np.asarray(ve.eta(tau)).ravel()[0])
    return 1 / (e**24 * np.conj(e)**12 * tau.imag**3)


def func(S, sc, z, tau):
    z = np.asarray(z, complex)
    out = []
    for e, q, *_ in sc:
        L, R = S.left(q, z, tau), right(e, z, tau)
        out.append(sum(L[c] * np.conj(R[c]) for c in F3))
    return np.array(out).T * etas(tau) / np.abs(theta1(z, tau))[:, None]**4


def current(S, sc, tau, h=2e-3):
    """<(-1)^F (lambda_L.q)(lambda_R.R)> for each scalar (q, R), with the factor tau2 and the measure of nosusy_z3_masses.current."""
    out = []
    for e, q, *_ in sc:
        z = np.array([h, -h], complex)
        L, R = S.left(q, z, tau), right(e, z[:1], tau, plain=True)
        v = sum(L[c] * np.conj(R[c]) for c in F3)
        out.append(((v[0] - v[1]) * etas(tau)).real * tau.imag / (2 * h * h * (2 * PI)**2))
    return np.array(out)


def vacuum(S, tau):
    z = np.zeros(1, complex)
    L, R = S.left(np.zeros(27), z, tau), right(None, z, tau)
    return (sum(L[c] * np.conj(R[c]) for c in F3) * etas(tau))[0] * tau.imag**3


if __name__ == "__main__":
    for S in (Golay(), A8()):
        sc = S.scalars
        print(S.name, "scalar multiplets", [(x[0], x[2]) for x in sc], "complex scalars", sum(x[3] for x in sc), "norms", {round(float(x[1] @ x[1]), 6) for x in sc}, flush=True)
        if len(sys.argv) < 2 or sys.argv[1] == "check":
            z, t = np.array([.21 + .17j]), .13 + 1.07j
            print("  N_b - N_f", np.mean([vacuum(S, x / 16 + 3j) for x in range(16)]).round(4), "Z modular", vacuum(S, t).round(4), (vacuum(S, -1 / t) / abs(t)**-6).round(4))
            for x in (func(S, sc, z, t), func(S, sc, z + 1, t), func(S, sc, z + t, t), func(S, sc, -z, t), func(S, sc, z, t + 1), func(S, sc, -z / t, -1 / t) / abs(t)**4):
                print("  ", np.round(x[0][:5], 5))
        else:
            v, cur = [], []
            pick = [next(x for x in sc if x[0] == e) for e in SIGNS] if S.name == "SU(3)^9" else sc
            for x, y, _ in ms.nodes():
                chk, tau = [], complex(x, y)
                v.append(ms.zint(lambda z, tau=tau, S=S, pick=pick: func(S, pick, z, tau), tau, check=chk))
                cur.append(current(S, pick, tau))
                if "-v" in sys.argv:
                    print("  tau", np.round(tau, 3), "tau2 int F", v[-1].real.round(3).tolist(), "current", cur[-1].round(4).tolist(), "|z|^-4", abs(chk[0][0]).round(2).tolist()[:1], "|z|^-2", abs(chk[0][1]).max().round(6), flush=True)
            v, cur, nd = np.array(v), np.array(cur), ms.nodes()
            sm, err, pole = ms.integrate(v, nd)[0] * FAC, ms.spread(v, nd) * abs(FAC), ms.integrate(cur, nd)[0] * 3 / PI
            for x, a, b, c in zip(pick, sm, err, pole, strict=True):
                print("  ", x[2], x[0], "smooth", round(float(a), 3), "+-", round(float(b), 3), "pole", round(float(c), 3), "total", round(float(a + c), 3), "| by the lemma: smooth = pole / 2, total", round(float(1.5 * c), 2), flush=True)
