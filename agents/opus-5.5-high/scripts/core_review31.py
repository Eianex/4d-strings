"""core-review31: small checks of 'the antiparticle from one real pole'.

1. Kinematics: X1 W1 W4 -> W2 W3 + X(q) and Y(-q) + X1 W1 W4 -> W2 W3 both exist with
   real momenta (same particles in and out), for massless and for massive X.
2. Spin: the fermion residue (qslash + M) P, read on one side, at q and at -q.
   What leaves at q and what enters at -q must have opposite transverse turns.
3. The outer p+ of the light-cone version never circle zero when only k+ turns.
4. The two joinings coincide next to A and B' only if k+ = 0.
"""
from itertools import product

import numpy as np
import sympy as sp

rng = np.random.default_rng(31)


def boost(p, v):
    """Boost p (energy first) from the rest frame of v to the frame where v moves."""
    m = np.sqrt(v[0] ** 2 - v[1:] @ v[1:])
    e = (v[0] * p[0] + v[1:] @ p[1:]) / m
    return np.concatenate([[e], p[1:] + v[1:] * (p[0] + e) / (v[0] + m)])


def pair(total, m1, m2):
    """Two on-shell momenta of masses m1, m2 with the given timelike sum."""
    s = total[0] ** 2 - total[1:] @ total[1:]
    assert s > (m1 + m2) ** 2
    k = np.sqrt((s - (m1 + m2) ** 2) * (s - (m1 - m2) ** 2) / (4 * s))
    n = rng.normal(size=len(total) - 1)
    n *= k / np.linalg.norm(n)
    return [boost(np.concatenate([[np.sqrt(m * m + k * k)], sg * n]), total)
            for m, sg in ((m1, 1), (m2, -1))]


def shell(m, d, scale):
    v = rng.normal(size=d - 1) * scale
    return np.concatenate([[np.sqrt(m * m + v @ v)], v])


def kinematics(d, m):
    out = []
    for sign in (1, -1):
        for _ in range(1000):
            q = sign * shell(m, d, 0.5)
            ins = [shell(m, d, 3), shell(0, d, 3), shell(0, d, 3)]
            rest = sum(ins) - q
            if rest[0] > 0 and rest[0] ** 2 - rest[1:] @ rest[1:] > 0:
                outs = pair(rest, 0, 0)
                break
        else:
            raise AssertionError("no point found")
        assert np.allclose(sum(ins) - sum(outs), q) and min(p[0] for p in ins + outs) > 0
        assert abs(q[0] ** 2 - q[1:] @ q[1:] - m * m) < 1e-9
        out.append(q[0])
    return out


def gammas(d):
    """Hermitian Euclidean gammas of even d; index 0 is time (g0 = gamma_0)."""
    s = [np.array(a, complex) for a in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
    g = []
    for j in range(d // 2):
        for a in s[:2]:
            m = np.eye(1)
            for i in range(d // 2):
                m = np.kron(m, s[2] if i < j else a if i == j else np.eye(2))
            g.append(m)
    return g


def turns(mat, spins):
    """Weights of the transverse turns on the image of a matrix that commutes with them."""
    u, sv, _ = np.linalg.svd(mat)
    u = u[:, sv > 1e-9]
    mix = sum(3 ** i * s for i, s in enumerate(spins))
    _, vec = np.linalg.eigh(u.conj().T @ mix @ u)
    vec = u @ vec
    return sorted(tuple(int(round(2 * (v.conj() @ s @ v).real)) for s in spins) for v in vec.T)


def spin(d, massive):
    g = gammas(d)
    g0, gz, tr = g[0], 1j * g[1], g[2:]          # g0^2 = 1, gz^2 = -1
    spins = [0.5j * tr[2 * i] @ tr[2 * i + 1] * -1 for i in range(d // 2 - 1)]
    chi = np.eye(1)
    for _ in range(d // 2):
        chi = np.kron(chi, np.diag([1, -1]))
    one = np.eye(len(g0))
    proj = one if massive else (one + chi) / 2
    e, pz, m = (1.25, 0.75, 1.0) if massive else (1.0, 1.0, 0.0)
    boostk = 0.5 * g0 @ gz                        # generator of the boost along the flight
    val, vec = np.linalg.eig(boostk)
    lam = vec @ np.diag(np.exp(1j * np.pi * val)) @ np.linalg.inv(vec)
    res = {}
    for sg in (1, -1):
        res[sg] = (sg * (e * g0 - pz * gz) + m * one) @ proj
    if massive:
        turned = lam @ (res[1]) @ np.linalg.inv(lam)
        assert np.allclose(turned, res[-1])        # the complex boost takes q to -q
    # The image carries the turns of the leaving X at q; at -q, minus those of the entering Y.
    x = turns(res[1], spins)
    y = sorted(tuple(-t for t in w) for w in turns(res[-1], spins))
    return x, y


def main():
    for d, m in product((4, 10), (0.0, 1.0)):
        a, b = kinematics(d, m)
        print(f"D = {d}, M = {m}: real points with q0 = {a:+.2f} and {b:+.2f}")
    for d in (4, 6, 8, 10):
        x, y = spin(d, False)
        assert len(x) == len(y) == 2 ** (d // 2 - 2)
        assert y == sorted(tuple(-t for t in w) for w in x)
        xm, ym = spin(d, True)
        assert len(xm) == len(ym) == 2 ** (d // 2 - 1) and xm == ym
        print(f"D = {d}: {len(x)} states, Y turns {'like X' if x == y else 'opposite to X'}; "
              f"massive: {len(xm)}, same set")
    th = np.linspace(0, np.pi, 2001)
    k = 0.7 * np.exp(1j * th)
    for v in (1.0 + 0 * k, 1.0 - k, 0.9 + 0 * k, 0.9 + k):
        assert v.real.min() > 0
    print("outer p+ keep a positive real part along the half turn of k+")
    z, x, a, b, c = sp.symbols("z x a b c")      # A at 0, B' at x, B at 1, A' at infinity
    num = a * (z - x) * (z - 1) + b * z * (z - 1) + c * z * (z - x)
    disc = sp.factor(sp.discriminant(num, z).subs(x, 0))
    assert sp.simplify(disc - (a + b) ** 2) == 0
    print("double joining at x = 0:", disc, "with k+ = a + b")


if __name__ == "__main__":
    main()
