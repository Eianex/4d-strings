"""core-tremor: a position on a slope, exact control of the example that breaks (S').

One free position X with the energy density improved by a slope Q (all real):
    L_n = 1/2 sum :a_(n-m) a_m: + i lam n a_n,   L_0 = p^2/2 + N + lam^2/2,   lam = Q/sqrt(2)
and the real local field V_al = exp(2 al X), kap = sqrt(2) al on each side.
Checks, one side of the ring:
 1. L_n^dagger = L_-n and the Virasoro algebra closes with c = 1 + 12 lam^2 = 1 + 6 Q^2;
 2. [L_n, V(th)] = e^(i n th) (-i d/dth + n Delta) V, with Delta = al (Q - al);
 3. tremor of V(f) on a fixed piece of a ring of length l: slope of its logarithm in ln l
    against -4 al (Q - 2 al), and the same for the product of two.
No random numbers.  Seconds.
"""
from __future__ import annotations

import itertools

import numpy as np
import sympy as sp

LEVEL = 5


def partitions(n, top=None):
    top = n if top is None else top
    if n == 0:
        yield ()
        return
    for k in range(min(n, top), 0, -1):
        for rest in partitions(n - k, k):
            yield (k, *rest)


def act(n, state, p):
    """a_n on {partition: coefficient} (unnormalised basis of a_-k words)."""
    out = {}
    for part, x in state.items():
        if n == 0:
            out[part] = out.get(part, 0) + p * x
        elif n < 0:
            key = tuple(sorted((*part, -n), reverse=True))
            out[key] = out.get(key, 0) + x
        elif n in part:
            rest = list(part)
            rest.remove(n)
            key = tuple(rest)
            out[key] = out.get(key, 0) + n * part.count(n) * x
    return out


def add(a, b, x=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + x * v
    return out


def vir(n, state, p, lam):
    top = max((sum(k) for k in state), default=0) + abs(n) + 1
    out = {}
    for m in range(-top, top + 1):
        i, j = sorted((n - m, m))  # raising first on the left
        out = add(out, act(i, act(j, state, p), p), sp.Rational(1, 2))
    if n:
        return add(out, act(n, state, p), sp.I * lam * n)
    return add(out, state, lam**2 / 2)


def clean(state):
    return {k: s for k, v in state.items() if (s := sp.expand(v)) != 0}


def check_algebra():
    p, lam = sp.symbols("p lam", real=True)
    c = 1 + 12 * lam**2
    bad = 0
    words = [w for n in range(3) for w in partitions(n)]
    for m, n in itertools.product(range(-3, 4), repeat=2):
        for w in words:
            s = {w: sp.Integer(1)}
            lhs = add(vir(m, vir(n, s, p, lam), p, lam), vir(n, vir(m, s, p, lam), p, lam), -1)
            rhs = {k: (m - n) * v for k, v in vir(m + n, s, p, lam).items()}
            if m + n == 0:
                rhs = add(rhs, s, c * sp.Rational(m**3 - m, 12))
            bad += bool(clean(add(lhs, rhs, -1)))
    # L_n^dagger = L_-n in the oscillator norm
    norm = {w: sp.prod([k ** w.count(k) * sp.factorial(w.count(k)) for k in set(w)])
            for n in range(6) for w in partitions(n)}
    for n in range(1, 4):
        for low in words:
            up = vir(-n, {low: sp.Integer(1)}, p, lam)
            for high in partitions(sum(low) + n):
                left = up.get(high, 0) * norm[high]
                right = vir(n, {high: sp.Integer(1)}, p, lam).get(low, 0) * norm[low]
                bad += sp.expand(left - sp.conjugate(right)) != 0
    return bad


def check_field():
    """V on the ground state; as a real exponential it changes psi(p) into psi(p + i kap)."""
    p, lam, kap = sp.symbols("p lam kap", real=True)
    q = p + sp.I * kap
    delta = lam * kap - kap**2 / 2
    v = {}  # creation part of V at th = 0
    for n in range(LEVEL + 1):
        for w in partitions(n):
            x = sp.Integer(1)
            for k in set(w):
                x *= (-sp.I * kap / k) ** w.count(k) / sp.factorial(w.count(k))
            v[w] = x
    bad = 0
    for n in (1, 2, 3):
        # L_n kills the ground state for n > 0, so [L_n, V]|0> = L_n V|0>
        lhs = vir(n, v, p, lam)
        for level in range(LEVEL - n + 1):
            for w in partitions(level):
                turn = (p**2 - q**2) / 2 + level  # energy after minus energy before
                bad += sp.expand(lhs.get(w, 0) - (turn + n * delta) * v[w]) != 0
    return bad


def tremor(al, slope, ell, copies=1):
    """|V(f)|^2 (copies = 1) or |V(f1)V(f2)|^2 (copies = 2, frozen at four points)."""
    dim = 2 * al * (slope - al)  # total weight
    if copies == 1:
        n = 400
        x = (np.arange(n) + 0.5) / n - 0.5
        f = np.cos(np.pi * x) ** 2
        gap = np.abs(x[:, None] - (x[None, :] + 0.5 / n))
        kern = (2 * np.sin(np.pi * gap / ell)) ** (-4 * al**2)
        return ell ** (-2 * dim) * (f @ kern @ f) / n**2
    pts = np.array([0.0, 0.3, 0.55, 0.9])
    val = ell ** (-4 * dim)
    for i, j in itertools.combinations(range(4), 2):
        val *= (2 * np.sin(np.pi * abs(pts[i] - pts[j]) / ell)) ** (-4 * al**2)
    return val


def main():
    print("1. failures in the algebra with c = 1 + 6 Q^2 and in L_n^+ = L_-n:", check_algebra())
    print("2. failures in the weight Delta = al (Q - al):", check_field())
    slope = 0.8
    print("3. Q = 0.8; power of l measured (l = 1e3 to 1e5) and expected")
    for name, al in (("Q/8", slope / 8), ("Q/4", slope / 4), ("Q/2", slope / 2),
                     ("-Q/8", -slope / 8)):
        row = [name]
        for copies in (1, 2):
            a, b = tremor(al, slope, 1e3, copies), tremor(al, slope, 1e5, copies)
            tot = 2 * copies * al
            row += [f"{np.log(b / a) / np.log(100):+.4f}", f"{-2 * tot * (slope - tot):+.4f}"]
        print("   al = {:5s} field {} ({})   pair {} ({})".format(*row))


if __name__ == "__main__":
    main()
