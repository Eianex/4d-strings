"""core-seen: exact controls for (T) and for step F of Lemma 2 with the shorter (S').

1. A surface with d free transverse positions on each side, cost a: closure of the push.
   Q^i = sum_m (1/m)(a^i_-m L_m - L_-m a^i_m); the element <a^1_n [Q^1,Q^2] a^2_-n>/n must be
   -2(n - a) for the turns of a heavy string at rest to close.  It fails for d = 28, a = 1,
   although a collision table with a graviton in D = 30 can be relativistic by itself.
2. T' = T + lam dj (one-sided) keeps L_n^+ = L_-n and Virasoro; V = exp(i b phi) has T'-weight
   b^2/2 + i lam b, not real, while the norms of its modes go with 2h = b^2.
3. |X_L|^2 = c/24pi * int k^3 |f^|^2 for f = x chi(ln|x|/L): L * |X_L|^2 tends to a constant.
No random numbers.  Seconds.
"""
from __future__ import annotations

import numpy as np
import sympy as sp


# --- 1. oscillators as {sorted tuple of (direction, mode): coefficient} -------------------
def act(i, n, state):
    out = {}
    for word, x in state.items():
        if n < 0:
            key = tuple(sorted((*word, (i, -n))))
            out[key] = out.get(key, 0) + x
        elif n > 0 and (i, n) in word:
            rest = list(word)
            rest.remove((i, n))
            key = tuple(rest)
            out[key] = out.get(key, 0) + n * word.count((i, n)) * x
    return out


def plus(a, b, x=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + x * v
    return {k: v for k, v in out.items() if v != 0}


def vir(m, state, d):
    """L_m, m != 0, zero momentum."""
    top = max((sum(n for _, n in w) for w in state), default=0) + abs(m)
    out = {}
    for i in range(d):
        for r in range(-top, top + 1):
            lo, hi = sorted((r, m - r))
            if lo and hi:
                out = plus(out, act(i, lo, act(i, hi, state)), sp.Rational(1, 2))
    return out


def push(i, state, d):
    top = max((sum(n for _, n in w) for w in state), default=0)
    out = {}
    for m in range(1, top + 1):
        out = plus(out, act(i, -m, vir(m, state, d)), sp.Rational(1, m))
        out = plus(out, vir(-m, act(i, m, state), d), -sp.Rational(1, m))
    return out


def closure(d, n):
    """<a^1_n [Q^1, Q^2] a^2_-n> / n on the ground state."""
    s = {((1, n),): sp.Integer(1)}
    com = plus(push(0, push(1, s, d), d), push(1, push(0, s, d), d), -1)
    return com.get(((0, n),), sp.Integer(0))


# --- 2. one free position on one side ------------------------------------------------------
def partitions(n, top=None):
    top = n if top is None else top
    if n == 0:
        yield ()
        return
    for k in range(min(n, top), 0, -1):
        for rest in partitions(n - k, k):
            yield (k, *rest)


def complex_weight(level=5):
    """Failures of [L'_n, V]|p> = (turn + n Delta)V|p>, with creation part only, n = 1, 2."""
    p, lam, b = sp.symbols("p lam b", real=True)
    q = p + b
    delta = b**2 / 2 + sp.I * lam * b
    v, norm = {}, {}
    for w in (w for n in range(level + 1) for w in partitions(n)):
        x, y = sp.Integer(1), sp.Integer(1)
        for k in set(w):
            x *= (b / k) ** w.count(k) / sp.factorial(w.count(k))
            y *= k ** w.count(k) * sp.factorial(w.count(k))
        v[w], norm[w] = x, y

    def lower(k, state):
        out = {}
        for w, x in state.items():
            if k in w:
                r = list(w)
                r.remove(k)
                out[tuple(r)] = out.get(tuple(r), 0) + k * w.count(k) * x
        return out

    def raise_(k, state):
        return {tuple(sorted((*w, k), reverse=True)): x for w, x in state.items()}

    bad = 0
    for n in (1, 2):
        lhs = {w: (q + sp.I * lam * n) * x for w, x in lower(n, v).items()}
        for m in range(1, n):
            lhs = plus(lhs, lower(m, lower(n - m, v)), sp.Rational(1, 2))
        for k in range(1, level + 1):
            lhs = plus(lhs, raise_(k, lower(n + k, v)))
        for w, x in v.items():
            if sum(w) + n <= level:
                turn = (q**2 - p**2) / 2 + sum(w)
                bad += sp.expand(lhs.get(w, 0) - (turn + n * delta) * x) != 0
    # norm of V|0> level by level: (1 - z)^(-b^2), so 2h = b^2, with no lam
    for n in range(level + 1):
        got = sum(v[w] ** 2 * norm[w] for w in partitions(n))
        bad += sp.expand(got - sp.expand_func(sp.rf(b**2, n)) / sp.factorial(n)) != 0
    return bad


# --- 3. the slowly cut stretch --------------------------------------------------------------
def cut_norm(length):
    """L * int int |f'(x) - f'(y)|^2/(x - y)^2 dx dy, f' = d/dx [x chi(ln|x|/L)], both signs."""
    h = 0.02 * max(1.0, length / 10)
    u = np.arange(-8.0, 2 * length + 8, h)
    s = np.clip(u / length - 1, 0, 1)
    chi = 1 - s**3 * (10 - 15 * s + 6 * s**2)
    f1 = chi - 30 * s**2 * (1 - s) ** 2 / length
    gap = np.subtract.outer(u, u)
    diff = np.subtract.outer(f1, f1) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        same = np.where(gap == 0, 0, diff / (2 * np.sinh(gap / 2)) ** 2)
    np.fill_diagonal(same, np.gradient(f1, h) ** 2)
    other = diff / (2 * np.cosh(gap / 2)) ** 2
    return length * 2 * (same + other).sum() * h * h


def main():
    print("1. d, a, n: element found, element required, difference")
    for d, a in ((24, 1), (28, 1)):
        for n in (1, 2, 3):
            got, need = closure(d, n), -2 * (n - a)
            print(f"   {d:2d} {a!s:>3s} {n}: {got!s:>6s} {need!s:>6s} {got - need!s:>6s}")
    print("2. failures with weight b^2/2 + i lam b and norms (1 - z)^(-b^2):", complex_weight())
    print("3. L * norm^2 of the cut stretch:",
          ", ".join(f"L={x}: {cut_norm(x):.3f}" for x in (5, 10, 20, 40)))


if __name__ == "__main__":
    main()
