"""Exact check, on Fock states with no transverse momentum, of the commutator of two boosts.

One side: C free bosons (0 and 1 are the two directions of space), no own spin at all.
Boost: i e^i + r V^i, with e^i = sum_n (1/n)(a^i_-n L_n - L_-n a^i_n),
V^i = sum_n a^i_-n A_n + A_-n a^i_n and A = boson 2.
Closure asks [boost^1, boost^2] = 2 (L_0 - a) s, where s = sum (1/n)(a^1_-n a^2_n - a^2_-n a^1_n).
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr


def mode(state, i, n):
    """Oscillator a^i_n (n nonzero) on {tuple of (level, boson): coefficient}."""
    out = {}
    for key, c in state.items():
        if n < 0:
            new = tuple(sorted((*key, (-n, i))))
            out[new] = out.get(new, 0) + c
        else:
            m = key.count((n, i))
            if m:
                k = list(key)
                k.remove((n, i))
                out[tuple(k)] = out.get(tuple(k), 0) + c * n * m
    return out


def add(x, y, f=1):
    out = dict(x)
    for k, c in y.items():
        out[k] = out.get(k, 0) + f * c
    return {k: c for k, c in out.items() if c}


def level(state):
    return max((sum(n for n, _ in k) for k in state), default=0)


def vir(state, n, dim):
    """L_n, n nonzero, zero modes put to zero."""
    out = {}
    top = level(state) + abs(n) + 1
    for i in range(dim):
        for m in range(-top, top + 1):
            if m and n - m:
                p, q = sorted((m, n - m))
                out = add(out, mode(mode(state, i, q), i, p), F(1, 2))
    return out


def e_part(state, i, dim):
    out = {}
    for n in range(1, level(state) + 1):
        out = add(out, mode(vir(state, n, dim), i, -n), F(1, n))
        out = add(out, vir(mode(state, i, n), -n, dim), F(-1, n))
    return out


def v_part(state, i, dim):
    out = {}
    for n in range(1, level(state) + 1):
        out = add(out, mode(mode(state, 2, n), i, -n))
        out = add(out, mode(mode(state, i, n), 2, -n))
    return out


def spin(state):
    out = {}
    for n in range(1, level(state) + 1):
        out = add(out, mode(mode(state, 1, n), 0, -n), F(1, n))
        out = add(out, mode(mode(state, 0, n), 1, -n), F(-1, n))
    return out


def comm(f, g, state, dim):
    return add(f(g(state, 1, dim), 0, dim), g(f(state, 0, dim), 1, dim), -1)


def closes(dim, cost, r2, top=3):
    """True if the boosts close on every state of bosons 0-3 up to the given level."""
    letters = [(n, i) for n in range(1, top + 1) for i in range(4)]
    for size in range(1, top + 1):
        for key in cwr(sorted(letters), size):
            lev = sum(n for n, _ in key)
            if lev > top:
                continue
            st = {key: F(1)}
            real = add({}, comm(e_part, e_part, st, dim), -1)
            real = add(real, comm(v_part, v_part, st, dim), r2)
            cross = add(comm(e_part, v_part, st, dim), comm(v_part, e_part, st, dim))
            if add(real, spin(st), -2 * (lev - cost)) or (r2 and cross):
                return False
    return True


if __name__ == "__main__":
    h = F(1, 2)
    for dim, cost, r2 in [(24, F(1), 0), (23, F(1), 0), (12, h, 0), (12, h, 1), (18, 3 * h / 2, h),
                          (12, h, h), (13, h, 1)]:
        print(f"content {dim}, cost {cost}, extra current {r2}: closes = {closes(dim, cost, r2)}")
