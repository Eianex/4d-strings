"""Left twists of N(E6^4) built from Weyl classes per copy, and their (generalised) frame shapes.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R098).
Note: notes/non-uniform-left-twists.md.

R096 observed that every completion built so far has a *uniform* left frame shape
prod_{d | N} d^m. Here we enumerate the left twists g = (w0, 1, w2, w3) of N(E6^4) (copy 1 is
the visible E6, untouched; copy 0 carries the plane F) whose Weyl classes w_i have order dividing
6 (primes 2 and 3 only), compute their frame shapes, and keep those whose twisted left vacuum
energies are congruent to the ones of 6A modulo 1/n_k in every sector g^k (n_k = 6/gcd(6, k)):
this is the vacuum part of level matching against the fixed Z6-II right movers (the lattice part
is GluedModel.spin_quantised). Weyl elements of one copy act trivially on the glue, so one
representative per W(E6) conjugacy class and copy gives every model up to isomorphism.

Frame shape: charpoly(g) = prod_d (x^d - 1)^{m_d} with integers m_d (possibly negative:
"generalised" frame shapes). Twisted vacuum of g^k: -(1/24) sum_d m_d gcd(d, k)^2 / d.
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache
from math import gcd

import numpy as np
import sympy as sp

from strings4d.niemeier_e6 import simple_reflection

M6A = {1: 2, 2: 2, 3: 2, 6: 2}
DIVISORS = (1, 2, 3, 6)


@cache
def weyl_e6_classes() -> dict[tuple, tuple[int, ...]]:
    """{(charpoly coefficients, order, dim of fixed space): shortest word} for the elements of
    W(E6) (51840, by breadth-first search on words) of order dividing 6. With these three
    invariants the 15 keys are the 15 classes of order dividing 6."""
    gens = [np.array(simple_reflection(i).tolist(), dtype=np.int64) for i in range(6)]
    one = np.eye(6, dtype=np.int64)
    seen = {one.tobytes(): ()}
    front = [(one, ())]
    while front:
        nxt = []
        for m, w in front:
            for i, s in enumerate(gens):
                x = m @ s
                if x.tobytes() not in seen:
                    seen[x.tobytes()] = w + (i,)
                    nxt.append((x, w + (i,)))
        front = nxt
    assert len(seen) == 51840
    out: dict = {}
    for key, w in seen.items():
        m = np.frombuffer(key, dtype=np.int64).reshape(6, 6)
        y, o = m.copy(), 1
        while not np.array_equal(y, one):
            y, o = y @ m, o + 1
        if 6 % o:
            continue
        cp = tuple(int(c) for c in np.round(np.poly(m.astype(float))))
        fix = 6 - int(np.linalg.matrix_rank((m - one).astype(float)))
        k = (cp, o, fix)
        if k not in out or len(w) < len(out[k]):
            out[k] = w
    return out


def cyclotomic_exponents(cp) -> dict[int, int]:
    """{n: e_n} with charpoly = prod Phi_n^e_n over n in 1, 2, 3, 6 (asserts nothing is left)."""
    x = sp.Symbol("x")
    p = sp.Poly(list(cp), x)
    out = {}
    for n in DIVISORS:
        c = sp.Poly(sp.cyclotomic_poly(n, x), x)
        e = 0
        while True:
            q, r = sp.div(p, c)
            if not r.is_zero:
                break
            p, e = q, e + 1
        if e:
            out[n] = e
    assert p.degree() == 0
    return out


def frame_shape(profile: dict[int, int]) -> dict[int, int]:
    """Generalised frame shape {d: m_d} from the cyclotomic profile {n: e_n} (e_n = sum of m_d
    over the multiples d of n); m_d may be negative."""
    m: dict[int, int] = {}
    for d in sorted(DIVISORS, reverse=True):
        m[d] = profile.get(d, 0) - sum(v for e, v in m.items() if e % d == 0 and e != d)
    return {d: v for d, v in m.items() if v}


def vacuum(shape: dict[int, int], k: int) -> Fraction:
    """Left twisted vacuum energy of g^k for a (generalised) frame shape on 24 bosons."""
    return -sum(Fraction(v * gcd(d, k) ** 2, 24 * d) for d, v in shape.items())


def vacuum_matched(shape: dict[int, int], ref: dict[int, int] = M6A) -> bool:
    """E(g^k) = E_ref(g^k) mod 1/n_k for k = 1..5 (n_k = 6/gcd(6, k)): the vacuum part of level
    matching with the right movers that make `ref` consistent."""
    return all(((vacuum(shape, k) - vacuum(ref, k)) * (6 // gcd(6, k))).denominator == 1
               for k in range(1, 6))


def is_uniform(shape: dict[int, int]) -> bool:
    """prod_{d | N} d^m with one common m > 0 (rule_shape of strings4d.frame_shapes)."""
    n = max(shape)
    return (set(shape) == {d for d in DIVISORS if n % d == 0}
            and len(set(shape.values())) == 1 and min(shape.values()) > 0)


def order(shape: dict[int, int]) -> int:
    """Order of the element: lcm of the d with Phi_d present (the profile, not the shape)."""
    o = 1
    for d in DIVISORS:
        if sum(v for e, v in shape.items() if e % d == 0):
            o = o * d // gcd(o, d)
    return o


def class_matrix(key) -> sp.Matrix:
    m = sp.eye(6)
    for i in weyl_e6_classes()[key]:
        m = m * simple_reflection(i)
    return m


def left_twist(keys) -> sp.Matrix:
    """Block-diagonal element (w0, 1, w2, w3) of W(E6)^4 for class keys (k0, k2, k3)."""
    k0, k2, k3 = keys
    return sp.diag(class_matrix(k0), sp.eye(6), class_matrix(k2), class_matrix(k3))


def shape_of(keys) -> dict[int, int]:
    prof: dict[int, int] = {1: 6}
    for k in keys:
        for n, e in cyclotomic_exponents(k[0]).items():
            prof[n] = prof.get(n, 0) + e
    return frame_shape(prof)


def vacuum_matched_twists() -> list[tuple[tuple, dict[int, int]]]:
    """[(keys (k0, k2, k3), frame shape)] with copy 0 of fixed rank 2 (room for F only),
    k2 <= k3 (copies 2 and 3 are exchangeable), and vacuum_matched frame shape."""
    keys = sorted(weyl_e6_classes())
    out = []
    for k0 in (k for k in keys if k[2] == 2):
        for i, k2 in enumerate(keys):
            for k3 in keys[i:]:
                s = shape_of((k0, k2, k3))
                if vacuum_matched(s):
                    out.append(((k0, k2, k3), s))
    return out
