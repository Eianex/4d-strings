"""Does (R0) force (R)?  Toy control for reports/core-back.md.

(R0): at real momenta and lowest order, amplitude(out -> in) = conj amplitude(in -> out).
(R):  every splitting is the adjoint of its joining.

Scalars with constant three-leg couplings.  Joinings J[c][a][b] (a b -> c) and splittings
S[a][b][c] (c -> a b) are INDEPENDENT; lines carry an arrow and no antiparticle is assumed.
Trees are summed exactly (Gaussian rationals), so 'equal' means equal.
This checks the algebra of the lemma and its counterexamples, not spins nor kinematics.
"""

import random
from fractions import Fraction as Fr
from functools import cache
from itertools import product

import numpy as np

N = 3  # species 0, 1 have the same mass (degenerate), 2 is another one
MASS2 = (Fr(1), Fr(1), Fr(7, 3))


class G:
    """Gaussian rational."""

    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = Fr(r), Fr(i)

    def __add__(self, o):
        return G(self.r + o.r, self.i + o.i)

    def __sub__(self, o):
        return G(self.r - o.r, self.i - o.i)

    def __mul__(self, o):
        return G(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)

    def __bool__(self):
        return bool(self.r or self.i)

    def conj(self):
        return G(self.r, -self.i)


ZERO, ONE, IMAG = G(), G(1), G(0, 1)


def random_joinings(rng, n=N):
    j = {}
    for c, a, b in product(range(n), repeat=3):
        if a <= b:
            z = G(Fr(rng.randint(-9, 9), 7), Fr(rng.randint(1, 9), 5))
            j[c, a, b] = j[c, b, a] = z
    return j


def adjoint(j):
    """Splittings S[a, b, c] = conj J[c, a, b]."""
    return {(a, b, c): z.conj() for (c, a, b), z in j.items()}


def amplitude(j, s, legs, momenta, sign=1, n=N):
    """Tree amplitude. legs = [(species, 'in' or 'out')]; momenta are written energy first."""
    m = len(legs)
    dim = len(momenta[0])

    def prop(sub, x):
        p = [Fr(0)] * dim
        for k in sub:
            e = 1 if legs[k][1] == "in" else -1
            p = [u + e * v for u, v in zip(p, momenta[k], strict=True)]
        d = -p[0] ** 2 + sum(v * v for v in p[1:]) + MASS2[x]
        return G(Fr(sign) / d)

    @cache
    def cur(sub):
        """(emitted, absorbed): vectors over species for the line leaving / entering sub."""
        if len(sub) == 1:
            sp, d = legs[sub[0]]
            v = tuple(ONE if x == sp else ZERO for x in range(n))
            z = (ZERO,) * n
            return (v, z) if d == "in" else (z, v)
        em, ab = [ZERO] * n, [ZERO] * n
        first, rest = sub[0], sub[1:]
        for mask in range(2 ** len(rest) - 1):
            a = (first,) + tuple(r for k, r in enumerate(rest) if mask >> k & 1)
            b = tuple(r for k, r in enumerate(rest) if not mask >> k & 1)
            (ea, aa), (eb, ab_) = cur(a), cur(b)
            for x, u, v in product(range(n), repeat=3):
                em[x] = (
                    em[x]
                    + j.get((x, u, v), ZERO) * ea[u] * eb[v]
                    + s.get((v, x, u), ZERO) * ea[u] * ab_[v]
                    + s.get((u, x, v), ZERO) * aa[u] * eb[v]
                )
                ab[x] = (
                    ab[x]
                    + s.get((u, v, x), ZERO) * aa[u] * ab_[v]
                    + j.get((v, u, x), ZERO) * ea[u] * ab_[v]
                    + j.get((u, v, x), ZERO) * aa[u] * eb[v]
                )
        if len(sub) < m - 1:
            em = [z * prop(sub, x) for x, z in enumerate(em)]
            ab = [z * prop(sub, x) for x, z in enumerate(ab)]
        return tuple(em), tuple(ab)

    sp, d = legs[-1]
    em, ab = cur(tuple(range(m - 1)))
    return em[sp] if d == "out" else ab[sp]


def random_momenta(rng, nin, nout):
    """Conserved real rational momenta; the scalar algebra does not need them on shell."""
    q = [[Fr(rng.randint(-40, 40), 11) for _ in range(4)] for _ in range(nin + nout)]
    tot = [sum(p[k] for p in q[:nin]) - sum(p[k] for p in q[nin:-1]) for k in range(4)]
    q[-1] = tot
    return q


def broken(j, s, nin, nout, rng, species=None, sign=1, trials=6, n=N):
    """Number of random collisions in which (R0) fails, and how many are not zero."""
    species = species or list(range(n))
    bad = seen = 0
    for _ in range(trials):
        sp = [rng.choice(species) for _ in range(nin + nout)]
        mom = random_momenta(rng, nin, nout)
        go = [(x, "in" if k < nin else "out") for k, x in enumerate(sp)]
        back = [(x, "out" if k < nin else "in") for k, x in enumerate(sp)]
        f = amplitude(j, s, go, mom, sign, n)
        b = amplitude(j, s, back, mom, sign, n)
        seen += bool(f) or bool(b)
        bad += bool(f - b.conj())
    return f"{bad}/{seen}"


def rank_test(sizes, rng, n=2, samples=12):
    """Rank of (R0), linearised at a world with (R), on independent changes of J and S.

    Half of the changes keep (R) (J and S move together), so the most it can be is half.
    """
    j = random_joinings(rng, n)
    s = adjoint(j)
    keys = [("J", c, a, b) for c in range(n) for a in range(n) for b in range(a, n)]
    keys += [("S", a, b, c) for c in range(n) for a in range(n) for b in range(a, n)]
    data = []
    for nin, nout in sizes:
        for _ in range(samples):
            sp = [rng.randrange(n) for _ in range(nin + nout)]
            data.append((nin, sp, random_momenta(rng, nin, nout)))

    def defect(jj, ss):
        out = []
        for nin, sp, mom in data:
            go = [(x, "in" if k < nin else "out") for k, x in enumerate(sp)]
            back = [(x, "out" if k < nin else "in") for k, x in enumerate(sp)]
            z = amplitude(jj, ss, go, mom, 1, n) - amplitude(jj, ss, back, mom, 1, n).conj()
            out += [z.r, z.i]
        return out

    h = Fr(1, 10**9)
    cols = []
    for kind, x, y, z in keys:
        for d in (G(h), G(0, h)):
            jj, ss = dict(j), dict(s)
            t = jj if kind == "J" else ss
            if kind == "J":
                t[x, y, z] = t[x, z, y] = t[x, y, z] + d
            else:
                t[x, y, z] = t[y, x, z] = t[x, y, z] + d
            cols.append([float(v / h) for v in defect(jj, ss)])
    a = np.array(cols).T
    a /= np.abs(a).max(axis=1, keepdims=True) + 1e-300
    sv = np.linalg.svd(a, compute_uv=False)
    r = int((sv > 1e-6 * sv[0]).sum())
    return r, len(cols), sv[r - 1] / sv[0], (sv[r] / sv[0] if r < len(sv) else 0.0)


def main():
    rng = random.Random(16610)
    j = random_joinings(rng)
    s = adjoint(j)

    def scale(d, z):
        return {k: v * z for k, v in d.items()}

    lam, inv = G(Fr(3, 2)), G(Fr(2, 3))
    # species 2 gets a negative norm: S = -adjoint for each outer/inner 2
    ghost = {k: z * G((-1) ** k.count(2)) for k, z in s.items()}
    # norm of the degenerate pair (0, 1) replaced by a positive matrix c, seen from species 2 alone
    c = [[G(2), G(1), ZERO], [G(1), G(3), ZERO], [ZERO, ZERO, ONE]]
    ci = [[G(Fr(3, 5)), G(Fr(-1, 5)), ZERO], [G(Fr(-1, 5)), G(Fr(2, 5)), ZERO], [ZERO, ZERO, ONE]]
    renorm = {}
    for a, b, x in product(range(N), repeat=3):
        z = ZERO
        for u, v, w in product(range(N), repeat=3):
            z = z + ci[a][u] * ci[b][v] * s[u, v, w] * c[w][x]
        renorm[a, b, x] = z
    # species 2 inert: it joins with 0 and comes out again, and is never released nor emits
    jin = {k: v for k, v in j.items() if 2 not in k}
    sin = adjoint(jin)
    jone = dict(jin)
    jone[2, 2, 0] = jone[2, 0, 2] = ONE

    worlds = [
        ("(R) holds", j, s, None, 1),
        ("(R) holds, all exchanges with the other sign", j, s, None, -1),
        ("all joinings and splittings times i", scale(j, IMAG), scale(s, IMAG), None, 1),
        ("joinings x 3/2, splittings x 2/3", scale(j, lam), scale(s, inv), None, 1),
        ("species 2 of negative norm, any legs", j, ghost, None, 1),
        ("species 2 of negative norm, legs 0, 1 only", j, ghost, [0, 1], 1),
        ("heavy pair with another norm, any legs", j, renorm, None, 1),
        ("heavy pair with another norm, light legs only", j, renorm, [2], 1),
        ("species 2 only absorbs; legs 0, 1 only", jone, sin, [0, 1], 1),
        ("species 2 only absorbs; any legs (T)", jone, sin, None, 1),
    ]
    print("collisions that break (R0) / collisions that are not zero")
    print(f"{'world':50s} {'2->2':>6s} {'2->3':>6s} {'3->3':>6s}")
    for name, jj, ss, sp, sg in worlds:
        row = [broken(jj, ss, a, b, rng, sp, sg) for a, b in ((2, 2), (2, 3), (3, 3))]
        print(f"{name:50s} " + " ".join(f"{x:>6s}" for x in row))

    print("\nrank of (R0) at a world with (R); 24 changes of J and S, 12 break (R)")
    for sizes in (((2, 2),), ((2, 2), (2, 3))):
        r, n, last, nxt = rank_test(sizes, rng)
        print(f"{sizes}: sees {r} of {n // 2}   (last kept {last:.1e}, first dropped {nxt:.1e})")


if __name__ == "__main__":
    main()
