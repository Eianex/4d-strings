# ruff: noqa: E501, E741
r"""Complete list of consistent (v, u) for the right turn (1/6, 1/6, 1/3) with a separate h on E8 + E8 + E6, discrete torsion included  (task nosusy-sixth).

turn_theorem_sixh.todo keeps the shortest representatives and asks V.U whole.  That is too strong.  Replacing u by u + l (l a lattice vector) changes V.U by v.l, any multiple of 1/6, and leaves the classes alone.
So the condition on the classes is V.U in Z/6, and the parity of the whole number V.U reached is the discrete torsion: two models for every pair of classes.   V^2 in Z/3 and U^2 whole do not depend on the representatives.
E6 classes are taken up to the outer automorphism and the shifts by weights (compensated on the right side): invariant = counts of the roots by (r.v, r.u) mod 1.
Run: python FILE            (counts, and the test: random admissible shifts are in the list)
"""
import itertools
from collections import Counter
from fractions import Fraction

import numpy as np
from turn_theorem_sixh import X6, Six, kind, pairs
from turn_theorem_spectrum import L8, LX

X2 = X6 @ X6 + Six.S0 @ Six.S0


def invariant(L, v, u):
    a, b = np.round(L.R @ v % 1, 4) % 1, np.round(L.R @ u % 1, 4) % 1
    return tuple(sorted(Counter(zip(a.tolist(), b.tolist(), strict=True)).items()))


def classes():
    """([(v, u)] on E8, on E6), one for each class."""
    out = []
    for Z, L in zip(pairs(), (L8, LX["E6"]), strict=True):
        d = {}
        for v, u, _ in Z:
            d.setdefault(invariant(L, v, u), (v, u, kind(L, u)))
        out.append(list(d.values()))
    return out


def admissible(E, X):
    """Index triples (i <= j, m) with V^2 in Z/3, U^2 whole, V.U in Z/6, h not trivial on the left."""
    q = [np.array([(v @ v, u @ u, v @ u) for v, u, _ in Z]) for Z in (E, X)]
    k = [np.array([z[2] for z in Z]) for Z in (E, X)]
    out = []
    for i, j in itertools.combinations_with_replacement(range(len(E)), 2):
        z = q[0][i] + q[0][j] + q[1] - np.array([X2, 0, 0])
        ok = (np.abs(z * [3, 1, 6] - np.round(z * [3, 1, 6])) < 1e-4).all(1) & (k[0][i] + k[0][j] + k[1] > 0)
        out += [(i, j, int(m)) for m in np.flatnonzero(ok)]
    return out


def lift(L, v, n):
    """Lattice vector l of small norm with v.l = n / 6 mod 1, or None."""
    x = L.X[(L.X**2).sum(1) < 4.1]
    d = x @ v - n / 6
    i = np.flatnonzero(np.abs(d - np.round(d)) < 1e-5)
    return x[i[(x[i]**2).sum(1).argmin()]] if len(i) else None


def models(E, X, t):
    """The two strings (torsion 0 and 1) of a triple, as Six objects."""
    a, b, c = E[t[0]], E[t[1]], X[t[2]]
    v, Ls = [a[0], b[0], c[0]], (L8, L8, LX["E6"])
    out = []
    for tor in (0, 1):
        u = [a[1].copy(), b[1].copy(), c[1].copy()]
        x = Fraction(float(sum(p @ q for p, q in zip(v, u, strict=True)))).limit_denominator(72)
        n = round(6 * x)
        # target V.U = tor mod 2: go through every split of the missing amount over the three factors
        for s in sorted(itertools.product(range(6), repeat=3), key=sum):
            if (sum(s) + n) % 6:
                continue
            l = [lift(L, p, k) for L, p, k in zip(Ls, v, s, strict=True)]
            if any(y is None for y in l):
                continue
            w = [p + y for p, y in zip(u, l, strict=True)]
            vu = round(float(sum(p @ q for p, q in zip(v, w, strict=True))))
            if vu % 2 != tor:                                              # change the parity by a vector with v.l odd
                y = None
                for f, L in enumerate(Ls):
                    z = L.X[(L.X**2).sum(1) < 6.1]
                    d = z @ v[f]
                    i = np.flatnonzero((np.abs(d - np.round(d)) < 1e-5) & (np.round(d).astype(int) % 2 == 1))
                    if len(i):
                        y = f, z[i[(z[i]**2).sum(1).argmin()]]
                        break
                if y is None:
                    continue
                w[y[0]] = w[y[0]] + y[1]
            out.append(Six(v, w))
            break
    return out


def test(E, X, n=200, seed=1):
    """Random admissible shifts (any representatives with V.U whole) whose classes are in the list."""
    from nosusy_sixth_models import invariant as inv
    A = {(i, j, m) for i, j, m in admissible(E, X)}
    iE, iX = {inv(L8, v, u): q for q, (v, u, _) in enumerate(E)}, {inv(LX["E6"], v, u): q for q, (v, u, _) in enumerate(X)}
    rng, got, all_ = np.random.default_rng(seed), 0, 0
    S8, S6 = L8.S, LX["E6"].S
    while all_ < n:
        v = [rng.integers(-3, 4, 8) @ S8 / 6, rng.integers(-3, 4, 8) @ S8 / 6, rng.integers(-3, 4, 6) @ S6 / 6]
        u = [rng.integers(-1, 2, 8) @ S8 / 2, rng.integers(-1, 2, 8) @ S8 / 2, rng.integers(-1, 2, 6) @ S6 / 2]
        V, U = np.concatenate(v), np.concatenate(u)
        z = np.array([3 * (V @ V - X2), U @ U, V @ U])
        if np.abs(z - np.round(z)).max() > 1e-6:
            continue
        all_ += 1
        i, j, m = iE.get(inv(L8, v[0], u[0])), iE.get(inv(L8, v[1], u[1])), iX.get(inv(LX["E6"], v[2], u[2]))
        got += None not in (i, j, m) and (min(i, j), max(i, j), m) in A
    return got, all_


if __name__ == "__main__":
    E, X = classes()
    A = admissible(E, X)
    print("classes on E8", len(E), "on E6", len(X), "| admissible triples", len(A), "| by type of h", dict(sorted(Counter(tuple(sorted((E[i][2], E[j][2]))) + (X[m][2],) for i, j, m in A).items())))
    print("random admissible shifts in the list", test(E, X))
