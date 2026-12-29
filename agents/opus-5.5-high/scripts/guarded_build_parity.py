# ruff: noqa: E501, E741
r"""Matter parities that act with order 2 on the particles and on the neutral fields, whatever they do on the fractional matter  (task guarded-build)

sixth_susy_parity.parities asks order 2 on EVERY massless field.  That is too strict: an element of the torus of order 4 or more that is +-1 on Q, u, d, L, e, H and on all neutral fields forbids udd, QLd, LLe, L H_u just as well.
Every homomorphism from the lattice of those charges to {+1, -1} extends to an element of the torus (U(1) is divisible), so the search is the old one on the smaller lattice.
The mass terms of the fractional pairs need no separate rule: they are read from the charges (sixth_susy_vacuum.Vac.ok).
"""
import numpy as np
import sixth_susy_parity as SP

USUAL = set(SP.WANT)


def usual(M):
    """Fields with the numbers of Q, u, d, L or H, e, their mirrors, and all neutral ones."""
    a, b = np.round(M.P @ M.c.T).astype(int), np.round(M.P @ M.w[0]).astype(int)
    y = 6 * M.P @ M.Y
    z, w, t = (a == 0).all(1), b != 0, ((a[:, 0] + 2 * a[:, 1]) % 3)       # colour triality 1 or 2
    s = np.where(t == 1, 1, -1)
    near = lambda q: np.abs(y - q) < .02                                # noqa: E731
    return z & ~w & (near(0) | near(6) | near(-6)) | z & w & (near(3) | near(-3)) | ~z & w & near(s) | ~z & ~w & (near(4 * s) | near(-2 * s))


def parities(M):
    """(basis, coordinates mod 2 of all fields, list of z).  Rows of fields outside the list are zero: their parity is not used."""
    I = usual(M)
    E, f = SP.coordinates(M.P[I], np.vstack([M.c, M.w]))
    X = np.zeros((len(M.P), len(E)), int)
    X[I] = f(M.P[I]) % 2
    real = SP.species, SP.coordinates
    P = M.P
    try:
        SP.species = lambda M: [s for s in real[0](M) if (s[0], round(float(s[1]))) in USUAL and abs(s[1] - round(float(s[1]))) < .02]
        SP.coordinates = lambda p, e: (E, lambda x: X if x is P else f(x))
        _, _, Z = SP.parities(M)
    finally:
        SP.species, SP.coordinates = real
    return E, X, Z
