# ruff: noqa: E501, E741
r"""Right-moving selection rules for k = 1, 2, 3 right planes  (task origin-24).

(1) lowest right energies of a turned sector in the two fermion parities, E_A = -(1 - S)/2 and E_B = (S - 2 max f)/2, S = sum of the folded angles;
(2) which triples of turned sectors allow a tree-level cubic among massless scalars: k1 + k2 + k3 + f = 0 with f a vector of the supercurrent (one change of picture).
The vectors f used are all (alpha; -+ e_j) with the phase of the plane j: a superset of the true ones, so a missing triple is an exact zero and a present one only means "allowed".
Run: python FILE
"""
import itertools
from fractions import Fraction as Fr

import numpy as np
from origin22_turns import fold, table
from origin24_modular import A1, A2, CLASSES, R4, SD4, Class, D, cat, direct, near, rho

E6 = None


def energies(f):
    s = [fold(x) for x in f]
    return -(1 - sum(s)) / 2, (sum(s) - 2 * max(s)) / 2


def planes():
    for k in (1, 2, 3):
        ang = sorted({Fr(a, d) for d in (2, 3, 4, 6, 8, 9, 12, 24) for a in range(1, d // 2 + 1)})
        best = max(min(energies(f)) for f in itertools.combinations_with_replacement(ang, k))
        who = [tuple(str(x) for x in f) for f in itertools.combinations_with_replacement(ang, k) if min(energies(f)) == best]
        ok = [f for f in itertools.combinations_with_replacement(ang, k) if min(energies(f)) >= 0]
        print(k, "planes, D =", 10 - 2 * k, "| largest possible value of the lowest energy of the two parities:", best, "reached by", who, "| turns with both energies >= 0:", len(ok), "| both > 0:", sum(min(energies(f)) > 0 for f in ok))


def right_scalars(C):
    """(sector, vector) of the massless scalars of the right side."""
    out = []
    for a in itertools.product(*(range(o) for o in C.ord)):
        s = [sum(x * y[i] for x, y in zip(a, C.sh, strict=True)) for i in (0, 1)]
        for c in C.cl:
            for r in near(SD4, R4[1] + s[1], 1.):
                if C.sp and np.abs(r[:C.sp]).max() > .5:
                    continue
                for u in near(C.S, c + s[0], 1 - r @ r + 1e-9):
                    if abs(u @ u + r @ r - 1) < 1e-5:
                        out.append((a, np.r_[u, r]))
    return out


def current(C):
    u0, s0 = C.sh[0]
    R = near(C.S, 0 * u0, 2.)
    R = R[(R * R).sum(1) > 1]
    out = []
    for j in range(C.k):
        x = s0[C.sp + j]
        for sg in (1, -1):
            a = R[np.abs((R @ u0 - sg * x + .5) % 1 - .5) < 1e-6]
            e = np.zeros(4)
            e[C.sp + j] = -sg
            out += [np.r_[y, e] for y in a]
    return np.unique(np.round(out, 6), axis=0)


def triples(C):
    S, F = right_scalars(C), current(C)
    assert np.allclose((F * F).sum(1), 3)
    look, K = {}, np.array([k for _, k in S])
    for a, k in S:
        look.setdefault(tuple(np.round(k, 3) + 0.), a)
    out = set()
    for i in range(len(S)):
        for f in F:
            T = -K - K[i] - f
            for j in np.flatnonzero(np.abs((T * T).sum(1) - 1) < 1e-5):
                a = look.get(tuple(np.round(T[j], 3) + 0.))
                if a is not None:
                    out.add(tuple(sorted((S[i][0], S[j][0], a))))
    return sorted(out), sorted({a for a, _ in S})


THREE = {"1/2,1/2,1/2 A1^6 (k = 3)": (direct(*[A1] * 6), cat(*[rho(A1) / 2] * 6), (.5, .5, .5), 4, False),
         "1/2,1/2,1/2 D4A1^2 (k = 3)": (direct(D(4), A1, A1), cat(np.array([.5, .5, 0, 0]), rho(A1) / 2, rho(A1) / 2), (.5, .5, .5), 4, False),
         "1/3,1/3,1/3 A2^3 h (k = 3)": (direct(A2, A2, A2), cat(*[rho(A2) / 3] * 3), (1 / 3, 1 / 3, -2 / 3), 3, True)}


if __name__ == "__main__":
    planes()
    print("turns of three planes with least S >= 1 in every power that moves them (R9522):", [tuple(str(x) for x in r[0]) for r in table() if r[2] >= 1])
    for name, spec in [(n, None) for n in CLASSES] + list(THREE.items()):
        C = object.__new__(Class)
        S, u0, ang, n, h = spec or CLASSES[name]
        C.k = len(ang)
        C.sp = 4 - C.k
        C.S, C.ord = S, [n] + [2] * h
        C.sh = [(u0, np.r_[np.zeros(C.sp), ang])] + ([(0 * u0, R4[1])] if h else [])
        from origin24_modular import glue
        C.cl = glue(S)
        t, s = triples(C)
        U = (0,) * len(C.ord)
        print(name, "| sectors with massless scalars", s, "| cubics allowed without untwisted scalars:", [x for x in t if U not in x], "| with them:", len([x for x in t if U in x]), flush=True)
