# ruff: noqa: E501, E731, E741
r"""D = 8, one plane turned by 120 degrees (task origin-11, step 2): the one-loop energy does not know the size of the plane.

Symmetric description, any size: E8 x E8 with shift b, 3 b in the lattice, and the plane turned on both sides.  In Z(theta^a, theta^b) the size enters only for
a = b = 0, and that term is the ten-dimensional supersymmetric string: zero.  So V_8 is the same number for every size.  Check: the supertrace of each level is constant on
the road, so N_b - N_f at a generic size must equal N_b - N_f at the rational point where the forces are larger.  Both are counted here with no common step.
"""
import itertools
from collections import Counter

import numpy as np
from origin9_frozen import G_E8, Model, fac, shifts


def e8_data(v):
    """(roots by phase, {norm of w + v: number}) for one E8 with shift v."""
    f = fac("E8")
    ph = Counter(int(round(3 * (r @ v))) % 3 for r in f.roots)
    c = f.coset(0, v, 2.0)
    n = Counter(np.round((c**2).sum(1), 4))
    return ph, n


def generic(v1, v2):
    """D = 8 massless N_b, N_f and tachyons at a generic size of the plane, or None if the level does not match."""
    (p1, n1), (p2, n2) = e8_data(v1), e8_data(v2)
    A = [p1[k] + p2[k] for k in range(3)]
    A0, A1, A2 = 16 + 6 + A[0], 1 + A[1], 1 + A[2]
    nb, nf = 6 * A0 + A1 + A2, 4 * (A1 + A2)
    q = v1 @ v1 + v2 @ v2
    # left energy of the turned sector: (w + b)^2/2 + 1/9 + N/3 - 1; level matching means these are multiples of 1/3
    lev = Counter()
    osc = {0: 1, 1: 1, 2: 2}  # alpha_-1/3 ; (alpha_-1/3)^2, alpha_-2/3
    for a, x in n1.items():
        for b, y in n2.items():
            for k, z in osc.items():
                e = (a + b) / 2 + 1 / 9 + k / 3 - 1
                if e < 1e-3:
                    lev[round(3 * e, 3)] += x * y * z
    # Cartan oscillators alpha_-1 only matter for w + b = 0 and energy 1/9: never massless here
    if any(abs(k - round(k)) > 1e-2 for k in lev):
        return None
    lev = {round(k): c for k, c in lev.items()}
    # right side: NS with h = 1/3 + m, m of fixed parity: weight 1/6 - 1/2 = -1/3 (one state) or 1/3 - 1/2 = -1/6 (needs another left level); fermions: 4 states at 0
    t = lev.get(0, 0)
    tach = 2 * 3 * lev.get(-1, 0)
    return dict(nb=nb + 2 * 3 * t, nf=nf + 2 * 3 * 4 * t, tach=tach, roots=A[0], q=q)


def rational(v):
    out = {}
    for w in shifts("A2", 3):
        for phi in (1 / 3, 2 / 3, 4 / 3, 5 / 3):
            m = Model(["E8", "E8", "A2"], 1, G_E8, [([*v, w], (phi,), 3)])
            if not m.ok:
                continue
            m.spectrum()
            nb = 24 * 6 + 6 * len(m.roots) + len(m.sc)
            out[phi, tuple(np.round(w, 3))] = dict(roots=len(m.roots), sc=len(m.sc), fe=len(m.fe), tach=m.tach, bf=nb - len(m.fe))
    return out


if __name__ == "__main__":
    sh = shifts("E8", 3)
    for v1, v2 in itertools.combinations_with_replacement(sh, 2):
        g = generic(v1, v2)
        if g is None:
            continue
        r = {tuple(x.values()) for x in rational((v1, v2)).values()}
        print("generic size", g, "N_b - N_f", g["nb"] - g["nf"], "| rational points (roots, scalars, fermions, tachyons, N_b - N_f)", sorted(r), flush=True)
