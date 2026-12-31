"""build-sfold: strings whose heterotic S (or IIB tau) is fixed by an operation of order three.

A. Type II on the SU(3)^3 torus, twist (v_L; v_R): massless helicities from the one-loop traces.
B. Which charge shifts commute with an order-three element of SL(2, Z).
C. IIB with tau = exp(2 pi i/3) on T6/(rho', theta): fixed loci, three-brane charge, fields.
D. The three-family theory on the three-branes: anomalies, running, Yukawas, D terms.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from math import gcd, sqrt

import numpy as np

W3 = np.exp(2j * np.pi / 3)


# ---------- A. massless spectrum of asymmetric type II orbifolds ----------
def eta(t):
    q = np.exp(2j * np.pi * t)
    out = np.exp(2j * np.pi * t / 24)
    for n in range(1, 40):
        out = out * (1 - q**n)
    return out


def th(u, t):
    """theta_1(u)/eta, up to a constant: 2 sin(pi u) q^(1/12) prod (1-q^n y)(1-q^n/y)."""
    q, y = np.exp(2j * np.pi * t), np.exp(2j * np.pi * u)
    out = 2 * np.sin(np.pi * u) * np.exp(2j * np.pi * t / 12)
    for n in range(1, 40):
        out = out * (1 - q**n * y) * (1 - q**n / y)
    return out


NORMS = {c: Counter() for c in range(3)}
for _a, _b in itertools.product(range(-24, 25), repeat=2):
    _n = Fr(2 * (_a * _a + _a * _b + _b * _b), 3)  # weight a w1 + b w2 of SU(3)
    if _n <= 24:
        NORMS[(_a - _b) % 3][_n] += 1


def lattice(c, t):
    return sum(m * np.exp(1j * np.pi * float(n) * t) for n, m in NORMS[c].items())


def th_moved(w, z, t, c, dd):
    """th(w + z/(c t + dd), (a t + b)/(c t + dd)) without constant phase and exp(z^2 ...).

    The z^2 exponents cancel between the four fermions (z/2 each) and the boson plane (z)."""
    den = c * t + dd
    return np.exp(1j * np.pi * c * (w * w * den + 2 * w * z)) * th(w * den + z, t)


def matrix_of(c, dd):
    a = dd if c == 0 else (pow(dd, -1, c) if c > 1 else 0)
    return a, (0 if c == 0 else (a * dd - 1) // c)


@lru_cache(None)
def constants(c, dd):
    """Phase of th and 3 x 3 matrix of the SU(3) level-one characters, read at large Im."""
    a, b = matrix_of(c, dd)

    def move(t):
        return (a * t + b) / (c * t + dd)

    base = 1.1j if c == 0 else -dd / c + 1j / c
    phase = th(0.3, move(base)) / th_moved(0.3, 0, base, c, dd)
    pts = [base + k for k in (0, 0.13 / max(c, 1), 0.07j)]
    old = np.array([[lattice(k, t) / eta(t) ** 2 for t in pts] for k in range(3)])
    new = np.array([[lattice(k, move(t)) / eta(move(t)) ** 2 for t in pts] for k in range(3)])
    # classes 1 and 2 have equal characters: solve on (0, 1) and share
    m = np.linalg.lstsq(np.array([old[0], old[1]]).T, new.T, rcond=None)[0].T
    return phase, m


@lru_cache(None)
def massless(v, d, cls, c, dd, nx=144, nz=12, y=1.1):
    """Coefficient of q^0 and of each helicity after tau -> (a tau + b)/(c tau + dd)."""
    phase, mat = constants(c, dd)
    x = np.arange(nx) * 36 / nx
    zz = (np.arange(nz) + 0.5) * 2 / nz
    t, z = np.meshgrid(x + 1j * y, zz, indexing="ij")
    f = 2 * np.sin(np.pi * z) / (phase * th_moved(0, z, t, c, dd))
    for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        w = d * sum(float(a) * b for a, b in zip(v, sg, strict=False)) / 2
        f = f * phase * th_moved(w, z / 2, t, c, dd)
    for a, k in zip(v, cls, strict=False):
        w = Fr(a) * d
        if w.denominator == 1:
            f = f * (mat[k, 0] * lattice(0, t) + mat[k, 1] * lattice(1, t)) / eta(t) ** 2
        elif k:
            return dict.fromkeys(range(-4, 5), 0)
        else:
            f = f * 2 * np.sin(np.pi * float(w)) / (phase * th_moved(float(w), 0, t, c, dd))
    f0 = f.mean(axis=0)
    return {h: (f0 * np.exp(-1j * np.pi * h * zz)).mean() for h in range(-4, 5)}  # h = 2 x helicity


def coprime(m, n, order):
    """(d, c, dd) with d (c, dd) = (m, n) mod order and the smallest c."""
    best = [
        (c, abs(dd), dd, d)
        for c in range(order + 1)
        for dd in range(-order, order + 1)
        for d in range(1, order)
        if gcd(c, dd) == 1 and (d * c - m) % order == 0 and (d * dd - n) % order == 0
    ]
    c, _, dd, d = min(best)
    return d, c, dd


def spectrum(vl, vr, order):
    """{sector: {2 x helicity: number}}; sign minus for fermions."""
    res, lead = {}, {}
    for m in range(order):
        tot = Counter()
        side = Counter()
        for n in range(order):
            d, c, dd = coprime(m, n, order) if (m, n) != (0, 0) else (0, 0, 1)
            fixed = [
                Fr(a) * d == int(Fr(a) * d) or Fr(b) * d == int(Fr(b) * d)
                for a, b in zip(vl, vr, strict=False)
            ]
            for cls in itertools.product(*[range(3) if f else (0,) for f in fixed]):
                left = massless(vl, d, cls, c, dd)
                right = massless(vr, d, cls, c, dd)
                for h, k in itertools.product(range(-2, 3), repeat=2):
                    w = left[h] * np.conj(right[k]) / order
                    tot[h + k] += w
                    side[(h, k)] += w
        for h, w in side.items():
            assert abs(w - round(w.real)) < 1e-5, (m, h, w)
        res[m] = {h: round(w.real) for h, w in tot.items()}
        lead[m] = {h: round(w.real) for h, w in side.items()}
    return res, lead


def report_a():
    third, half, sixth = Fr(1, 3), Fr(1, 2), Fr(1, 6)
    cases = [
        ("P  K3 x T2, no 3 (K3 = T4/Z2)", (half, -half, 0), (half, -half, 0), 2),
        ("N5 left-only 3", (third, third, -2 * third), (0, 0, 0), 3),
        ("A  K3 x T2 with the 3 on the left only", (sixth, sixth, -third), (half, -half, 0), 6),
        (
            "B  the 3 on both sides, IIA/IIB one way",
            (sixth, sixth, -third),
            (sixth, sixth, -third),
            6,
        ),
        ("B' the other way", (sixth, sixth, -third), (-sixth, -sixth, third), 6),
    ]
    for name, vl, vr, order in cases:
        res, side = spectrum(vl, vr, order)
        tot = Counter()
        for r in res.values():
            for h, k in r.items():
                tot[h] += k
        print(name)
        print("   helicity 2, 3/2, 1, 1/2, 0:", [abs(tot[h]) for h in (4, 3, 2, 1, 0)])
        for m, r in res.items():
            if any(r.values()):
                print(
                    "   sector",
                    m,
                    [abs(r[h]) for h in (4, 3, 2, 1, 0)],
                    "| scalars NSNS dilaton-axion",
                    side[m][(2, -2)] + side[m][(-2, 2)],
                    "| vectors NSNS",
                    side[m][(2, 0)] + side[m][(0, 2)],
                    "RR",
                    side[m][(1, 1)],
                )


# ---------- B. order-three elements and charge shifts ----------
def report_b():
    print("charge lattice refined N times: a^2 + a + 1 = 0 mod N solvable?")
    print(
        "  ",
        {n: any((a * a + a + 1) % n == 0 for a in range(n)) for n in (1, 2, 3, 4, 6, 8, 9, 12)},
    )
    g = np.array([[0, -1], [1, -1]])
    assert (np.linalg.matrix_power(g, 3) == np.eye(2)).all()
    for p in (2, 3):
        pts = [s for s in itertools.product(range(p), repeat=2) if any(s)]
        fix = [s for s in pts if tuple(g @ s % p) == s]
        print(
            f"   shifts by 1/{p} of a period of the hexagonal torus: {len(pts)},",
            f"kept by the 120 degree turn: {len(fix)}",
        )


# ---------- C. IIB on T6/(rho', theta) with tau fixed ----------
RHO = (1, -1, 1, -1)  # thirds of a turn in planes 1, 2, 3 and in the IIB torus (tau)
THETA = (1, 1, 1, 0)


def chi_orbifold(shift):
    """Orbifold Euler number of T8/(Z3 x Z3); shift: rho also moves plane 1 by a fixed point."""

    # an element: (rotation class r in Z3, translation u in units of the fixed points) per plane.
    # z -> w^r z + u f; fixed points of the plane are j f, j in Z3, and w f = f mod lattice.
    def elem(a, b):
        return [
            ((a * RHO[i] + b * THETA[i]) % 3, (a * shift) % 3 if i == 0 else 0) for i in range(4)
        ]

    total = Fr(0)
    for g, h in itertools.product(itertools.product(range(3), repeat=2), repeat=2):
        chi = 1
        for (r, u), (s, v) in zip(elem(*g), elem(*h), strict=False):
            if r == s == 0:
                chi *= 0  # a whole torus (or nothing): Euler number zero
                continue
            # fixed points of one rotated element: z = (u f + lattice)/(1 - w^r). Three of them.
            # They are common to both iff the commuting partner does not permute them.
            if r and s:
                k = 1 if s == r else 2
                chi *= 3 if (v - k * u) % 3 == 0 else 0
            else:
                w = v if s == 0 else u
                chi *= 3 if w == 0 else 0
        total += chi
    return total / 9


def invariant_hodge():
    """Untwisted (p, q) forms of T8 kept by rho and theta (translations act trivially)."""
    out = Counter()
    for p in range(5):
        for q in range(5):
            for i in itertools.combinations(range(4), p):
                for j in itertools.combinations(range(4), q):
                    if all(
                        (sum(k[x] for x in i) - sum(k[x] for x in j)) % 3 == 0 for k in (RHO, THETA)
                    ):
                        out[p, q] += 1
    return out


def supersymmetry(group):
    """Kept spinors of both hands on the eight directions, in units of N = 1 in four dimensions."""
    lift = {"rho": (1, -1, 1, -1), "theta": (1, 1, -2, 0)}
    n = 0
    for s in itertools.product((1, -1), repeat=4):
        if all(sum(a * b for a, b in zip(s, lift[k], strict=False)) % 6 == 0 for k in group):
            n += 1
    return n / 2  # supersymmetries in four dimensions


def report_c():
    print(
        "supersymmetries: rho",
        supersymmetry(["rho"]),
        " theta",
        supersymmetry(["theta"]),
        " both",
        supersymmetry(["rho", "theta"]),
    )
    chi3 = Fr(8 * 81, 3)
    print(
        "N = 3 case T6/rho: chi",
        chi3,
        "three-branes chi/24 =",
        chi3 / 24,
        "; from 27 points of -1/3:",
        Fr(27, 3),
    )
    for shift in (0, 1):
        chi = chi_orbifold(shift)
        print("shift", shift, "chi", chi, "three-branes", chi / 24)
    print("   with the shift, from the S-fold points: 27/3 = 9 points of -1/3:", Fr(9, 3))
    pts = list(itertools.product(range(3), repeat=3))
    orb = {min((((j + k) % 3), a, b) for k in range(3)) for j, a, b in pts}
    print("   points kept by theta:", len(pts), "-> after rho':", len(orb))
    print(
        "   variants +1/3 at n points: three-branes left",
        {n: str(3 - Fr(2 * n, 3)) for n in range(0, 10, 3)},
    )
    h = invariant_hodge()
    print("   untwisted h11, h21, h31, h22:", h[1, 1], h[2, 1], h[3, 1], h[2, 2])


# ---------- D. the theory on the three-branes ----------
def report_d():
    # nodes 0, 1, 2 = SU(3); families i: X_i (3, 3bar, 1), Y_i (1, 3, 3bar), Z_i (3bar, 1, 3)
    n, fam = 3, 3
    arrows = [(a, (a + 1) % 3) for a in range(3)] * fam
    print("SU(3)^3 anomalies", [n * sum((a == k) - (b == k) for a, b in arrows) for k in range(3)])
    print(
        "one-loop b = 3N - N_f:",
        [3 * n - n * Fr(sum((a == k) + (b == k) for a, b in arrows), 2) for k in range(3)],
    )
    print("same theory with f families: b =", {f: 9 - 3 * f for f in range(1, 6)})
    eps = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        eps[p] = np.linalg.det(np.eye(3)[list(p)])
    rng = np.random.default_rng(1)
    v = rng.normal(size=3) + 1j * rng.normal(size=3)
    s = np.linalg.svd(np.einsum("ijk,k->ij", eps, v), compute_uv=False)
    print("quark masses with one Higgs, any mixture of the three:", np.round(s / s[0], 12))
    im = sqrt(3) / 2
    print(
        "1/alpha: whole three-brane",
        round(im, 4),
        " each SU(3) at the point",
        round(im / 3, 4),
        " alpha",
        round(1 / im, 4),
        round(3 / im, 4),
    )
    copies = [round(x / im, 1) for x in (24, 25, 40)]
    print("whole-brane copies needed for 1/alpha = 24, 25, 40:", copies)
    print("Gamma_0(3) point: Im = 1/(2 sqrt 3) =", round(1 / (2 * sqrt(3)), 4))
    # pull of the common size with everything else fixed: K = -3 ln(T + Tbar), M_s/M_P ~ T^(-3/4)
    al = -Fr(3, 4) * 2  # over sqrt 3
    al2 = al * al / 3
    print("size: alpha^2 =", al2, " gamma - 1 =", round(float(-2 * al2 / (1 + al2)), 3))


if __name__ == "__main__":
    for part in (report_a, report_b, report_c, report_d):
        print("==", part.__name__)
        part()
