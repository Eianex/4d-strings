# ruff: noqa: E501, N803, N806
r"""Forces, proton and masses of the extra pairs in one set of inequalities (task triangle).

One loop.  A pair p of mass m_p has L_p = ln(M_s / m_p) >= 0.  The two combinations of 1/alpha that do not see the string coupling (levels 2, 2, 10/3) give two equations
    sum k_p L_p = T1 = - pi F1,   sum l_p L_p = T2 = 2 pi F2,   F1 = 1/a2 + 1/aY - (8/3)/a3,   F2 = 1/a2 - 1/a3   of the light spectrum alone, run to M_s
with the integers k, l of relations-3 (R8446).  With 0 <= L_p <= cap_p they have a solution if and only if, for every edge normal v of the polygon spanned by the vectors (k_p, l_p),
    v.T <= sum_p max(0, v.(k_p, l_p)) cap_p.
FACETS lists the normals with v.T > 0 (the opposite ones are empty statements).  An error of size eps in each 1/alpha (string thresholds, miss) weakens each by weight(v) eps.
Couplings of one extra pair to the light fields: every cubic invariant is listed from the gauge numbers, and baryon and lepton number are looked for as symmetries.
"""

import itertools
import sys
from fractions import Fraction as Fr
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from relations3_forces import INV, LEVEL, MZ, SM, SUSY  # noqa: E402

# (b3, b2, bY) of a vector-like pair (one real field for 8 and W); f, t, n: the exotic pairs of T3 (6Y = 3 singlet, 6Y = 1 triplet, 6Y = 0 doublet)
B = {"Q": (2, 3, Fr(1, 3)), "u": (1, 0, Fr(8, 3)), "d": (1, 0, Fr(2, 3)), "L": (0, 1, 1), "e": (0, 0, 2), "8": (3, 0, 0), "W": (0, 2, 0), "f": (0, 0, Fr(1, 2)), "t": (1, 0, Fr(1, 6)), "n": (0, 1, 0)}
KL = {p: ((Fr(8, 3) * b[0] - b[1] - b[2]) / 2, Fr(b[1] - b[0])) for p, b in B.items()}
STANDARD = "QudLe8W"
FACETS = {"k-l": (1, -1), "k": (1, 0), "k+l": (1, 1), "-l": (0, -1), "3k+4l": (3, 4), "2k+l": (2, 1)}
YEAR, HBAR = 3.156e7, 6.582e-25


def dot(v, p):
    return v[0] * KL[p][0] + v[1] * KL[p][1]


def normals(kinds=STANDARD):
    """All edge normals of the polygon spanned by the vectors of the kinds, as primitive integer pairs (one sign each)."""
    out = set()
    for p in kinds:
        k, l = KL[p]  # noqa: E741
        d = np.lcm(k.denominator, l.denominator)
        a, b = int(l * d), int(-k * d)
        g = np.gcd(a, b)
        a, b = a // g, b // g
        out.add((a, b) if (a, b) > (0, 0) else (-a, -b))
    return out


def weight(v):
    """Largest change of v.T for errors of at most 1 in each of the three 1/alpha."""
    return pi * (abs(2 * v[1] - v[0]) + abs(v[0]) + abs(Fr(8, 3) * v[0] - 2 * v[1]))


def string_mass(x):
    return 5.27e17 * sqrt(4 * pi / x)


# slopes of the superpartners (b3, b2, bY): one-loop, above their mass
PARTNERS = {"gluino": (2, 0, 0), "wino": (0, Fr(4, 3), 0), "higgsino": (0, Fr(2, 3), Fr(2, 3)), "second Higgs": (0, Fr(1, 6), Fr(1, 6)), "sfermions": (2, 2, Fr(10, 3))}


def target(big, ms, inv=INV, partners=None):
    """(T1, T2) of the light spectrum at the string scale big; partners: {name: mass} for the superpartners not at ms."""
    r = inv - SM * log(big / MZ) / 2 / pi
    for p, b in PARTNERS.items():
        m = (partners or {}).get(p, ms)
        if m is not None:
            r = r - np.array([float(z) for z in b]) * log(big / m) / 2 / pi
    return np.array([-pi * (r[1] + r[2] - 8 / 3 * r[0]), 2 * pi * (r[1] - r[0])])


def need(big, ms, caps, facet, eps=0.0, **k):
    """v.T minus what the kinds in caps (total logarithms at most) can give: what is left for the others, less the allowance for errors."""
    v = FACETS[facet]
    return float(np.dot(v, target(big, ms, **k)) - sum(max(0, dot(v, p)) * c for p, c in caps.items()) - float(weight(v)) * eps)


def least_miss(caps, ms, xs=None, light=None, **k):
    """Lower bound on the miss of the three 1/alpha for pairs with total logarithms between 0 and caps(M_s); caps, light: functions of M_s giving {kind: logarithm}.  light is fixed, caps free."""
    best = 99.0, None
    for x in np.arange(1, 25.01, 0.25) if xs is None else xs:
        big = string_mass(x)
        c, f = caps(big), light(big) if light else {}
        T = target(big, ms, **k)
        for q, n in f.items():
            T = T - n * np.array([float(z) for z in KL[q]])
        got = max((float((np.dot(v, T) - sum(max(0, dot(v, p)) * z for p, z in c.items())) / float(weight(v))), s) for v0 in normals(set(STANDARD) | set(c)) for s, v in ((1, v0), (-1, (-v0[0], -v0[1]))))
        if got[0] < best[0]:
            best = max(got[0], 0.0), float(x)
    return best


# ---------------------------------------------------------------- proton
def amplitude(years):
    """Largest coefficient (GeV^-2) of a four-fermion operator for a lifetime, matrix element 0.1 GeV^2 (as in m15_physics_sixth.py)."""
    return sqrt(HBAR / (years * YEAR) / (0.938 / 32 / pi)) / 0.1


def mass6(coupling2, years=5.9e33):
    """Least mass of a d pair whose scalar gives (Q L)(u d)* with this product of couplings."""
    return sqrt(coupling2 / amplitude(years))


def mass5(ms, tanb, years=5.9e33):
    """Least mass of a d pair with the couplings of the Higgs triplet of SU(5), from the lifetime formula of 1304.3651 (superpartners and higgsino at ms; A_R = 0.1)."""
    s2 = 2 * tanb / (1 + tanb**2)
    return 1e16 * 1e5 / ms * sqrt(years / 4e35) / s2**2


def yukawa2(tanb):
    """f_s f_d V_ud with running masses at M_Z, 55 and 2.8 MeV: product of couplings of (s nu)(u d)*."""
    return 0.055 * 0.0028 / 174.1**2 * (1 + tanb**2) * 0.974


# ---------------------------------------------------------------- couplings of one pair to the light fields
LIGHT = {"q": (3, 2, 1), "uc": (-3, 1, -4), "dc": (-3, 1, 2), "l": (1, 2, -3), "ec": (1, 1, 6), "hu": (1, 2, 3), "hd": (1, 2, -3)}  # colour, weak, 6Y
HEAVY = {"Q": ((3, 2, 1), (-3, 2, -1)), "u": ((-3, 1, -4), (3, 1, 4)), "d": ((-3, 1, 2), (3, 1, -2)), "L": ((1, 2, -3), (1, 2, 3)), "e": ((1, 1, 6), (1, 1, -6)), "8": ((8, 1, 0),), "W": ((1, 3, 0),)}


def invariant(fs):
    """Is there a non-zero cubic invariant of the superfields fs = [(name, (c, w, y))]?  Repeated identical fields: the total symmetry is checked."""
    c, w, y = zip(*(f[1] for f in fs), strict=True)
    if sum(y):
        return False
    cs = sorted(c)
    if cs in ([1, 1, 1], [-3, 1, 3], [1, 8, 8], [-3, 3, 8], [8, 8, 8]):
        ca = 1                                                                 # symmetric when the repeated fields are equal (d symbol for 8 8 8)
    elif cs in ([3, 3, 3], [-3, -3, -3]):
        ca = -1
    else:
        return False
    ws = sorted(w)
    if ws not in ([1, 1, 1], [1, 2, 2], [2, 2, 3], [1, 3, 3], [3, 3, 3]):
        return False
    for a, b in itertools.combinations(range(3), 2):
        if fs[a][0] == fs[b][0]:
            other = w[3 - a - b]
            wa = {2: -1 if other == 1 else 1, 1: 1, 3: 1 if other == 1 else -1}[w[a]]
            if ca * wa < 0 and fs[a][0] not in ("q", "uc", "dc", "l", "ec"):   # three families cure an antisymmetry; one heavy field cannot
                return False
    return True


def cubic(pairs):
    """Cubic terms with at least one field of the extra pairs, any number of light fields."""
    f = dict(LIGHT)
    for p in pairs:
        for i, q in enumerate(HEAVY[p]):
            f[p + "+-"[i] if len(HEAVY[p]) > 1 else p] = q
    out = []
    for s in itertools.combinations_with_replacement(sorted(f), 3):
        if any(z not in LIGHT for z in s) and invariant([(z, f[z]) for z in s]):
            out.append(s)
    return out, f


def numbers(pairs):
    """Charges (B, L) that all the terms leave unbroken with the usual values on the light fields: B alone, L alone, or neither; and whether a single exchange gives a |dB| = 1 four-fermion operator with a lepton."""
    terms, f = cubic(pairs)
    usual = {"B": {"q": Fr(1, 3), "uc": Fr(-1, 3), "dc": Fr(-1, 3)}, "L": {"l": 1, "ec": -1}}
    heavy = [z for z in f if z not in LIGHT]
    masses = [[p + "+", p + "-"] if len(HEAVY[p]) > 1 else [p, p] for p in pairs]
    one = [t for t in terms if sum(z in heavy for z in t) == 1]
    out = {}
    for name, q in usual.items():
        for label, ts in (("one", one), ("all", terms)):
            A = np.array([[sum(z == h for z in t) for h in heavy] for t in [*ts, *masses]], float)
            r = np.array([-float(sum(q.get(z, 0) for z in t)) for t in [*ts, *masses]])
            s = np.linalg.lstsq(A, r, rcond=None)[0]
            out[name, label] = bool(np.allclose(A @ s, r))
    # exchange of one heavy superfield: two trilinears joined by its mass (F term) or by its own propagator (D term)
    b = lambda t: sum(usual["B"].get(z, 0) for z in t if z in LIGHT)  # noqa: E731
    lep = lambda t: sum(usual["L"].get(z, 0) for z in t if z in LIGHT)  # noqa: E731
    quarks = lambda t: sum(z in ("q", "uc", "dc") for z in t)  # noqa: E731
    def matter(t):
        return not any(z in ("hu", "hd") for z in t)

    ops = set()
    for t, u in itertools.product(one, one):
        h, g = (next(z for z in s if z in heavy) for s in (t, u))
        a, c = (tuple(z for z in s if z in LIGHT) for s in (t, u))
        kind = "W" if [h, g] in masses or [g, h] in masses else "K" if h == g else None
        if not kind:
            continue
        db, dl = (b(a) + b(c), lep(a) + lep(c)) if kind == "W" else (b(a) - b(c), lep(a) - lep(c))
        if db:
            ops.add((kind, *sorted(((" ".join(a)), " ".join(c))), abs(db), abs(dl), quarks(a) + quarks(c) == 3 and matter(a + c)))
    return {"terms with one extra field": [" ".join(t) for t in one], "terms with two or three": [" ".join(t) for t in terms if t not in one], "symmetries kept": {f"{k[0]}, {k[1]} terms": v for k, v in out.items()}, "exchange with dB != 0 (where, vertex, vertex, |dB|, |dL|, four matter fields)": sorted(ops)}
