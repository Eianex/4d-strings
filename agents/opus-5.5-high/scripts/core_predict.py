# ruff: noqa: E501, E741
r"""CORE-76: what every string of step three with our forces at level one says about nature  (report core-predict.md, R12220 to R12239)

light     : exact list of (colour, weak, Y) that can be massless at levels (1, 1, k_Y), for whole and fractional free charge; least mass of the others
vector    : the vector that measures the free charge, its weight at every multiple, and why k_Y = 5/3 needs SU(5) to have whole charges
strings   : the same rules tested on stored spectra (core_forces.strings, and M56 through core_check56)
gravity   : the four forces at the string scale with known particles, with superpartners, and what the extra matter must give
dilaton   : strength and least mass of the dilaton
relic     : hottest early universe that a stable fractional charge of mass M admits (estimate)
Conventions: E = h - 1 on the left, mass^2 = 4 E / alpha', M_s = 1 / sqrt(alpha') = 1.22e18 g GeV; free charge = Y + T3 made neutral in colour with quarks; reduced Planck mass 2.435e18 GeV.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts [CORE_DATA=dir] python core_predict.py <command>
"""
import sys
from collections import Counter
from fractions import Fraction as Q
from math import exp, log, pi, sqrt

H3 = {0: Q(0), 1: Q(1, 3)}                                                # weight of colour 1 and 3 at level 1 (nothing else exists there)
H2 = {0: Q(0), 1: Q(1, 4)}                                                # weak 1 and 2
MP = 2.435e18


def weight(t, d, Y, k=Q(5, 3)):
    return H3[t] + H2[d] + Y * Y / k


def free(t, d, Y):
    """free charge mod 1 of a state (triplet t = 1, doublet d = 1): binding a triplet 3 with two quarks 3 of charge 2/3 adds 4/3"""
    return (Y + Q(d, 2) + Q(4, 3) * t) % 1


def table(N, k=Q(5, 3), top=Q(1)):
    """all (t, d, Y) of weight <= top whose free charge is a multiple of 1/N; triplets only (antitriplets are the antiparticles)"""
    out = []
    for t in (0, 1):
        for d in (0, 1):
            for n in range(-60 * N, 60 * N):
                Y = Q(n, N) - Q(d, 2) - Q(4, 3) * t
                if weight(t, d, Y, k) <= top and (t or Y >= 0):
                    out.append((t, d, Y, weight(t, d, Y, k)))
    return out


def light():
    NAME = {(0, 0, Q(0)): "neutral", (0, 0, Q(1)): "e", (0, 1, Q(1, 2)): "L, Higgs", (1, 0, Q(-1, 3)): "d", (1, 0, Q(2, 3)): "u", (1, 1, Q(1, 6)): "Q", (1, 1, Q(-5, 6)): "X of SU(5)"}
    print("k_Y = 5/3, whole free charge: every possible light particle (and its antiparticle)")
    T = table(1)
    for t, d, Y, h in T:
        print("   colour", "3" if t else "1", "weak", "2" if d else "1", "Y", Y, "| charges", ", ".join(str(q) for q in ([Y + Q(1, 2), Y - Q(1, 2)] if d else [Y])), "| weight", h, "|", NAME.get((t, d, Y), "NEW"))
    assert {x[:3] for x in T} == set(NAME)
    for N in (2, 3, 6):
        new = [x for x in table(N) if free(*x[:3])]
        print(f"free charges in 1/{N}: {len(new)} more;", "colour singlets:", sorted({abs(q) for t, d, Y, _ in new if not t for q in ([Y + Q(1, 2), Y - Q(1, 2)] if d else [Y])}))
    print("what is excluded, its weight at 5/3, least mass in M_s, and the k_Y from which it would fit")
    for n, t, d, Y in (("charge 2, no weak force", 0, 0, Q(2)), ("weak doublet with charges 1 and 2", 0, 1, Q(3, 2)), ("quark doublet with charges 5/3 and 2/3", 1, 1, Q(7, 6)), ("quark of charge -4/3, no weak force", 1, 0, Q(-4, 3)), ("quark of charge 5/3, no weak force", 1, 0, Q(5, 3))):
        h = weight(t, d, Y)
        print(f"   {n}: weight {h}, mass >= {2 * sqrt(h - 1):.2f} M_s, k_Y >= {Y * Y / (1 - H3[t] - H2[d])}")
        assert h > 1
    print("   colour 6, weak 3 with charge, weak 4: do not exist at level 1.  Colour 8 and weak 3 with Y = 0: only the force carriers' own currents, weight 1")


def vector():
    print("v.p = free charge mod 1; v^2 = k_Y/2 + k_2/2 + 2 k_3/3:")
    for n, kY, k2, k3 in (("our levels", Q(5, 3), 1, 1), ("M54", Q(7, 3), 1, 1), ("M30", Q(3), 1, 1), ("M46, M47", Q(3, 2), 1, 1), ("k_Y 11/3", Q(11, 3), 1, 1), ("k_Y 17/3", Q(17, 3), 1, 1), ("M51", Q(10, 3), 2, 2)):
        v = kY / 2 + Q(k2, 2) + Q(2 * k3, 3)
        print(f"   {n}: v^2 = {v}", "-> whole charges possible" + (", but v is then a massless force carrier: SU(5)" if v == 2 else "") if v.denominator == 1 and v % 2 == 0 else "-> fractional charges are certain")
    print("least weight of n v at 5/3 (n v, minus colour and weak roots):")
    for n in range(1, 7):
        t, d, Y = n * 1 % 3, n % 2, Q(5 * n, 6)
        h = H3[1 if t else 0] + H2[d] + Y * Y * Q(3, 5)
        print(f"   n = {n}: Y {Y}, weight {h}")
        assert h.denominator == 1


def strings():
    import numpy as np
    from core_forces import DATA
    from core_forces import strings as stored
    rows = []
    for name, M, _ in stored():
        c, w = np.array(M.c), np.array(M.w)
        c = c if c.ndim == 2 else c[None]
        w = w.ravel()
        kY = 2 * float(M.Y @ M.Y)
        # two simple colour roots at 120 degrees
        a = c[0]
        b = next(x for x in np.vstack([c, -c]) if abs(x @ a + 1) < 1e-6)
        rows.append((name, kY, [(round(float(p @ a)), round(float(p @ b)), round(float(p @ w)), float(p @ M.Y)) for p in M.P]))
    import core_check56
    core_check56.DATA = DATA
    M = core_check56.M56()
    rows.append(("M56", 5 / 3, [((o := M.ours(p))[0][0], o[0][1], o[1], float(o[2])) for _, p, m in M.P for _ in range(m)]))
    for name, kY, S in rows:
        bad, fr, hmax, kinds = 0, Counter(), 0, set()
        for a, b, w, y in S:
            t = (a - b) % 3
            col = abs(a) + abs(b) + abs(a + b)                          # 0 or 2 for singlets and triplets
            bad += col not in (0, 2) or abs(w) > 1
            h = (1 / 3 if col else 0) + (1 / 4 if w else 0) + y * y / kY
            hmax = max(hmax, h)
            f = (y + w / 2 + (4 / 3 if t == 1 else 2 / 3 if t == 2 else 0)) % 1
            fr[str(Q(f).limit_denominator(60) % 1)] += 1
            if min(f, 1 - f) < 1e-3:
                kinds.add((min(t, 1), abs(w), str(Q(y if t < 2 else -y).limit_denominator(60)) if t else str(Q(abs(y)).limit_denominator(60))))
        print(f"{name}: k_Y {Q(kY).limit_denominator(60)}, {len(S)} massless fermion components | outside colour 1, 3 or weak 1, 2: {bad} | greatest weight of ours {hmax:.4f} | free charge mod 1 {dict(sorted(fr.items()))} | whole ones {sorted(kinds)}")
        assert not bad and hmax < 1 + 1e-6
        if abs(kY - 5 / 3) < 1e-3:
            assert kinds <= {(0, 0, "0"), (0, 0, "1"), (0, 1, "1/2"), (1, 0, "-1/3"), (1, 0, "2/3"), (1, 1, "1/6"), (1, 1, "-5/6")}


MZ, INV = 91.19, (59.0, 29.6, 8.45)                                       # 1/alpha_i(M_Z), alpha_1 with the factor 5/3
B_SM, B_SUSY = (41 / 10, -19 / 6, -7), (33 / 5, 1, -3)


def run(ms, M):
    """1/alpha_i(M), one loop: known particles, and superpartners with a second Higgs from ms (None: never)"""
    if ms is None:
        return [a - b / (2 * pi) * log(M / MZ) for a, b in zip(INV, B_SM, strict=True)]
    return [a - b / (2 * pi) * log(ms / MZ) - c / (2 * pi) * log(M / ms) for a, b, c in zip(INV, B_SM, B_SUSY, strict=True)]


def gravity():
    print(f"M_s = g M_P / 2 = {MP / 2:.3g} g GeV, so alpha = 8 G M_s^2 ; one loop: the forces meet at 5.27e17 g GeV")
    for n, ms in (("known particles only", None), ("superpartners at 1e3 GeV", 1e3), ("superpartners at 1e7 GeV", 1e7), ("superpartners at 1e10 GeV", 1e10)):
        M = 5e17
        for _ in range(60):
            x = run(ms, M)
            M = 5.27e17 * sqrt(4 * pi / x[1])                             # g read from the weak force
        lo, hi = 1e3, 1e30
        for _ in range(200):
            m = sqrt(lo * hi)
            y = run(ms, m)
            lo, hi = (m, hi) if y[1] > y[2] else (lo, m)
        x23 = run(ms, lo)
        print(f"   {n}: string scale {M:.2g} GeV, 1/alpha = {x[0]:.1f}, {x[1]:.1f}, {x[2]:.1f}, spread {max(x) - min(x):.1f} | weak and strong meet at {lo:.1e} (1/alpha {x23[1]:.1f}, hypercharge {x23[0]:.1f}); the string scale for that alpha is {5.27e17 * sqrt(4 * pi / x23[1]):.1e}")
        # extra matter must change the differences by these amounts: sum over extra pairs of (db_i - db_j) ln(M/m) = 2 pi (difference)
        print(f"      extra matter must give sum (db_1 - db_2) ln(M/m) = {2 * pi * (x[0] - x[1]):.0f} and sum (db_3 - db_2) ln(M/m) = {2 * pi * (x[2] - x[1]):.0f}")


def dilaton():
    a = 1 / 25
    Ms = MP / 2 * sqrt(4 * pi * a)
    print("force relative to gravity = 2 beta^2, beta = M_P d ln(mass)/d phi = sqrt2 d ln(mass)/d ln(alpha)")
    for n, e in (("least: only 2 pi/(9 alpha), three light quarks, all thresholds fixed", 2 * pi / 9 / a), ("same with masses that follow M_s", .5 + 2 * pi / 9 / a), ("one b all the way, ln(M_s / 0.3 GeV)", .5 + log(Ms / .3))):
        print(f"   {n}: d ln(proton mass)/d ln(alpha) = {e:.1f}, force {4 * e * e:.0f} times gravity")
    hc = 1.9733e-7                                                        # eV m
    print(f"range below 38.6 micrometres -> mass above {hc / 38.6e-6 * 1e3:.1f} meV")
    # width into the 12 light force carriers: phi F^2 sqrt2 / (4 M_P)
    c = 12 * 2 / (64 * pi)
    gs = 10.75
    T = 4.1e-3
    m = ((T / (90 / pi**2 / gs)**.25)**2 / MP * MP**2 / c)**(1 / 3)
    print(f"width {c:.3f} m^3/M_P^2 ; decays before the light nuclei form (4.1 MeV) if m > {m / 1e3:.0f} TeV")
    print("if alpha drifted: d ln(Lambda_QCD)/d ln(alpha_em) =", round(2 * pi / 9 / a / (8 / 3 * 25 / 137), 0), "(unified value alpha = 1/25, all thresholds fixed)")


def relic():
    # pairs made at temperature T << M: Y = <sigma v> neq^2 / (s H) x T/(2M), sigma v = 10 pi a^2 / M^2, 4 spin states
    a, gs, lim = 1 / 25, 200, 1.17e-22 * 8.7e-11
    for M in (1e4, 1e8, 1e12, 1e16, 7e17):
        lo, hi = 1.0, 200.0
        for _ in range(100):
            x = (lo + hi) / 2                                             # x = M/T
            Tt = M / x
            n = 4 * (M * Tt / 2 / pi)**1.5 * exp(-x)
            Y = 10 * pi * a * a / M**2 * n * n / (2 * pi**2 / 45 * gs * Tt**3) / (sqrt(pi**2 * gs / 90) * Tt**2 / MP) / (2 * x)
            lo, hi = (x, hi) if Y > lim else (lo, x)
        print(f"   mass {M:.0e} GeV: hottest temperature about {M / hi:.1e} GeV (M/T = {hi:.0f})")


if __name__ == "__main__":
    for c in sys.argv[1:]:
        print("==", c)
        globals()[c]()
