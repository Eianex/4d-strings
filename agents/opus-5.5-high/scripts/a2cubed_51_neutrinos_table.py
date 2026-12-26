# ruff: noqa: E501
"""Family-independent discrete symmetries of the supersymmetric Standard Model, operators and anomalies (a2cubed-51-neutrinos).

Z_N with W neutral, Yukawas and mu allowed. A hypercharge shift puts q(Q) = 0; then h = q(Hu), l = q(L) fix the rest:
u = -h, d = h, Hd = -h, e = h - l. Charges of the operators: udd h; QLd, LLe, LHu l + h; QQQL l; uude -l;
QQu*e* and QLu*d* +-l; LLHuHu 2 (l + h).
Anomalies: colour 0 always; weak 3 l = 0 mod N; the rest (gravity, cubic) from the eta invariants of the two generators of
Omega_5^Spin(B Z_n), n = 3^v or 4 (Hsieh 1808.02881, eqs 2.10, 2.11): the 3-part and the 2-part of N separately.
Singlets that can have a mass (0, N/2, pairs +-s) never help; the table gives the smallest set of massless chiral singlets.
Run: python FILE
"""

import itertools
from functools import lru_cache
from math import gcd

import numpy as np


@lru_cache(None)
def eta(n, a1, a2, s):
    """eta invariant of a left-handed Weyl fermion of charge s on X(n; a1, a2), modulo 1 (eq. 2.10); n odd or even."""
    tot = 0
    for k in range(1, n):
        z = np.exp(2j * np.pi * k / n)
        half = z ** ((a1 + a2) // 2)                                   # positive root of the determinant, a1 + a2 is even
        tot += z**s * half * (1 + z**a1) / ((1 - z**a1) ** 2 * (1 - z**a2))
    assert abs(tot.imag) < 1e-9
    return tot.real / n


def generators(n):
    if n == 2:
        return []
    if n == 3:
        return [(3, 1, 1)]
    return [(n, 1, 1), (n, 1, 5 if n % 3 == 0 else 3)]


def residue(n, charges):
    """Tuple of anomalies (mod 1) of {charge: number of Weyl fermions}; zero = free of anomaly. n is split in 2- and 3-parts."""
    out = []
    p2 = 2 ** max(k for k in range(6) if n % 2**k == 0)
    p3 = n // p2
    for p in (p2, p3):
        for g in generators(p) if p > 1 else []:
            v = sum(m * eta(*g, s % p) for s, m in charges.items())
            out.append(round((v + 1e-7) % 1, 5) % 1)
    return tuple(out)


def fermions(n, h, el):
    c = {}
    for q, m in ((0, 18), (-h, 9), (h, 9), (el, 6), (h - el, 3), (h, 2), (-h, 2)):
        c[q % n] = c.get(q % n, 0) + m
    return c


def singlets(n, h, el, most=9):
    """(three N with L Hu N allowed cancel all?, a smallest set of chiral singlets) or None."""
    base = fermions(n, h, el)

    def ok(add):
        c = dict(base)
        for s, m in add.items():
            c[s % n] = c.get(s % n, 0) + m
        return not any(residue(n, c))
    three = ok({-(el + h): 3})
    reps = range(1, (n + 1) // 2)
    if ok({}):
        return three, {}
    unit = {s: np.array(residue(n, {s: 1})) for s in reps}
    b = np.array(residue(n, base))
    for tot in range(1, most + 1):
        for v in itertools.product(range(-tot, tot + 1), repeat=len(unit)):
            if sum(map(abs, v)) == tot:
                r = b + sum(k * unit[s] for k, s in zip(v, unit, strict=True))
                if np.abs(r - np.round(r)).max() < 1e-3:
                    return three, {s: k for k, s in zip(v, unit, strict=True) if k}
    return three, None


def table(orders=(2, 3, 4, 6, 9, 12, 18)):
    rows = []
    for n in orders:
        seen = set()
        for h, el in itertools.product(range(n), repeat=2):
            if gcd(gcd(h, el), n) != 1 or (h, el) in seen:
                continue
            for k in range(1, n):
                if gcd(k, n) == 1:
                    seen.add((h * k % n, el * k % n))
            if 3 * el % n:
                continue
            lam = (el + h) % n
            three, few = singlets(n, h, el) if n <= 9 else (None, None)
            rows.append({"N": n, "h": h, "l": el, "udd": h % n == 0, "LV4": lam == 0, "QQQL": el % n == 0, "Maj": 2 * lam % n == 0,
                         "three N": three, "least": few})
    return rows


def r_symmetries(orders=range(2, 13)):
    """W of charge w != 0, mu allowed: Hd = w - h, u = w - h, d = h, e = h - l. colour = weak needs 3 l = 4 w (N even: gaugino
    charge w/2 with w even). Not checked: gravity and cubic (they need gravitino and moduli)."""
    out = []
    for n in orders:
        for w, h, el in itertools.product(range(1, n), range(n), range(n)):
            if gcd(gcd(gcd(h, el), n), w) != 1 or (n % 2 == 0 and w % 2) or (3 * el - 4 * w) % n:
                continue
            ops = {"udd": h % n == 0, "LV4": (el + h - w) % n == 0, "QQQL": (el - w) % n == 0, "uude": (2 * w - 2 * h + h + h - el - w) % n == 0,
                   "QQu*e*": (-(w - h) - (h - el)) % n == 0, "Maj": (2 * (el + h) - w) % n == 0, "LHuN*": None}
            if not (ops["udd"] or ops["LV4"] or ops["QQQL"] or ops["uude"]):
                out.append((n, w, h, el, "Majorana " + str(ops["Maj"]), "QQu*e* " + str(ops["QQu*e*"])))
    return out


NAME = {(2, 1, 0): "matter parity", (3, 0, 1): "lepton triality L3", (3, 1, 2): "baryon triality B3", (3, 1, 1): "B + L - 2Y", (3, 1, 0): "R3"}

if __name__ == "__main__":
    for s in (1, 2):
        print("control Z3: nine fermions of charge", s, "free of anomaly:", not any(residue(3, {s: 9})), "| three:", not any(residue(3, {s: 3})))
    print("control: 3 families of B3", residue(3, fermions(3, 1, 2)), "one family (count 3)", residue(3, {1: 3}))
    print(" N  h  l | udd  LV4  QQQL,uude,QQu*e*  LLHuHu | 3 N cancel | least chiral singlets | name")
    for r in table():
        f = lambda x: "yes" if x else "-"  # noqa: E731
        print(f"{r['N']:2d} {r['h']:2d} {r['l']:2d} | {f(r['udd']):4s} {f(r['LV4']):4s} {f(r['QQQL']):17s} {f(r['Maj']):6s} | {r['three N']!s:10s} | {r['least']!s:22s} | {NAME.get((r['N'], r['h'], r['l']), '')}")
    print("R symmetries with mu allowed that forbid udd, LV4, QQQL, uude (N <= 8): N, w, h, l")
    for x in [z for z in r_symmetries() if z[0] <= 8]:
        print("  ", x)
