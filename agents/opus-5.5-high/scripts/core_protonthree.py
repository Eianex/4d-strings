# ruff: noqa: E501, E741
r"""core-protonthree (R14240-R14259): does a proton that lasts ask for a clock of three because there are three families?

clocks        : exact clocks of n hours, same hour in every family, that up, down and electron masses allow, for N = 1..6 families, with the anomalies of weak, colour, gravity and the cubic one (Spin x Z_n, arXiv:1808.02881 eq. 1.2)
axion         : the same with one axion (Green-Schwarz) for levels (k3, k2)
strings DIR   : anomaly of the protections of order 2 in the strings of core_filter70.json, and the parity of the number of real weak doublets with odd hour (their mass matrix is antisymmetric)

Gauge: a multiple of 6Y makes Q neutral.  Then u = -h, d = h, l, e = h - l, nu = -(l + h).  Charge of baryon number b = -h, of lepton number lam = l + h.
"""
import json
import sys
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path


def hours(b, lam):
    """(states per family, hour, 6Y) of the left-handed fields q u d l e nu"""
    h = -b
    l = lam - h
    return [(6, 0, 1), (3, -h, -4), (3, h, 2), (2, l, -3), (1, h - l, 6), (1, -lam, 0)]


def anomalies(n, N, b, lam, nu):
    f = hours(b, lam)[:6 if nu else 5]
    one = sum(m * s for m, s, _ in f)
    three = sum(m * s**3 for m, s, _ in f)
    q, u, d, l = (x[1] for x in f[:4])
    return {"colour": N * (2 * q + u + d) % n, "weak": N * (3 * q + l) % n, "gravity": 2 * N * one % n, "cubic": (n * n + 3 * n + 2) * N * three % (6 * n),
            "Y": N * sum(m * s * y * y for m, s, y in f) % n}


def proton(n, b, lam):
    """odd lepton numbers k with p -> k leptons allowed (spin asks for an odd number)"""
    return sorted({k for k in range(-2 * n + 1, 2 * n) if k % 2 and (b - k * lam) % n == 0}, key=abs)


def clocks(top=12):
    for nu in (False, True):
        print("\nright neutrino in each family:", nu)
        for N in range(1, 7):
            row, small, bad = [], {}, []
            for n in range(2, top + 1):
                k = Counter()
                for b, lam in product(range(n), repeat=2):
                    if gcd(gcd(b, lam), n) > 1 or not (b or lam):
                        continue                                          # not a clock of n hours
                    a = anomalies(n, N, b, lam, nu)
                    assert a["colour"] == 0 and a["Y"] == -18 * a["weak"] % n
                    if a["weak"] or a["gravity"]:
                        continue
                    kind = "stops all" if not proton(n, b, lam) else "stops e+pi0 only" if (b + lam) % n else "stops no e+pi0"
                    k[kind] += 1
                    if not a["cubic"]:
                        k[kind + ", cubic too"] += 1
                    if (b + lam) % n and gcd(n, N) == 1:
                        bad.append((n, b, lam))
                    if kind == "stops all":
                        small.setdefault(n, []).append((b, lam) + (("cubic",) if not a["cubic"] else ()))
                row.append((n, dict(k)))
            assert not bad
            print(f"N = {N}: hours that forbid p -> e+ pi0:", [n for n, k in row if any(x in k for x in ("stops all", "stops e+pi0 only"))],
                  "| all decays:", [n for n, k in row if "stops all" in k], "| all decays, cubic too:", [n for n, k in row if "stops all, cubic too" in k],
                  "| none of it:", [n for n, k in row if k and set(k) <= {"stops no e+pi0", "stops no e+pi0, cubic too"}])
            n = min(small, default=None)
            print("      shortest:", n, small.get(n))
            if N == 3:
                for n, k in row:
                    print("        n =", n, k)
    print("\nbaryon number modulo N, all conditions:", [(N, [k for k, v in anomalies(N, N, 1, 0, nu).items() if v]) for N in range(2, 13) for nu in (False, True)])


def axion(top=12):
    """axion shifts by m / n of a turn: colour = k3 m, weak = k2 m.  The clock is unbroken by the axion only if m = 0"""
    for k3, k2 in ((1, 1), (2, 2), (3, 3), (1, 2), (2, 1), (3, 1)):
        out = {}
        for N in range(1, 7):
            ok = set()
            for n in range(2, top + 1):
                for b, lam in product(range(n), repeat=2):
                    a = anomalies(n, N, b, lam, True)
                    if (b + lam) % n and any((a["colour"] - k3 * m) % n == 0 and (a["weak"] - k2 * m) % n == 0 for m in range(n)):
                        ok.add(n)
            out[N] = sorted(ok)
        print("levels", (k3, k2), "hours of a clock that forbids p -> e+ pi0:", out)


def strings(D, which=("3", "34", "59", "78")):
    import core_filter70 as F
    import numpy as np
    R = dict(enumerate(json.load(open(D / "readings.json"))))            # made by core_filter70.py build DIR (40 seconds)
    for n in map(int, which):
        if n not in R:
            print(n, "not stored")
            continue
        M = F.get(R[n])
        P, W = M.P, M.w[0]
        t = np.round(P @ W).astype(int)                                  # +1, -1 in doublets
        col = np.round(P @ M.c.T).astype(int)
        up = t == 1
        tri = np.abs(col).sum(1) > 0
        real = up & ~tri & (np.abs(6 * P @ M.Y) < .02)
        assert set(t) <= {-1, 0, 1}
        rule = F.Rule(M)
        k = Counter()
        for c, s in F.search(M, 2, rule):
            k[F.name(s, 2), "weak", int(c[up].sum()) % 2, "colour", int(c[col[:, 0] == 1].sum()) % 2, "real doublets with odd hour:", "odd" if int(c[real].sum()) % 2 else "even"] += 1
        print("reading", n, R[n]["tag"], R[n]["small"], "| weak doublets", int(up.sum()), "real (6Y = 0, no colour)", int(real.sum()), flush=True)
        for x, v in sorted(k.items(), key=lambda z: z[0][0]):
            if x[0] != "1":
                print("    x", v, *x, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:] or ["clocks"]
    {"clocks": clocks, "axion": axion}[a[0]]() if a[0] != "strings" else strings(Path(a[1]), *([a[2:]] if a[2:] else []))
