# ruff: noqa: E501, E741
r"""Which finite symmetries fit our world, for every level of hypercharge  (task target-symmetry, part 1)

Classes are fractions of a turn: Q, u, d, L, e, Hu, Hd (left-handed superfields) and t (the superpotential W); the gaugino has t/2.  One class for each kind of matter: with full mixing this is forced (R8283).
IMPOSED: the terms Q u Hu, Q d Hd, L e Hd and L L Hu Hu fit in W; one axion with the levels k3 = k2 = 1 and k_Y; three families, one Higgs pair; the extra pairs take mass from W, except those listed in `pairs` (mass from K).
ANOMALY without dividing by anything: for every two allowed magnetic fluxes m, m' (whole on all charged states)
      sum over left-handed fermions of phase (r.m)(r.m') = delta F(m, m')  mod 1,     F = m3.m3' + m2.m2' + (3 k_Y / 5) mY.mY'.
With h = 1/3 + 1/4 + k_Y/4 (weight of the current that measures whole charges) the states of the string have charges in units 1/D, D = least n with n^2 h whole; the fluxes are those with b1 + b2 = 0 mod D.
Every class is taken modulo hypercharge: 6 Y in units 1/N is a symmetry of all terms without anomaly and moves Q by one unit, so Q = 0.
Run: python FILE  -> data/target_symmetry_algebra.json (those with a neutral mu; the rest is printed as counts)
"""
import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

E5 = [tuple(int(i == j) for j in range(5)) for i in range(5)]
KINDS = ("Q", "u", "d", "L", "e", "Hu", "Hd")


def add(*v):
    return tuple(map(sum, zip(*v, strict=True)))


def neg(v):
    return tuple(-x for x in v)


REP = {"Q": [add(E5[i], E5[a]) for i in range(3) for a in (3, 4)], "u": [add(E5[i], E5[j]) for i, j in ((0, 1), (0, 2), (1, 2))], "e": [add(E5[3], E5[4])],
       "d": [neg(E5[i]) for i in range(3)], "L": [neg(E5[a]) for a in (3, 4)], "Hd": [neg(E5[a]) for a in (3, 4)], "Hu": [E5[a] for a in (3, 4)],
       "g": [add(E5[i], neg(E5[j])) for i in range(3) for j in range(3) if i != j] + [add(E5[3], neg(E5[4])), add(E5[4], neg(E5[3]))]}
OPS = {"mu": {"Hu": 1, "Hd": 1}, "LHu": {"L": 1, "Hu": 1}, "udd": {"u": 1, "d": 2}, "QdL": {"Q": 1, "d": 1, "L": 1}, "LLe": {"L": 2, "e": 1}, "QQQL": {"Q": 3, "L": 1}, "uude": {"u": 2, "d": 1, "e": 1}}
LEVELS = [Fr(5, 3), Fr(2), Fr(8, 3), Fr(3), Fr(11, 3), Fr(14, 3), Fr(17, 3)]
PAIRS = ((), ("d",), ("Q",), ("u",), ("L",), ("e",), ("L", "e"))
ORDERS = (2, 3, 4, 6, 8, 9, 12)


def denominator(kY):
    h = Fr(1, 3) + Fr(1, 4) + kY / 4
    return next(n for n in range(1, 100) if (n * n * h).denominator == 1)


def form(m, n, kY):
    a, b, c, d = Fr(sum(m[:3]), 3), Fr(sum(n[:3]), 3), Fr(sum(m[3:]), 2), Fr(sum(n[3:]), 2)
    s = sum((x - a) * (y - b) for x, y in zip(m[:3], n[:3], strict=True)) + sum((x - c) * (y - d) for x, y in zip(m[3:], n[3:], strict=True))
    return s + 3 * kY / 5 * (3 * a * b + 2 * c * d)


def table(kY):
    """Rows (index of each kind, form) for all pairs of basis fluxes."""
    D = denominator(kY)
    f = [(1, -1, 0, 0, 0), (0, 1, -1, 0, 0), (0, 0, 0, 1, -1), (0, 0, -D, D, 0)]
    out = []
    for m, n in itertools.combinations_with_replacement(f, 2):
        q = {k: sum(sum(x * y for x, y in zip(r, m, strict=True)) * sum(x * y for x, y in zip(r, n, strict=True)) for r in v) for k, v in REP.items()}
        F = form(m, n, kY)
        assert F.denominator == 1, (kY, m, n, F)
        out.append((q, int(F)))
    return out


def universal(c, t, N, pairs, tab):
    """Is there a real delta with s = delta F mod 1 in every row?  s in units 1/M, M = 2 N."""
    M = 2 * N
    rows = []
    for q, F in tab:
        s = sum((1 if k in ("Hu", "Hd") else 3) * q[k] * (2 * c[k] - t) for k in KINDS) + q["g"] * t - 2 * t * sum(q[p] for p in pairs)
        rows.append((s, F))
    if any(F == 0 and s % M for s, F in rows):
        return False
    s0, F0 = min((r for r in rows if r[1]), key=lambda r: abs(r[1]))
    return any(all(((s0 + n * M) * F - s * F0) % (M * F0) == 0 for s, F in rows) for n in range(abs(F0)))


def solutions(kY, N, pairs, tab):
    """(t, classes of the operators minus t) -> classes, all in units 1/N."""
    out = {}
    for t, hu, hd, L in itertools.product(range(N), repeat=4):
        if (2 * L + 2 * hu - t) % N:
            continue
        c = {"Hu": hu, "Hd": hd, "Q": 0, "L": L, "u": (t - hu) % N, "d": (t - hd) % N, "e": (t - L - hd) % N}
        inv = tuple((sum(n * c[k] for k, n in o.items()) - t) % N for o in OPS.values())
        if (t, inv) not in out and universal(c, t, N, pairs, tab):
            out[t, inv] = c
    return out


def relation(kY, pairs, tab):
    """Whole numbers (A, B) of the only consequence without matter classes:  A (Hu + Hd) = B t  mod 1  (integer combinations of the rows and of 2L + 2Hu = t that kill Q, L and delta)."""
    c = {"Q": (1, 0, 0, 0, 0), "L": (0, 1, 0, 0, 0), "Hu": (0, 0, 1, 0, 0), "Hd": (0, 0, 0, 1, 0), "u": (-1, 0, -1, 0, 1), "d": (-1, 0, 0, -1, 1), "e": (0, -1, 0, -1, 1)}
    M = [[0, 4, 0, 4, 0, -2]]                                          # columns Q, L, F, Hu, Hd, t; everything doubled
    for q, F in tab:
        r = [0] * 5
        for k in KINDS:
            m = (1 if k in ("Hu", "Hd") else 3) * q[k]
            r = [x + 2 * m * y for x, y in zip(r, c[k], strict=True)]
            r[4] -= m
        r[4] += q["g"] - 2 * sum(q[p] for p in pairs)
        M.append([r[0], r[1], F, *r[2:]])
    top = 0
    for j in range(5):                                                  # rows in echelon form with whole numbers
        while True:
            nz = [i for i in range(top, len(M)) if M[i][j]]
            if not nz:
                break
            p = min(nz, key=lambda i: abs(M[i][j]))
            M[top], M[p] = M[p], M[top]
            for i in range(top + 1, len(M)):
                f = M[i][j] // M[top][j]
                M[i] = [x - f * y for x, y in zip(M[i], M[top], strict=True)]
            if not any(M[i][j] for i in range(top + 1, len(M))):
                top += 1
                break
    left = [r[3:] for r in M if not any(r[:3]) and any(r[3:])]
    assert len(left) == 1 and left[0][0] == left[0][1], left
    a, b = Fr(left[0][0], 2), Fr(-left[0][2], 2)
    return (a, b) if a > 0 else (-a, -b)


def main():
    res = []
    print("whole consequence of the anomalies: A (Hu + Hd) = B t; a neutral mu asks for B t whole")
    for kY in LEVELS:
        print(f"  k_Y {kY!s:5s}", "  ".join("{} {}:{}".format("".join(p) or "-", *relation(kY, p, table(kY))) for p in PAIRS))
    for kY in LEVELS:
        tab = table(kY)
        for p in PAIRS:
            seen = set()
            for N in ORDERS:
                for (t, inv), c in solutions(kY, N, p, tab).items():
                    key = (Fr(t, N), tuple(Fr(x, N) for x in inv))
                    if key in seen:
                        continue
                    seen.add(key)
                    in_w = [k for k, x in zip(OPS, inv, strict=True) if x == 0]
                    if set(in_w) - {"mu"}:                              # one of the protected operators is a term of W
                        continue
                    mu = "in W" if "mu" in in_w else "neutral" if (inv[0] + t) % N == 0 else "charged"
                    # an SU(5) form exists when some multiple z of hypercharge (1, -4, 6 | 2, -3) makes Q = u = e and d = L
                    su5 = any((z - c["u"] + 4 * z) % N == 0 and (z - c["e"] - 6 * z) % N == 0 and (c["d"] + 2 * z - c["L"] + 3 * z) % N == 0 for z in range(N))
                    res.append({"kY": str(kY), "D": denominator(kY), "pairs": "".join(p), "N": N, "t": str(Fr(t, N)), "mu": mu, "SU(5) form": su5, "classes x N": c, "in K": [k for k, x in zip(OPS, inv, strict=True) if (x + t) % N == 0]})
    out = Path(__file__).parents[1] / "data/target_symmetry_algebra.json"
    out.write_text(json.dumps([x for x in res if x["mu"] == "neutral"], separators=(",", ":")))
    for mu in ("neutral", "in W", "charged"):
        print("\nmu", mu, "(order N, t): number of symmetries, * = all of SU(5) form")
        for kY in LEVELS:
            for p in PAIRS:
                r = [x for x in res if x["kY"] == str(kY) and x["pairs"] == "".join(p) and x["mu"] == mu]
                n, s = Counter((x["N"], x["t"]) for x in r), Counter((x["N"], x["t"]) for x in r if x["SU(5) form"])
                print(f"  k_Y {kY!s:5s} pairs with mass from K {''.join(p) or '-':3s}", "  ".join(f"Z{N} t={t}: {m}{'*' if s[N, t] == m else ''}" for (N, t), m in sorted(n.items())) or "none")


if __name__ == "__main__":
    main()
