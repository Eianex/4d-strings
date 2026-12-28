# ruff: noqa: E501, E741, N803, N806
r"""Explicit charges that meet the relation, and explicit charges that evade it (task relations-6).  Field theory with one universal axion, not a string spectrum.

discrete  one class per kind of matter, order 3 for the class t of W, mu and one d pair (D, Db) neutral (mass from K), Db in the class of the light d so that it can decay: proton operators of dimension 4, 5, 6 and one exchange of the pair.
model     X charges of one anomalous U(1): phi has charge -1, every mass from W is phi^n / M_s^n with whole n >= 0, coefficients 1; mu and the light d pair neutral, mass m_S.
          Anomalies: colour, weak, Y universal; Y X X = 0 (through the way the charge of the heavy Q pair is shared); gravity and X^3 with neutral singlets.
count     how many whole choices close the three forces within 1 (coefficients 1): what is chosen against what is reproduced.
evade     the same charges with chi of charge +1 and one more d pair and one more L pair whose masses use chi^k: every anomaly condition holds, W is holomorphic, phi chi is neutral and cannot stand alone in W (3 t = 0, t != 0), and J = (phi chi / M_s^2)^(-k).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations6_model.json)
"""

import itertools
import json
from fractions import Fraction as Fr
from math import exp, log, pi, sqrt

import numpy as np
from relations3_forces import INV, MZ, SM
from relations6 import DATA, FIELD
from triangle import KL, B, string_mass, target

Y = {"Q": Fr(1, 6), "u": Fr(-2, 3), "d": Fr(1, 3), "L": Fr(-1, 2), "e": Fr(1), "Hu": Fr(1, 2), "Hd": Fr(-1, 2)}
DIM = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "Hu": 2, "Hd": 2}


def discrete(n=3):
    out = {"solutions": 0, "safe": 0, "N": {}, "example": None, "allowed somewhere": set()}
    for N in (3, 6, 9, 18, 27):
        for t in (N // 3, 2 * N // 3):
            for Q, L, hu in itertools.product(range(N), repeat=3):
                hd = -hu % N
                u, d, e = (t - hu - Q) % N, (t - hd - Q) % N, (t - hd - L) % N
                if (2 * L + 2 * hu - t) % N or (n * (3 * Q + L) - (2 * n - 1) * t - (n * (2 * Q + u + d) - (2 * n - 2) * t)) % N:
                    continue
                D, Db = -d % N, d
                w = {"QQQL": 3 * Q + L, "uude": 2 * u + d + e, "udd": u + 2 * d, "QdL": Q + d + L, "LLe": 2 * L + e, "LHu": L + hu, "mu": hu + hd, "Q Q D": 2 * Q + D, "u e D": u + e + D, "u d Db": u + d + Db, "Q L Db": Q + L + Db}
                k = {"QQ(ue)+": 2 * Q - u - e, "QL(ud)+": Q + L - u - d}
                bad = {a for a, v in w.items() if (v - t) % N == 0} | {a for a, v in k.items() if v % N == 0}
                out["solutions"] += 1
                out["N"][N] = out["N"].get(N, 0) + 1
                out["allowed somewhere"] |= bad
                if not bad:
                    out["safe"] += 1
                    out["example"] = out["example"] or {"N": N, "t": t, "Q": Q, "u": u, "d": d, "L": L, "e": e, "Hu": hu, "Hd": hd, "D": D, "Db": Db, "decay Q Hd Db": (Q + hd + Db - t) % N == 0}
    out["allowed somewhere"] = sorted(out["allowed somewhere"])
    return out


def rule(top=9):
    """Any light pairs with k = 1 mod 3 (mu neutral), t of order 3, n families: weak minus colour gives n [QQQL] = (2 n + 2 + l) t, and [uude] = 4 t - [QQQL].  For each l mod 3, the n for which some solution allows QQQL or uude."""
    out = {}
    for l in (-1, 0, 1):
        for n in range(1, top + 1):
            bad = set()
            for N in (3, 9, 27, 81):
                t = N // 3
                for q in range(N):
                    if (n * q - (2 * n + 2 + l) * t) % N == 0:
                        bad |= {a for a, v in (("QQQL", q), ("uude", 4 * t - q)) if (v - t) % N == 0}
            out.setdefault(str(l), {})[n] = sorted(bad)
    return out


def anomalies(fields):
    """fields [(kind, X, sign of Y)]: 2 A3, 2 A2, 2 AY, Y X X, X, X^3."""
    a = [Fr(0)] * 6
    for kind, x, s in fields:
        c, w, y = FIELD["H" if kind in ("Hu", "Hd") else kind]
        for i, v in enumerate((2 * c * x, 2 * w * x, 2 * y * x, DIM[kind] * Y[kind] * s * x * x, DIM[kind] * x, DIM[kind] * x**3)):
            a[i] += v
    return a


def miss(logs, ms, light="d"):
    """One loop: least largest miss of the three 1/alpha over the string coupling."""
    best = (99.0, None)
    for x in np.arange(3, 30, 0.1):
        big = string_mass(x)
        r = INV - SM * log(big / MZ) / 2 / pi
        T = target(big, ms)
        K = sum(float(KL[p][0]) * v for p, v in logs.items()) + float(KL[light][0]) * log(big / ms)
        L = sum(float(KL[p][1]) * v for p, v in logs.items()) + float(KL[light][1]) * log(big / ms)
        r2 = r[1] - 25 / 6 * log(big / ms) / 2 / pi - sum(B[p][1] * v for p, v in logs.items()) / 2 / pi - B[light][1] * log(big / ms) / 2 / pi
        # 1/a2 - x, 1/a3 - x, 1/aY - 5x/3 from the two combinations and 1/a2
        d2 = r2 - x
        d3 = d2 - (T[1] - L) / 2 / pi
        dy = 8 / 3 * d3 - d2 - (T[0] - K) / pi
        m = max(abs(d2), abs(d3), abs(dy) * 3 / 5)
        if m < best[0]:
            best = (float(m), float(x))
    return best


def model(w, up, down, lep, q, a, c, b=0, ms=3e3):
    """w = ln(M_s/phi); up, down, lep: exponents of the nine masses; q: charges of Q up to a shift; heavy pairs Q^a, L^c, W^b."""
    n = {"u": sum(up), "d": sum(down), "e": sum(lep)}
    if a - c - b != n["e"] - n["d"]:                                            # E1 with mu and the light pair neutral
        return None
    S = n["u"] + n["d"] - (a + c + 2 * b)                                       # E2: sum of 3 Q + L over families
    q0 = Fr(0)
    l = [Fr(S - 3 * sum(q), 3)] * 3
    # charges: h_u = -h_d = 0; light pair charge 0 and 0
    f = [("Q", Fr(v), 1) for v in q] + [("u", Fr(up[i] - q[i]), 1) for i in range(3)] + [("d", Fr(down[i] - q[i]), 1) for i in range(3)] + [("L", v, 1) for v in l] + [("e", Fr(lep[i]) - l[i], 1) for i in range(3)] + [("Hu", q0, 1), ("Hd", q0, 1), ("d", q0, 1), ("d", q0, -1)]
    for z in (Fr(0), Fr(1)):                                                    # Y X X is linear in the share z of the heavy Q pair
        g = [("Q", z, 1), ("Q", a - z, -1)] + [("L", Fr(c), 1), ("L", Fr(0), -1)]
        v = anomalies(f + g)[3]
        if z == 0:
            v0 = v
    z = -v0 / (v - v0) if v != v0 else None
    if z is None:
        return None
    full = f + [("Q", z, 1), ("Q", a - z, -1), ("L", Fr(c), 1), ("L", Fr(0), -1)]
    A = anomalies(full)
    A[0], A[1] = A[0], A[1] + 4 * b                                             # weak triplet of mass charge b: 2 A2 = 4 x, x = b/2 each ... mass charge b
    return {"fields": [(k, str(x), s) for k, x, s in full], "2A3, 2A2, 2AY, YXX, X, X^3": [str(v) for v in A], "S": S, "z": str(z), "logs": {"Q": a * w, "L": c * w, "W": b * w}}


def main():
    out = {"note": __doc__, "discrete, by number of families": {n: discrete(n) for n in range(1, 7)}, "dimension 5 operators allowed somewhere, by l mod 3 and families": rule()}
    print(out["dimension 5 operators allowed somewhere, by l mod 3 and families"])
    for n, r in out["discrete, by number of families"].items():
        print(n, r)
    # masses at M_s (minus logarithms of the products, relations5 / relations_rg, tan beta 10, 3 TeV)
    import relations6 as r6
    _, det = r6.low(3e3)
    tb = 10.0
    y = np.array([r6.rg.MASS[k] for k in "ude"]) / 174.1 * 1.0
    shift = np.array([0.0, log(sqrt(1 + tb**2)), log(sqrt(1 + tb**2))])
    L = -np.log(y) - shift[:, None]
    L[:2] += 1.0                                                               # colour running from M_Z to M_s, about a factor 3 in all (rough)
    out["minus ln of the nine Yukawas at M_s, rough"] = L.round(1).tolist()
    print(L.round(1))
    rows, all_ = [], 0
    for w in np.arange(1.0, 3.01, 0.1):
        o = [[int(round(v / w)) for v in r] for r in L]
        if max(abs(o[i][j] * w - L[i][j]) for i in range(3) for j in range(3)) > log(5):
            continue
        for a, c, b in itertools.product(range(13), range(13), range(7)):
            if a - c - b != sum(o[2]) - sum(o[1]):
                continue
            all_ += 1
            m, x = miss({"Q": a * w, "L": c * w, "W": b * w}, 3e3)
            if m < 1:
                rows.append({"w": round(float(w), 1), "orders u, d, e": o, "a, c, b": [a, c, b], "miss": round(m, 2), "x": round(x, 1)})
    rows.sort(key=lambda r: r["miss"])
    tried = len(np.arange(1.0, 3.01, 0.1))
    out["count"] = {"closing within 1": len(rows), "of": all_, "w tried": tried, "best": rows[:6]}
    print(len(rows), all_, *rows[:6], sep="\n")
    r = next(z for z in rows if z["a, c, b"][2] == 0 and z["a, c, b"][1])
    w, (u, d, e), (a, c, b) = r["w"], r["orders u, d, e"], r["a, c, b"]
    q = (3, 2, 0)
    m = model(w, u, d, e, q, a, c)
    A = [Fr(v) for v in m["2A3, 2A2, 2AY, YXX, X, X^3"]]
    assert A[0] == A[1] and A[2] == Fr(5, 3) * A[0] and A[3] == 0, A
    # neutral singlets: gravity asks sum X = 12 (2 A3) (levels one: Tr X = 24 A3), X^3 only a positive sum (its level is free)
    need = 12 * A[0] - A[4]
    x, big = r["x"], string_mass(r["x"])
    fi = sqrt(4 * pi / x * float(A[0]) / 16 / pi**2)                           # |phi|^2 = g^2 Tr X / (192 pi^2) in reduced Planck units, Tr X = 12 (2 A3)
    m |= {"chosen": r, "sum of the X charges of the neutral singlets": str(need), "phi from D = 0, reduced Planck units": round(fi, 3), "phi wanted / M_s": round(exp(-w), 3), "M_Pl / M_s": round(2.435e18 / big, 1)}
    print(json.dumps(m))
    out["model"] = m
    k = 3
    more = [("d", Fr(-k), 1), ("d", Fr(0), -1), ("L", Fr(-k), 1), ("L", Fr(0), -1)]
    extra = anomalies(more)
    assert extra[0] == extra[1] == Fr(3, 5) * extra[2]
    out["evade"] = {"added": "pairs d and L of mass charge -k, k = 3: masses chi^3 / M_s^2", "change of 2A3, 2A2, 2AY": [str(v) for v in extra[:3]], "d and L of equal mass": "a complete SU(5) multiplet: K and J do not move"}
    # one that does move J: a d pair of mass charge +k and a d pair of mass charge -k
    more = [("d", Fr(k, 2), 1), ("d", Fr(k, 2), -1), ("d", Fr(-k, 2), 1), ("d", Fr(-k, 2), -1)]
    extra = anomalies(more)
    assert extra == [0] * 6
    out["evade"]["added 2"] = {"pairs": "d of mass charge +k (phi^k) and d of mass charge -k (chi^k)", "change of every anomaly": [str(v) for v in extra], "J": "(phi chi / M_s^2)^(-k): ln J = k ln(M_s^2/(phi chi)), free", "ln J for |phi chi| = 0.1, 0.01, 0.001": [round(-k * log(v), 1) for v in (0.1, 0.01, 0.001)]}
    print(out["evade"])
    (DATA / "relations6_model.json").write_text(json.dumps(out, indent=0, default=list))


if __name__ == "__main__":
    main()
