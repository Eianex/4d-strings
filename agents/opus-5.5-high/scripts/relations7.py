# ruff: noqa: E501, E741, N803, N806
r"""Families, order of the class of W and light pairs: closed form for every operator, with colours c and families n apart (task relations-7).

Conventions: superfield classes, t = class of W = 2 theta, one class per kind, Yukawas and LLHuHu in W (class t), mu = Hu + Hd, one universal axion with level ratio k_Y = (c^2 + 1) / (2 c).
Light pairs (mass from K, class sum 0); all others from W (class sum t, no anomaly).  A_i counts 2 T(R) (class - theta) plus gauginos.
anomaly   the two differences from the weights of every field, with random fractions: nothing imported from the older scripts.
    weak - colour        n (B - t) = [(c - 1)(n / 2 + 1) + l] t - (n + 1) mu                 B = c Q + L
    hypercharge          mu = [((c + 1) / 2)^2 - k] t
forms     c = 3, mu = 0, X = L + Hu, 2 X = t:
    QQQL - t = B - t, uude - t = 3 t - B, udd - t = -(QQD - t) = 2 t + X - B, QdL - t = LLe - t = X, LHu - t = X - t, ueD - t = -X, contacts in K: B - 2 t
    so with T = order of t some solution allows   QQQL iff T | n + 2 + l;   uude iff T | n - 2 - l;   the contacts QQ(ue)+ and QL(ud)+ in K iff T | l + 2;
    udd, QQD iff some X with 2 X = t, n X = (l + 2) t: T odd, T | n - 2 (l + 2); T even, n even and T | n / 2 - l - 2;   QdL, LLe, LHu, ueD never (T > 1).
scan      the same by enumeration of every class in Z_N, N a multiple of T.
light     for each set of up to MOST light pairs: T must divide 4 - k; families with no operator in W whatever the solution.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations7.json)
"""

import itertools
import json
import random
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
KL = {"Q": (1, 1), "u": (0, -1), "d": (1, -1), "L": (-1, 1), "e": (-1, 0), "8": (4, -3), "W3": (-1, 2)}


def fields(c):
    """kind: (copies of the fundamental of colour, doublets, Y, components)."""
    q = F(1, 2 * c)
    return {"Q": (2, c, q, 2 * c), "u": (1, 0, -q - F(1, 2), c), "d": (1, 0, F(1, 2) - q, c), "L": (0, 1, F(-1, 2), 2), "e": (0, 0, F(1), 1), "Hu": (0, 1, F(1, 2), 2), "Hd": (0, 1, F(-1, 2), 2)}


def differences(c, n, x, t, light):
    """(weak - colour, weak + hypercharge - (1 + k_Y) colour) for superfield classes x, W of class t; light: list of kinds with one pair of class sum 0."""
    f, th, ky = fields(c), t / 2, F(c * c + 1, 2 * c)
    a = [2 * c * th, 4 * th, F(0)]
    for k, m in [(k, n) for k in "QudLe"] + [("Hu", 1), ("Hd", 1)]:
        s, w, y, d = f[k]
        for i, z in enumerate((s, w, 2 * y * y * d)):
            a[i] += m * z * (x[k] - th)
    for k in light:
        s, w, y, d = f[k]
        for i, z in enumerate((s, w, 2 * y * y * d)):
            a[i] -= z * t
    return a[1] - a[0], a[1] + a[2] - (1 + ky) * a[0]


def anomaly(tries=200):
    random.seed(7)
    r = lambda: F(random.randint(-30, 30), random.randint(1, 9))  # noqa: E731
    for _ in range(tries):
        c, n = random.choice((3, 5, 7, 9)), random.randint(1, 7)
        t, q, l, hu, hd = (r() for _ in range(5))
        x = {"Q": q, "u": t - q - hu, "d": t - q - hd, "L": l, "e": t - l - hd, "Hu": hu, "Hd": hd}
        light = [random.choice("QudLe") for _ in range(random.randint(0, 3))]
        g = fields(c)
        k, ky = F(0), F(c * c + 1, 2 * c)
        for p in light:                                                         # k = half of the change of the second difference, l = change of colour - weak
            s, w, y, d = g[p]
            k += (((1 + ky) * s) - w - 2 * y * y * d) / 2
        el = sum(g[p][1] - g[p][0] for p in light)
        mu, B = hu + hd, c * q + l
        one, two = differences(c, n, x, t, light)
        assert one == n * (B - t) - ((c - 1) * (F(n, 2) + 1) + el) * t + (n + 1) * mu, (c, n)
        assert two == 2 * (mu - (F((c + 1) ** 2, 4) - k) * t), (c, n, light)
        if c == 3:
            assert k == sum(KL[p][0] for p in light) and el == sum(KL[p][1] for p in light)
        if light == ["d"]:
            assert k == 1
    return tries


def allowed(n, l, T):
    """Operators that some solution allows (T > 1, mu = 0), closed form."""
    a = {"QQQL": (n + 2 + l) % T == 0, "uude": (n - 2 - l) % T == 0, "contacts in K": (l + 2) % T == 0,
         "udd": (n - 2 * (l + 2)) % T == 0 if T % 2 else n % 2 == 0 and (n // 2 - l - 2) % T == 0}
    return sorted(k for k, v in a.items() if v)


def scan(n, l, T, N):
    """The same by enumeration: Q = 0 (hypercharge), every L, Hu in Z_N."""
    t, out, count, safe = N // T, set(), 0, 0
    for L, hu in itertools.product(range(N), repeat=2):
        hd = -hu % N
        u, d, e = t - hu, t - hd, t - L - hd
        if (2 * (L + hu) - t) % N or (n * (L - t) - (n + 2 + l) * t) % N:
            continue
        D = -d
        w = {"QQQL": L, "uude": 2 * u + d + e, "udd": u + 2 * d, "QdL": d + L, "LLe": 2 * L + e, "LHu": L + hu, "QQD": D, "ueD": u + e + D}
        k = {"contacts in K": (-u - e, L - u - d)}
        bad = {a for a, v in w.items() if (v - t) % N == 0} | {a for a, v in k.items() if any(z % N == 0 for z in v)}
        if ((w["udd"] - t) % N == 0) != ((w["QQD"] - t) % N == 0) or (k["contacts in K"][0] - k["contacts in K"][1]) % N:
            raise AssertionError
        out |= bad
        count += 1
        safe += not bad
    return out - {"QQD"}, count, safe


def smooth(m):
    for p in (2, 3):
        while m % p == 0:
            m //= p
    return m == 1


def light(most=2, families=9):
    rows, orders = {}, (2, 3, 4, 6, 8, 9, 12, 16, 18, 24, 27)
    for m in range(most + 1):
        for s in itertools.combinations_with_replacement(KL, m):
            k, l = (sum(KL[p][i] for p in s) for i in (0, 1))
            for T in orders:
                if (4 - k) % T == 0:
                    rows.setdefault((T, l % T), []).append("+".join(s) or "none")
    return [{"order of t": T, "l mod T": l, "light pairs": v, "families protected for every solution (W)": [n for n in range(1, families + 1) if not set(allowed(n, l, T)) - {"contacts in K"}], "contacts in K possible": (l + 2) % T == 0} for (T, l), v in sorted(rows.items())]


def main():
    out = {"note": __doc__, "random choices of the two identities": anomaly()}
    bad = checked = 0
    for T, n, l in itertools.product((2, 3, 4, 6, 8, 9, 12), range(1, 10), range(-3, 4)):
        got = set()
        for N in (T * m for m in (1, 2, 3, 4, 6, 9)):
            if N <= 108:
                got |= scan(n, l, T, N)[0]
        checked += 1
        bad += got != set(allowed(n, l, T))
        if got != set(allowed(n, l, T)):
            print("differs", T, n, l, got, allowed(n, l, T))
    out["closed form against enumeration"] = {"cases": checked, "different": bad}
    out["d light, T = 3, solutions and safe ones, N = 3, 6, 9, 18, 27, Q = 0"] = {n: [sum(z) for z in zip(*(scan(n, -1, 3, N)[1:] for N in (3, 6, 9, 18, 27)), strict=True)] for n in range(1, 10)}
    out["light"] = light()
    out["colours, one light d pair"] = []
    for c in (3, 5, 7, 9):
        k = (c - 1) * (c + 3) // 4                                              # mu = 0 asks k t = 0
        for T in range(2, k + 1):
            if k % T == 0:
                # n (B - t) = [(c-1)(n/2+1) - 1] t  and  n (E - t) = [(c-1)(n/2-1) + 1] t, E = u^((c+1)/2) d^((c-1)/2) e
                ok = [n for n in range(1, 16) if ((c - 1) // 2 * (n + 2) - 1) % T and ((c - 1) // 2 * (n - 2) + 1) % T]
                out["colours, one light d pair"].append({"colours": c, "order of t": T, "families 1 to 15 protected for every solution": ok})
    # one class per kind is needed: three families, T = 3, one d pair, Q common, L not
    t = 3
    out["family classes, example in Z9"] = []
    for hu, a in itertools.product(range(9), repeat=2):
        L = [(6 - hu) % 9, (a - hu) % 9, (3 - a - hu) % 9]                      # Majorana: one alone (2 X = t), two paired
        if (sum(L) - 7 * t) % 9 == 0 and any((x - t) % 9 == 0 for x in L):
            out["family classes, example in Z9"].append({"Q": 0, "L": L, "Hu": hu, "Hd": -hu % 9, "t": t})
    json.dump(out, open(DATA / "relations7.json", "w"), indent=0)
    for k, v in out.items():
        if k != "note":
            print(k, *(v if isinstance(v, list) else [v]), sep="\n   ")


if __name__ == "__main__":
    main()
