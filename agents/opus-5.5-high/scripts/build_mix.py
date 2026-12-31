# ruff: noqa: E501, E741
"""build-mix: four-field couplings Q d S h and Q u S h of M30, from the closed amplitude at zero momentum.

lam is the integral of m30_quartic (Gamma functions times the coefficient c of the picture change).
Normalisation, fixed here by the gauge pole of the same correlator: the superpotential coefficient of one
component is g^2 sqrt(alpha') lam/(2 pi) = (g^2/M_1) lam/pi = (g/M_P) lam/pi, with M_1 = 2/sqrt(alpha').
Run with PYTHONPATH=src:agents/opus-5.5-high/scripts.
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction

import m30_engine as eng
import numpy as np
from core_pairs import load30
from m30_quartic import Quartic
from mpmath import gamma, mpf, rgamma

DATA = eng.__file__.replace("scripts/m30_engine.py", "data/")
s, odd = load30()
R = np.hstack([s.q, s.H])


def fr(x):
    return Fraction(float(x)).limit_denominator(36)


def exponents(i, j, k, m):
    """Left l and right r in channels 12, 13, 14 (fermions i, j; k in picture -1; m in picture 0)."""
    L = s.P @ s.P.T
    hi, hj, hk = s.H[i] - 0.5, s.H[j] - 0.5, s.H[k]
    r12 = s.q[i] @ s.q[j] + hi @ hj - 0.75
    r13 = s.q[i] @ s.q[k] + hi @ hk - 0.5
    r12, r13 = fr(r12), fr(r13)
    l12, l13 = fr(L[i, j]), fr(L[i, k])
    return (l12, l13, -2 - l12 - l13), (r12, r13, -2 - r12 - r13)


def G(l, r, x=0, y=0):
    """Product of Gamma functions without pi: channel 12 carries y, 13 carries x, 14 carries -x - y."""
    z = (y, x, -x - y)
    v = mpf(1)
    for a, b, c in zip(l, r, z, strict=True):
        a, b = mpf(a.numerator) / a.denominator, mpf(b.numerator) / b.denominator
        v *= gamma(1 + a - c) * rgamma(c - b)
    return v


def poles(l, r, top=4000):
    """Split G at zero momentum into poles, the fixed channel being the one with the largest l + r."""
    f = max(range(3), key=lambda n: l[n] + r[n])
    if l[f] + r[f] <= -2:
        return None
    a, b = (n for n in range(3) if n != f)
    out = []
    eps = mpf(10) ** -9
    for ch, other in ((a, b), (b, a)):
        ll, rr = (l[f], l[ch], l[other]), (r[f], r[ch], r[other])
        x0 = 1 + max(l[ch], r[ch])
        if x0 == 0:
            return "level 0"
        for n in range(3):
            x = mpf((x0 + n).numerator) / (x0 + n).denominator
            out.append((x0 + n, ("12", "13", "14")[ch], float(-eps * G(ll, rr, x + eps, 0) / x)))
    return sorted(out)


def lowest(l, r):
    return [str(1 + max(a, b)) for a, b in zip(l, r, strict=True)]


def coefficients(Q):
    """|c|^2 of the picture change, summed over the roots of each multiplet of the degree-0 group."""
    zero = [n for n in range(72) if Q.ht[n] % 6 == 0]
    for a in range(3):
        left = {r for (x, r) in Q.C if x == a}
        res = []
        while left:
            todo = [left.pop()]
            comp = list(todo)
            while todo:
                v = Q.R[todo.pop()]
                for t in list(left):
                    if any(np.abs(Q.R[t] - v - Q.R[z]).max() < 1e-6 for z in zero):
                        left.discard(t)
                        comp.append(t)
                        todo.append(t)
            res.append((len(comp), round(float(sum(abs(Q.C[a, t]) ** 2 for t in comp)), 9)))
        print("  plane", a + 1, "multiplets (roots, sum of |c|^2):", sorted(res))


def main():
    Q = [Quartic(s, seed) for seed in (0, 1)]
    print("picture change, two orientations:")
    for q in Q:
        coefficients(q)
    vac = json.load(open(DATA + "m30_masses.json"))
    even = {
        n: [i for i in s.comp(("1", 2, y), (0, 0), t) if not odd[i]]
        for n, y, t in (("u", 3, -1), ("d", -3, 1))
    }
    rows = {"d": s.comp(("3", 2, 1), (1, 0), -1), "u": s.comp(("3", 2, 1), (1, 0), 1)}
    cols = {"d": s.comp(("3b", 1, 2), (-1, 0), 0), "u": s.comp(("3b", 1, -4), (-1, 0), 0)}
    neutral = [
        i for i in range(len(s.P)) if not odd[i] and not s.col[i] and s.yy[i] == 0 and s.t3[i] == 0
    ]
    print(
        "neutral even fields",
        len(neutral),
        "; Q components",
        {w: [(i, int(s.k[i])) for i in rows[w] if odd[i]] for w in rows},
    )
    for w in "du":
        tot = defaultdict(list)
        for i in rows[w]:
            for j in cols[w]:
                if not (odd[i] and odd[j]):
                    continue
                for h in even[w]:
                    p = -(s.P[i] + s.P[j] + s.P[h])
                    for S in neutral:
                        if np.abs(s.P[S] - p).max() > 1e-6:
                            continue
                        v = [q.lam(i, j, h, S) for q in Q]
                        if max(abs(x[0]) for x in v) < 1e-9 and not v[0][1]:
                            continue
                        l, r = exponents(i, j, h, S)
                        tot[i, j].append(
                            (
                                h,
                                S,
                                [round(float(abs(x[0]) / np.pi), 6) for x in v],
                                v[0][1],
                                [str(x) for x in l],
                                [str(x) for x in r],
                                lowest(l, r),
                                poles(l, r),
                            )
                        )
        print("==", w, "type: entries with a four-field coupling", len(tot))
        for (i, j), t in sorted(tot.items()):
            for h, S, v, p, l, r, lo, po in t:
                on = [k for k in vac if S in vac[k]["on"]]
                print(
                    f"  Q{i}({s.k[i]}) {w}{j}({s.k[j]}) H{h}({s.k[h]}) S{S}({s.k[S]}) on in {on}: |lam|/pi {v} massless pole {p} l {l} r {r} first levels 12,13,14 {lo}"
                )
                if po == "level 0":
                    print("       a channel starts at level 0")
                elif po:
                    print(
                        "       G =",
                        round(float(G([Fraction(x) for x in l], [Fraction(x) for x in r])), 6),
                        "poles",
                        [(str(a), b, round(c, 5)) for a, b, c in po],
                    )
    # controls: the couplings already stored
    for t in ((129, 372, 155, 302), (129, 136, 324, 302)):
        print("control", t, [round(abs(q.lam(*t)[0]), 6) for q in Q])


def light(m):
    """Light combinations of the rows of m (left null space), as rows."""
    u, w, _ = np.linalg.svd(m)
    return u[:, int((w > 1e-9 * w[0]).sum()) :].conj().T


def matrix(label="S1a", g2=4 * np.pi / 25):
    """Quark matrices of the stored vacuum through four fields, on its light quarks and light Higgs directions."""
    from m30_masses import Masses

    g = g2**0.5
    for seed in (0, 1, 2):
        ms = Masses(seed)
        v = next(x for x in ms.D["vacua"] if x["label"] == label)
        on = [int(ms.perm[i]) for i in v["fields on (index of sixth_susy_yukawa.Model)"]]
        X = dict(zip(on, v["X of one point"], strict=True))
        even = {
            n: [i for i in s.comp(("1", 2, y), (0, 0), t) if not odd[i]]
            for n, y, t in (("u", 3, -1), ("d", -3, 1))
        }
        mh = ms.matrix(ms.entries(even["u"], even["d"], on), (8, 8), X, g)
        lh = {"u": light(mh), "d": light(mh.T)}
        if seed == 0:
            print("values on, X:", X)
            print("light Higgs directions", {k: len(x) for k, x in lh.items()})
            for w in "ud":
                print(
                    "  weight of each doublet in the light space",
                    w,
                    {
                        h: round(float((abs(lh[w][:, n]) ** 2).sum()), 3)
                        for n, h in enumerate(even[w])
                    },
                )
        for w in "ud":
            q = [i for i in s.comp(("3", 2, 1), (1, 0), 1 if w == "u" else -1) if odd[i]]
            y, yb = (-4, 4) if w == "u" else (2, -2)
            c = [i for i in s.comp(("3b", 1, y), (-1, 0), 0) if odd[i]]
            cb = [i for i in s.comp(("3", 1, yb), (1, 0), 0) if odd[i]]
            lc = light(ms.matrix(ms.entries(c, cb, on), (len(c), len(cb)), X, g))
            T = np.zeros((len(q), len(c), 8), complex)
            for a, i in enumerate(q):
                for b, j in enumerate(c):
                    third = {t for m, n, _ in s.of[i] for t, z in ((m, n), (n, m)) if z == j}
                    for n, h in enumerate(even[w]):
                        if h in third:
                            T[a, b, n] += ms.cubic(i, j, h)
                        for S in on:
                            x, p = ms.Q.lam(i, j, h, S)
                            if not p:
                                T[a, b, n] += x * g * X[S] ** 0.5 / (4 * np.pi**2)
            Y = np.einsum("abn,cb,hn->ach", T, lc.conj(), lh[w].conj()) * g
            sz = np.sqrt((abs(Y) ** 2).sum((1, 2)))
            rng = np.random.default_rng(7)
            sv, ov = [], []
            for _ in range(200):
                h = rng.normal(size=Y.shape[2]) + 1j * rng.normal(size=Y.shape[2])
                uu, sg, _ = np.linalg.svd(Y @ (h / np.linalg.norm(h)))
                sv.append(sg[:3])
                ov.append(
                    abs(uu[2, 0])
                )  # third Q (287, 290) inside the doublet of the heaviest quark
            print(
                f"seed {seed} {w}: light {w} fields {len(lc)}; size of the row of each Q (all light Higgs):",
                {f"{i}({s.k[i]})": round(float(x), 5) for i, x in zip(q, sz, strict=True)},
                "| median eigenvalues over 200 Higgs directions",
                np.round(np.median(sv, 0), 5),
                "largest",
                np.round(np.max(sv, 0), 5),
                "| second/first at most",
                f"{max(x[1] / x[0] for x in sv):.1e}",
                "| share of the third Q in the heaviest: median",
                round(float(np.median(ov)), 3),
                "range",
                round(min(ov), 3),
                round(max(ov), 3),
            )
            if seed == 0:
                print(
                    "  weight of each field in the light space",
                    {j: round(float((abs(lc[:, b]) ** 2).sum()), 3) for b, j in enumerate(c)},
                )


def massless_exchange():
    """Coefficient c of the picture change in the couplings whose Gamma functions have a massless pole."""
    Q = Quartic(s, 0)
    for f in ((290, 230, 155, 96), (290, 232, 154, 93)):
        a = int(np.argmax(s.H[list(f)].sum(0)))
        need = -s.q[list(f)].sum(0)
        c = [abs(Q.C[a, r]) for (x, r) in Q.C if x == a and np.abs(Q.R[r] - need).max() < 1e-6]
        print("massless pole", f, "plane", a + 1, "|c| =", c)


if __name__ == "__main__":
    if sys.argv[1:] == ["matrix"]:
        massless_exchange()
        matrix()
    else:
        main()
