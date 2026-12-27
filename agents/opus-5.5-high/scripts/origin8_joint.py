# ruff: noqa: E501, E741
r"""Multiples of three, the proton and the forces in one statement (task origin-8, part B).

residues(): which numbers of families n keep QQQL, uude, udd, QdL and LHu out of W for a class t of order 2^a 3^b (rows of relations2_families.NEED).
poles(n, susy): energy where the first of the three forces becomes strong, one loop, n families from MS on.
reflection(): order 3 models with V and one line a2 in the visible E8 and one line a1 in the hidden E8.  The half turn of plane 1 with -1 on the hidden E8 is then a symmetry:
    it takes a1 to -a1, leaves V and a2 alone and changes the sign of W.  Net quark doublets N = 3 a + 3 b (a untwisted, b points of plane 2; plane 3 gives the 3).
    Exhaustive over a2 modulo 3 E8.  The sign of the twisted part is fixed by the engine of origin8_twist (standard embedding) through the cubic law.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

from collections import Counter
from math import exp, gcd, log, pi

import numpy as np
import origin3_quarks as qk
import origin8_twist as tw
from relations2_families import NEED

MZ, INV = 91.19, np.array([59.01, 29.59, 1 / 0.118])        # 1/alpha at MZ, hypercharge with 3/5
SM = np.array([41 / 10, -19 / 6, -7.0])


def residues(top=12):
    out = {}
    for n in range(1, top + 1):
        def bad(p, n=n):
            return [k for k, f in NEED.items() if f(n) % p == 0]
        out[n] = {"t of order 2^a": bad(2), "t of order 3^b": bad(3), "safe for 2^a 3^b": all(gcd(f(n), 6) == 1 for f in NEED.values())}
    return out


def poles(n, susy=True, ms=3e3):
    """(energy of the first pole in GeV or None below 1e19, 1/alpha at 5e17 GeV)."""
    a = INV - SM / (2 * pi) * log(ms / MZ)
    b = np.array([3 / 5, -5.0, -9.0]) + 2 * n if susy else SM + (n - 3) * 4 / 3
    first = min((ms * exp(2 * pi * x / y) for x, y in zip(a, b, strict=True) if y > 0), default=float("inf"))
    return (first if first < 1e19 else None), (a - b / (2 * pi) * log(5e17 / ms)).round(1).tolist()


def reflection():
    els = tw.kac(3)
    v = next(x for x in els if round(x @ x) == 6)
    a1 = v.copy()                                                    # same class in the hidden E8: norm 6, product with V zero
    tab = qk.table()
    reps = np.array([tab[k][0][0] for k in sorted(tab)])                      # norm-ordered or not, only the class matters
    n2, vd = np.rint((reps**2).sum(1)).astype(int), np.rint(reps @ v).astype(int)
    good = reps[(n2 % 6 == 0) & (vd % 3 == 0)]
    seen, found, ex, worst = set(), Counter(), {}, 0.0
    rng = np.random.default_rng(0)
    for a2 in good:
        w = np.array([np.r_[v, np.zeros(8)], np.r_[np.zeros(8), a1], np.r_[a2, np.zeros(8)], np.zeros(16)])
        roots, p, m, err = qk.states(w)
        sh = []
        for n in range(3):
            _, nn = tab[int(qk.label(v + n * a2))]
            sh.append((int((nn == 12).sum()), int((nn == 6).sum())))
        key = (len(roots), int((np.abs((p**2).sum(1) - 2) < 1e-6).sum()), tuple(sorted(sh)))
        if key in seen:
            continue
        seen.add(key)
        worst = max(worst, err)
        vis = roots[np.abs(roots[:, :8]).sum(1) > 0]
        for _ in range(200):
            fr = qk.pick(vis, rng) if len(vis) else None
            if fr is None:
                break
            q, t3 = qk.count(p, m, fr)
            un = np.abs((p**2).sum(1) - 2) < 1e-6
            a, _ = qk.count(p[un], m[un], fr)
            assert round(q) % 3 == 0 and abs(t3) < 1e-6
            k = (abs(round(q)), abs(round(a)))
            if k not in ex:
                ex[k] = (a2.tolist(), [x.tolist() for x in fr], len(vis))
            found[k] += 1
    return {"classes of a2": len(seen), "law": worst, "(N, untwisted part)": dict(sorted(found.items())), "example": ex, "V": v.tolist()}


if __name__ == "__main__":
    for n, r in residues().items():
        print(n, r, "| SUSY: first pole, 1/alpha at 5e17:", poles(n), "| no SUSY:", poles(n, False))
    r = reflection()
    print({k: v for k, v in r.items() if k != "example"})
    for k, e in r["example"].items():
        print(k, e)
