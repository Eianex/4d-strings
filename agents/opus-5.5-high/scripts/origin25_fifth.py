# ruff: noqa: E501, E741
r"""D = 8, right turn by 1/5 with (-1)^F in the group: scalars of the sector of h = g^5 with right momentum  (task origin-25).

Lam_5 = (1 - z) Z[z], z = e(1/5), with x.x = (2/5) (e |x|^2 - |x'|^2 / e), e = (1 + sqrt 5)/2 and x' the image z -> z^2: even, determinant 5, signature (2, 2); its dual is Z[z].  The right plane
is fixed (x'), so there is nothing to move.  h: momenta (p, x), p in C* + 5 v, x in Z[z] of the class glued to p, p^2 + x.x = 1; tachyon if 0 < x_R^2 < 1.  The turn moves x freely, so one combination stays.
Run: python FILE LEFT.pkl
"""
import itertools
import pickle
import sys
from collections import Counter

import numpy as np
from origin25_frames import lefts
from origin25_shifts import EXTRA, Coset, Family
from origin25_square import h_units

E = (1 + 5**.5) / 2


def light(box=6):
    """{(class mod 5, x_L^2, x_R^2)} with 0 < x_R^2 < 1 and x_L^2 < 2."""
    a = np.array(list(itertools.product(range(-box, box + 1), repeat=4)))
    z = np.exp(2j * np.pi / 5 * np.arange(4))
    l, r = .4 * E * np.abs(a @ z)**2, .4 / E * np.abs(a @ z**2)**2
    k = (r < 1 - 1e-9) & (l < 2) & (r > 1e-9)
    assert np.abs(a[k]).max() < box
    return sorted({(int(s) % 5, round(x, 9), round(y, 9)) for s, x, y in zip(a[k].sum(1), l[k], r[k], strict=True)}, key=lambda t: t[2])


def glue(L):
    """One vector of C* for each class j = 0, 1, 2 (norm -2 j^2/5 mod 2)."""
    out = [np.zeros(L.C.shape[1])]
    for j in (1, 2):
        for d, k in itertools.product(L.dual, (1, 2)):
            if abs((k * k * (d @ d) + .4 * j * j + 1) % 2 - 1) < 1e-6:
                out.append(k * d)
                break
        else:
            raise ValueError
    return out


def lightest(F, v, xs, c, C):
    """Least x_R^2 of a scalar of h (None: none below 1)."""
    for s, l, r in xs:
        j = min(s, 5 - s)
        p = C(c[j] + 5 * v, 1 - l + r)
        if len(p) and np.abs((p * p).sum(1) - (1 - l + r)).min() < 1e-6:
            return r
    return None


if __name__ == "__main__":
    xs = light()
    print("light x (class, x_L^2, x_R^2):", xs[:8], len(xs))
    fam = {(L.name, L.label()): L for L in lefts(["E7+"])}
    tot, left = Counter(), []
    for x in pickle.load(open(sys.argv[1], "rb")):
        L = fam[x[1], x[2]]
        F = Family(L, x[5], 5, EXTRA["fifth"])
        v = x[6]
        n = 5 * L.C @ v
        if np.abs(n - np.round(n)).max() < 1e-6 and np.abs(5 * L.dual @ v - np.round(5 * L.dual @ v)).max() < 1e-6:
            tot[x[2], "h = (-1)^F"] += 1
            continue
        r = lightest(F, v, xs, glue(L), Coset(L.C))
        tot[x[2], r] += 1
        if r is None:
            left.append(x)
            print("no light scalar of h:", x[2], x[7], "units", h_units(F, v), flush=True)
    for k, n in sorted(tot.items(), key=str):
        print(k, n)
    pickle.dump(left, open(sys.argv[1].replace("_left", "_h"), "wb"))
