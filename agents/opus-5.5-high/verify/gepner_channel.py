"""Independent recomputation of R120 (right frame) and R123 (Gepner channels).

Written without reading or importing src/strings4d/intrinsic_core.py.
A-type N=2 minimal models, LG potential sum x_j^(k_j+2). Chiral ring: monomials
prod x_j^l_j, 0 <= l_j <= k_j, weight sum l_j / (2(k_j+2)).
Z6 labels: chi_j in Z6 with (k_j+2) chi_j = 0 mod 6; label of a monomial = sum l_j chi_j.
Agent: opus-5.5-high (verifier).
"""
import sys
from fractions import Fraction as F
from itertools import product
from math import lcm


def c_of(k):
    return F(3 * k, k + 2)


def gepner_products(c):
    """Multisets k_1 <= k_2 <= ... (k >= 1) with sum 3k/(k+2) = c.

    Pruning: every c_k < 3, so at least n = floor(rem/3) + 1 factors remain, all with
    c >= c_k (sorted); hence c_k <= rem/n < 3, i.e. k <= 2r/(3 - r) with r = rem/n.
    """
    out = []

    def rec(start, rem, acc):
        if rem == 0:
            out.append(tuple(acc))
            return
        n = rem // 3 + 1
        r = rem / n
        kmax = 2 * r / (3 - r)
        k = start
        while k <= kmax:
            rec(k, rem - c_of(k), acc + [k])
            k += 1
    rec(1, F(c), [])
    return out


def right_frame():
    print("R120 right frame: D, c_R = 12 - 3(D-2)/2, multiple of 3, room for h=1/2 (c>=3):")
    ok = []
    for D in range(2, 27):
        cR = 12 - F(3 * (D - 2), 2)
        good = cR.denominator == 1 and cR % 3 == 0 and cR >= 3
        if cR >= 0:
            print("   D =", D, "c_R =", cR, "ok" if good else "")
        if good:
            ok.append(D)
    print("   allowed D:", ok)


def characters(ks):
    return product(*[[x for x in range(6) if ((k + 2) * x) % 6 == 0] for k in ks])


def monomials_upto(ks, wmax):
    """All monomials (tuple of exponents) with weight <= wmax."""
    res = []

    def rec(j, acc, w):
        if j == len(ks):
            res.append((tuple(acc), w))
            return
        step = F(1, 2 * (ks[j] + 2))
        e = 0
        while e <= ks[j] and w + e * step <= wmax:
            rec(j + 1, acc + [e], w + e * step)
            e += 1
    rec(0, [], F(0))
    return res


def weak_channel(ks):
    """(trio in ring, trio with Z6 labels 1 and 2)."""
    mons = monomials_upto(ks, F(1, 3))
    A = [m for m, w in mons if w == F(1, 6)]
    B = [m for m, w in mons if w == F(1, 3)]
    pairs = [(a, b) for a in A for b in B
             if all(x + y <= k for x, y, k in zip(a, b, ks, strict=True))]
    if not pairs:
        return False, False
    allowed = [[x for x in range(6) if ((k + 2) * x) % 6 == 0] for k in ks]
    for a, b in pairs:
        supp = [j for j in range(len(ks)) if a[j] or b[j]]
        for chi in product(*[allowed[j] for j in supp]):
            la = sum(a[j] * x for j, x in zip(supp, chi, strict=False)) % 6
            lb = sum(b[j] * x for j, x in zip(supp, chi, strict=False)) % 6
            if la == 1 and lb == 2:
                return True, True
    return True, False


def class_minima(ks, chi, den):
    """Min weight (in units of 1/den) of a chiral monomial in each Z6 label (min-plus DP)."""
    best = {0: 0}
    for k, x in zip(ks, chi, strict=False):
        unit = den // (2 * (k + 2))
        new = {}
        for lab, w in best.items():
            for e in range(min(k, 6) + 1 if x else 1):
                # for the minimum per class, exponents e and e+6 have the same label and
                # e+6 is heavier, so e <= 5 suffices; with chi = 0 only e = 0 can be minimal
                L = (lab + e * x) % 6
                W = w + e * unit
                if L not in new or W < new[L]:
                    new[L] = W
        best = new
    return best


def strong_channel(ks):
    """Exists chi with min over classes {1,5} = 1/6, {2,4} = 1/3, {3} = 1/2 (conjugates counted)."""
    den = 1
    for k in ks:
        den = lcm(den, 2 * (k + 2))
    den = lcm(den, 6)
    target = {(1, 5): den // 6, (2, 4): den // 3, (3,): den // 2}
    for chi in characters(ks):
        m = class_minima(ks, chi, den)
        if all(min((m[x] for x in c if x in m), default=None) == t
               for c, t in target.items()):
            return True
    return False


def main(strong_D=(8, 6, 4)):
    right_frame()
    for D, c in ((8, 3), (6, 6), (4, 9)):
        prods = gepner_products(c)
        wc = {p: weak_channel(p) for p in prods}
        trio = [p for p in prods if wc[p][0]]
        lab = [p for p in prods if wc[p][1]]
        print(f"D={D} c_R={c}: products {len(prods)}, trio in ring {len(trio)},"
              f" with Z6 labels {len(lab)}")
        if D >= 6:
            print("   labelled:", lab)
            print("   trio, unlabelled:", [p for p in trio if p not in lab])
        if D in strong_D:
            s = [p for p in prods if strong_channel(p)]
            print(f"   strong channel survivors: {s}")
        sys.stdout.flush()
    # (4,4,4) example of the note
    print("(4,4,4): weight x2x3 =", F(1, 12) + F(1, 12))


if __name__ == "__main__":
    main()


def selftest():
    """Cross-check the min-plus DP against brute-force enumeration on small products."""
    for ks in [(1, 1, 1), (1, 4), (4, 4, 4), (2, 4, 10), (1, 1, 4, 4), (2, 2)]:
        den = 6
        for k in ks:
            den = lcm(den, 2 * (k + 2))
        for chi in characters(ks):
            dp = class_minima(ks, chi, den)
            bf = {}
            for ls in product(*[range(k + 1) for k in ks]):
                L = sum(e * x for e, x in zip(ls, chi, strict=False)) % 6
                W = sum(e * den // (2 * (k + 2)) for e, k in zip(ls, ks, strict=False))
                bf[L] = min(bf.get(L, W), W)
            assert dp == bf, (ks, chi, dp, bf)
    print("selftest: DP class minima == brute force on 6 products, all Z6 characters")


if __name__ == "__main__":
    selftest()
