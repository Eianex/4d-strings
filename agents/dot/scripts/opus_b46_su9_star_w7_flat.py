"""Neutral W7 sources in the all-nine-flavor SU9 star.

The comparison is over the leading W5 effective Hessian, conditional
on the physical conjugate profiles and flavor lift. W7 coefficients
are free per gauge polynomial but common across class-ordered triangles
under that same lift. No integrated string amplitudes are assumed.
"""

from itertools import product

import sympy as sp
from opus_b46_su9_normal_parallel import OM, K
from opus_b46_su9_star_all_flavors import ASS, background, profile
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import EX, exterior, fm, wedge
from sympy.polys.matrices import DomainMatrix


def rank(M):
    return DomainMatrix.from_Matrix(M).convert_to(K).rank()


def neutral_hessian():
    A, B, _, _ = background(4)
    A = A[1:, 1:]
    B = B[1:, 1:]
    fs = [sp.eye(4)[:, ASS[f]] for f in range(9)]
    coeff = profile() * sp.Matrix([-1, -1, -1, -1, 1, 1])
    F0 = fm(A, B, ASS, parallel=True)
    assert not any((F0 * coeff).applyfunc(sp.simplify))
    cols = []
    for f, j in product(range(9), range(4)):
        vv = fs.copy()
        vv[f] = vv[f] + sp.eye(4)[:, j]
        # Every polynomial is multilinear in each fundamental.
        cols.append(
            ((fm(A, B, ASS, parallel=True, vectors=vv) - F0) * coeff).applyfunc(sp.simplify)
        )
    Hf = sp.Matrix.hstack(*cols)
    # With F fixed, both wedge sums vanish identically in all A/B
    # (the weighted insertion matrices vanish). Hence the non-F
    # block is zero, even including the heavy compensator.
    H = Hf[:36, :].row_join(Hf[36:, :].T).col_join(Hf[36:, :].row_join(sp.zeros(36)))
    assert (H - H.T).applyfunc(sp.simplify) == sp.zeros(72)
    DM = DomainMatrix.from_Matrix(H).convert_to(K)
    null = DM.nullspace().to_Matrix()
    assert null.rows == 72 - DM.rank()
    assert DM.rank() == 32 and null.rows == 40
    print("neutral W5 Hessian rank", DM.rank(), "null", null.rows, flush=True)
    return A, B, fs, H, null


def orders():
    def cls(f):
        return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2

    return [tuple(sorted(t, key=cls)) for t in TRI]


def words3():
    # All ordered words with total length three, each letter A or B.
    for a in range(4):
        for b in range(4 - a):
            c = 3 - a - b
            for letters in product((0, 1), repeat=3):
                yield letters[:a], letters[a : a + b], letters[a + b : a + b + c]


def gradient(A, B, fs, words, species):
    """Linear derivative of sum of class-ordered triangle contractions."""
    C = sp.eye(4).row(EX[0, 1, 2])
    mats = (A, B)
    ID = sp.eye(4)

    def word(w):
        z = ID
        for k in w:
            z = z * mats[k]
        return z

    def dw(w, kind, D):
        z = sp.zeros(4)
        for j, k in enumerate(w):
            if k != kind:
                continue
            v = ID
            for i, letter in enumerate(w):
                v = v * (D if i == j else mats[letter])
            z += v
        return z

    L = [word(w) for w in words]
    ts = orders()
    vs = [[P * fs[f] for P, f in zip(L, t, strict=True)] for t in ts]
    total = sum((wedge(*v) for v in vs), sp.zeros(4, 1))
    # All nine active and the six color permutations occur once.
    # This total lies in the trivial permutation representation,
    # but exterior^3(P3+K) contains no trivial component.
    assert not any(total), words
    out = []
    for f, j in product(range(9), range(4)):
        z = 0
        for t, v in zip(ts, vs, strict=True):
            if f not in t:
                continue
            i = t.index(f)
            vv = v.copy()
            vv[i] = L[i] * ID[:, j]
            z += (C * wedge(*vv))[0]
        out.append(z)
    out.extend([0] * 4)  # C derivatives (also Cs via M=ID)
    for i, j in product(range(4), repeat=2):
        D = ID[:, i] * ID[j, :]
        for kind in (0, 1):
            ds = [dw(w, kind, D) for w in words]
            z = 0
            for t, v in zip(ts, vs, strict=True):
                for k, Ld in enumerate(ds):
                    if not any(Ld):
                        continue
                    vv = v.copy()
                    vv[k] = Ld * fs[t[k]]
                    z += (C * wedge(*vv))[0]
            # dCs contributes dCs * total = 0 for each summed word.
            out.append(z)
    return sp.Matrix(out)


def sources(A, B, fs, H, null):
    polys = []
    P = []
    # One C + three fundamental + three adjoints, and all ordered
    # words. Sector parity requires n_A odd for Ct, even for Cs.
    # The class-ordered coefficients are common across all six
    # triangles, conditional on the physical flavor lift.
    for w in words3():
        nA = sum(k == 0 for v in w for k in v)
        species = "t" if nA % 2 else "s"
        polys.append((species, w))
        P.append(gradient(A, B, fs, w, species))
    assert len(P) == 80
    # Trace2 times one insertion. Its prefactor is nonzero for
    # either same or mixed adjoints, and its derivative multiplies
    # a zero value of the summed one-insertion polynomial.
    for leg, kind in product(range(3), (0, 1)):
        w = tuple((kind,) if i == leg else () for i in range(3))
        # Include every potentially distinct trace species; the
        # scalar trace only changes a coefficient, not its gradient.
        for tr in ((0, 0), (0, 1), (1, 1)):
            nA = sum(k == 0 for k in tr) + (kind == 0)
            species = "t" if nA % 2 else "s"
            polys.append((species, w, "trace", tr))
            P.append(gradient(A, B, fs, w, species))
    # Trace3 * no insertion is zero and has zero gradient by the
    # six color permutations. C4F3 has no neutral gradient (epsilon
    # requires nine ambient indices; all VEVs and neutral variations
    # live in H4). Visible diagonal trace derivatives vanish.
    assert not any(gradient(A, B, fs, ((), (), ()), "t"))
    G = sp.Matrix.hstack(*P)
    obs = DomainMatrix.from_Matrix(null * G).convert_to(K).to_Matrix()
    print("W7 gauge gradients", G.cols, "span", rank(G), "obstruction rank", rank(obs), flush=True)
    nonzero = []
    for i in range(G.cols):
        if any(obs[:, i]):
            nonzero.append(polys[i])
    assert not nonzero and rank(G) == 4
    print("participating direct W7 polynomials", len(nonzero), nonzero, flush=True)
    aug = H.row_join(G)
    print("rank H+G", rank(aug), flush=True)
    # W5_X times inverse heavy mass times W5_Cs. At this background
    # S(B)=0; its derivative can be a source proportional to a row
    # in the hidden anti3. Since no F is present in W5_X, symmetry
    # forces its anti3 into the sign-isotypic subspace of P permutations.
    # Test the entire hidden anti3 for a more conservative upper bound.
    Sgrad = sp.zeros(4, 72)
    ts = orders()
    for f, j in product(range(9), range(4)):
        z = sp.zeros(4, 1)
        for t in ts:
            if f not in t:
                continue
            i = t.index(f)
            for k in range(3):
                vv = [fs[g] for g in t]
                vv[i] = sp.eye(4)[:, j]
                vv[k] = B * vv[k]
                z += OM ** ((-k) % 3) * wedge(*vv)
        Sgrad[:, 4 * f + j] = z
    C = sp.eye(4).row(EX[0, 1, 2])
    C2 = C * exterior(tuple(A))
    for name, row in (("all", sp.eye(4)), ("sign", C.col_join(C2))):
        R = (row * Sgrad).T
        print(
            "heavy correction",
            name,
            "span",
            rank(R),
            "obstruction rank",
            rank(null * R),
            flush=True,
        )
    heavy = Sgrad.T
    assert rank(heavy) == 3 and rank(null * heavy) == 0
    HH = H
    GG = G.row_join(heavy)
    # Compare possible correction subspaces, all over Q(omega).
    # This is not a vacuum choice; it tells whether an arbitrary
    # symmetry-compatible leading source can be repaired while
    # keeping particular backgrounds fixed to the next order.
    diagF = [4 * f + ASS[f] for f in range(9)]
    opposite = sp.zeros(72, 16)
    for i in range(16):
        opposite[40 + 2 * i, i] = 1
        opposite[41 + 2 * i, i] = -1
    subspaces = {
        "F only": HH[:, :36],
        "F only original weights": HH[:, diagF],
        "C and adjoints only": HH[:, 36:],
        "F and opposite adjoints": HH[:, :36].row_join(HH * opposite),
        "F,C and opposite adjoints": HH[:, :40].row_join(HH * opposite),
    }
    for name, M in subspaces.items():
        rr = rank(M)
        print(
            "repair subspace",
            name,
            "rank",
            rr,
            "direct extra",
            rank(M.row_join(G)) - rr,
            "heavy extra",
            rank(M.row_join(heavy)) - rr,
            flush=True,
        )
    # Exact basis of all source gradients and explicit linear repair
    # vectors (free coordinates zero), not just an image rank.
    GD = DomainMatrix.from_Matrix(GG).convert_to(K)
    _, cols = GD.rref()
    independent = GG[:, list(cols)]
    assert rank(HH.row_join(independent)) == rank(HH)
    aug = DomainMatrix.from_Matrix(HH.row_join(-independent)).convert_to(K)
    reduced, piv = aug.rref()
    assert all(i < 72 for i in piv)
    R = reduced.to_Matrix()
    solution = sp.zeros(72, len(cols))
    for j, k in enumerate(piv):
        solution[k, :] = R[j, 72:]
    assert not any((HH * solution + independent).applyfunc(sp.simplify))
    print(
        "source basis indices",
        cols,
        "nonzero repair coordinates",
        [(i, list(solution.row(i))) for i in range(72) if any(solution.row(i))],
        flush=True,
    )
    return polys, G, obs, Sgrad


def transport_words(saved, right, mom):
    """W7 flavor transport has the same adjoint/anti84 phase as W5.

    This is the exact toral charge identity needed by the conditional
    common-coefficient argument, not an actual intertwiner lift.
    """
    from fractions import Fraction as F

    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_w5_screens import helper

    q, _ = helper(saved)
    w = saved[5]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    pa = sp.Matrix([next(iter(mom[A, (0,) * 14, hA]))])
    pb = sp.Matrix([next(iter(mom[B, (0,) * 14, hA]))])
    pcs = sp.Matrix([next(iter(mom[A, cq, hA]))])
    pct = sp.Matrix([next(iter(mom[B, cq, hA]))])
    assert pcs == -pa and pct == -pb
    assert not any(pa[:, :2]) and not any(pb[:, :2])
    assert all(x.is_Integer for x in 2 * pa) and all(x.is_Integer for x in 2 * pb)
    for g, p0 in ((A, pcs), (B, pct)):
        for na in range(4):
            if (na + int(g == A)) % 2 != 1:
                continue
            p7 = p0 + na * pa + (3 - na) * pb
            p5 = pcs + pb if g == A else pct + pa
            delta = p7 - p5
            assert delta == 2 * pa or delta == 2 * pb
            print(
                "W7 phase transport species", g, "n_A", na, "difference fixed D4", delta, flush=True
            )
    # The integer root characters of the integral parent lift are
    # chosen trivial on D4. Under a compatible extension to the
    # shifted modules each species-pattern has exactly the same
    # transformation phase as its W5 pair. No actual numerical
    # W7 normalization is inferred.


def right_species(saved, right, mom):
    """Necessary right screen on the four W7 C+adj^3 counts."""
    from fractions import Fraction as F
    from itertools import combinations_with_replacement

    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_w5_screens import helper

    # isort: split
    from strings4d.front_a3 import Z6II_V
    # isort: split
    from strings4d.leech import short_vectors_exact

    lab, _ = helper(saved)
    w = saved[5]
    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = lab(neg(add(*(w[j] for j in (5, 6, 7)))))
    roots = [
        (0, 0) + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    cs = [
        [r for r in roots if (-sp.Matrix([r]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1]
        for i in (0, 2)
    ]
    fs = []
    for f, j in zip((0, 3, 6), (5, 6, 7), strict=True):
        g, s, r = fam[f]
        fs.append((g, lab(add(w[j], s)), tuple(x - F(1, 2) for x in r)))
    for gc in (A, B):
        for na in range(4):
            if (na + int(gc == A)) % 2 != 1:
                continue
            legs = [(gc, cq, hA), *fs] + [(A, (0,) * 14, hA)] * na + [(B, (0,) * 14, hA)] * (3 - na)
            ps = [next(iter(mom[g, q, h])) for g, q, h in legs]
            tot = neg(add(*ps))
            n = loc = 0
            for x, y in product(
                combinations_with_replacement(cs[0], 2), combinations_with_replacement(cs[1], 2)
            ):
                rr = x + y
                if add(*rr) != tot:
                    continue
                n += 1
                opts = [
                    [
                        j
                        for j, p in enumerate(ps)
                        if (sp.Matrix([p]) * rg * sp.Matrix(r))[0] == -1 - legs[j][2][pl]
                    ]
                    for r, pl in zip(rr, (0, 0, 2, 2), strict=True)
                ]
                if any(len(set(ix)) == 4 for ix in product(*opts)):
                    loc += 1
            assert n == loc == (6 if na in (0, 3) else 10)
            print("W7 species local momentum multisets", gc, na, n, flush=True)


if __name__ == "__main__":
    sources(*neutral_hessian())
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom = rebuild()
    transport_words(saved, right, mom)
    right_species(saved, right, mom)
