"""Restore physical branch prefactors to the separated W18 residue fibres."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path

import opus_b46_su9_neutral_g5_ccaa_axials as cc
import opus_b46_su9_neutral_g5_crossed_exterior as ref
import opus_b46_su9_neutral_g5_four_shape as fo
import sympy as sp
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_neutral_g5_angular_jet import CASES, POINT
from opus_b46_su9_neutral_g5_bare_exterior_left import T as BARE_T
from opus_b46_su9_neutral_g5_crossed_complete import add, physical
from opus_b46_su9_neutral_g5_crossed_exterior_grid import interpolate_chart, read
from opus_b46_su9_neutral_g5_crossed_exterior_moments import grouped, moments, right_slope
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_double_a_exterior_left import S as AA
from opus_b46_su9_neutral_g5_double_a_exterior_left import exterior_norm as aa_extnorm
from opus_b46_su9_neutral_g5_double_a_exterior_left import fixture as aa_fixture
from opus_b46_su9_neutral_g5_double_a_exterior_left import inside_norm
from opus_b46_su9_neutral_g5_double_c import CC as C_PAIR
from opus_b46_su9_neutral_g5_double_c import S as CC_SUPPORT
from opus_b46_su9_neutral_g5_mixed_ca_exterior import AXIAL_CA, AXIAL_OTHER, PARTNER, PRIMARY
from opus_b46_su9_neutral_g5_outer_full import tensors

A_SLOTS = (16, 17)
U_SLOTS = {3, 7, 11, 15, 16, 17}
MIXED = (PRIMARY, PARTNER)
AXIAL_MIXED = (AXIAL_CA, AXIAL_OTHER)
SUPPORT = (
    *CASES,
    fo.S,
    AA,
    CC_SUPPORT,
    *(fibre.support for fibre in MIXED),
    BARE_T,
    *(fibre.support for fibre in AXIAL_MIXED),
)


def weight(i):
    assert i in U_SLOTS
    return F(1, 2) if i in A_SLOTS else F(5, 6)


def restoration(k, coordinates=POINT):
    """Signed leading pure-branch factor, proved by exponent accounting.

    A pair key is a sorted difference; a repeated key (j,j) denotes
    the node difference v_j. Keep magnitude and phase exponents apart.
    """
    info, branch, L, exact = ref.STATE
    assert exact
    R = tuple(tuple(map(F, row)) for row in info["right_base"])
    S = set(SUPPORT[k])
    mag, phase = defaultdict(F), defaultdict(F)
    sig = 1

    def add_factor(i, j, m, d=0):
        nonlocal sig
        assert F(d).denominator == 1
        if (i in S) != (j in S):
            key = (j, j) if i in S else (i, i)
            rev = i in S
        else:
            key = tuple(sorted((i, j)))
            rev = i > j
        if rev and int(d) % 2:
            sig = -sig
        mag[key] += m
        phase[key] += d

    def left(i, j, e):
        add_factor(i, j, -e, -e)

    def right(i, j, e):
        add_factor(i, j, -e, e)

    # Start with ∏ d^(L−R) |d|^(L+R).
    for i, j in combinations(range(18), 2):
        add_factor(i, j, L[i][j] + R[i][j], L[i][j] - R[i][j])
        if i in branch and j in branch and i in S and j in S:
            add_factor(i, j, F(5, 3))
        elif (i in branch) != (j in branch) and (i in S) == (j in S):
            add_factor(i, j, 2 * weight(j if i in branch else i))

    outside = U_SLOTS - S
    for v in outside:
        add_factor(v, v, 1)
        left(v, v, F(1, 2) + sum(L[v][i] for i in S))
        right(v, v, F(1, 2) + sum(R[v][i] for i in S))
    for i, j in combinations(sorted(set(range(18)) - S), 2):
        if i not in outside and j not in outside:
            continue
        w = weight(j) if i in branch else weight(i) if j in branch else 0
        left(i, j, L[i][j] + w)
        right(i, j, R[i][j] + w)

    if k == 2:
        for i, j in combinations(sorted(S), 2):
            left(i, j, L[i][j] + fo.WEIGHT[i, j][0])
            right(i, j, R[i][j] + fo.WEIGHT[i, j][1])
        for a, c in ((17, 3), (16, 7)):
            add_factor(a, c, 1, 1)  # divide out the kernel 1/(a-c)
    elif k in (8, 9):
        weights = AXIAL_MIXED[k - 8].weight
        for i, j in combinations(sorted(S), 2):
            left(i, j, L[i][j] + weights[i, j])
            right(i, j, R[i][j] + weights[i, j])
    elif k == 7:
        for i, j in combinations(sorted(S), 2):
            left(i, j, L[i][j] + F(5, 6))
            right(i, j, R[i][j] + F(5, 6))
    elif k in (5, 6):
        weights = MIXED[k - 5].weight
        for i, j in combinations(sorted(S), 2):
            w = weights[i, j]
            left(i, j, L[i][j] + w)
            right(i, j, R[i][j] + w)
    elif k == 4:
        for i, j in combinations(sorted(S), 2):
            w = F(0) if (i, j) == C_PAIR else F(5, 6)
            left(i, j, L[i][j] + w)
            right(i, j, R[i][j] + w)
    elif k == 3:
        for i, j in combinations(sorted(S), 2):
            w = weight(j) if i in branch and j not in branch else F(5, 6) if j in branch else F(0)
            left(i, j, L[i][j] + w)
            right(i, j, R[i][j] + w)
    else:
        oA, oC, *_ = ref.EXT[k]
        iA, iC = next(i for i in S if i in A_SLOTS), next(i for i in S if i in (3, 7))
        # The oriented integer factors used by crossed_exterior.value.
        left(0, 2, 3)
        left(0, 5, 3)
        for j in branch & S:
            left(iA, j, 1)
        for j in info["branch_indices"][2:]:
            if j in S:
                left(iC, j, 1)
        for a, c in ((iA, iC), (oA, oC)):
            left(a, c, 1)
            add_factor(a, c, 1, 1)
        # right_exact uses the sorted orientations.
        for i, j in combinations(sorted(S), 2):
            if {i, j} & {iA, iC}:
                w = weight(j) if i in branch else weight(i) if j in branch else 0
                right(i, j, R[i][j] + w)
            else:
                assert R[i][j] == -F(5, 6)

    M = {key: power for key, power in mag.items() if power}
    P = {key: power for key, power in phase.items() if power}
    assert all(set(key) <= branch - S for key in M.keys() | P.keys()), (k, M, P)
    norm = arb(sig)
    for (i, j), e in P.items():
        v = coordinates[i] if i == j else coordinates[i] - coordinates[j]
        if v < 0 and int(e) % 2:
            norm = -norm
    for (i, j), e in M.items():
        v = coordinates[i] if i == j else coordinates[i] - coordinates[j]
        norm *= arb(abs(v)) ** rat(e)
    return norm, M, P


def numeric_restoration(k, variant):
    """Independent pointwise check using the original normalizers."""
    from opus_b46_su9_neutral_g5_angular_jet import fixture
    from opus_b46_su9_neutral_g5_outer_a import a_factor
    from opus_b46_su9_neutral_g5_outer_axial import axial_weight
    from opus_b46_su9_neutral_g5_outer_full import c_factor

    info, branch, L, _ = ref.STATE
    R = tuple(tuple(map(F, row)) for row in info["right_base"])
    S = set(SUPPORT[k])
    if k == 2:
        u = cc.geometry(*((9, 4, 13, 23, 31, 41, 33, 59), (12, 5, 14, 24, 32, 42, 34, 67))[variant])
        ml = prod(
            F(u[i] - u[j]) ** int(L[i][j] + fo.WEIGHT[i, j][0])
            for i, j in combinations(sorted(S), 2)
        )
        mr = prod(
            F(u[i] - u[j]) ** int(R[i][j] + fo.WEIGHT[i, j][1])
            for i, j in combinations(sorted(S), 2)
        )
        poles = (u[17] - u[3]) * (u[16] - u[7])
    elif k in (8, 9):
        import opus_b46_su9_neutral_g5_mixed_ca_exterior as ca_fibre

        fibre = AXIAL_MIXED[k - 8]
        args = (((60, 57, 83, 13), 4, 17, 23), ((151, 157, 163, 167), 7, 25, 31))[variant]
        u = ca_fibre.fixture(*args, fibre=fibre)
        ml = ca_fibre.normalization(u, sp.Matrix(L), fibre) * ca_fibre.exterior_norm(
            L, u, branch, fibre, left=True
        )
        mr = ca_fibre.normalization(u, sp.Matrix(R), fibre) * ca_fibre.exterior_norm(
            R, u, branch, fibre
        )
        x, y, *_ = fibre.exterior
        poles = u[x] - u[y]
    elif k == 7:
        import opus_b46_su9_neutral_g5_bare_exterior_left as bare_fibre

        u = bare_fibre.fixture(
            *(((60, 57, 83, 97, 13, 23), 4), ((79, 87, 101, 131, 89, 139), 7))[variant]
        )
        ml = bare_fibre.internal(L, u) * bare_fibre.external(L, u, branch, poles=True)
        mr = bare_fibre.internal(R, u) * bare_fibre.external(R, u, branch)
        poles = (u[16] - u[7]) * (u[17] - u[3])
    elif k in (5, 6):
        import opus_b46_su9_neutral_g5_mixed_ca_exterior as ca_fibre

        fibre = MIXED[k - 5]
        args = (((65, 13, 23, 61), 4, 17, 23), ((89, 103, 109, 113), 7, 25, 31))[variant]
        u = ca_fibre.fixture(*args, fibre=fibre)
        ml = ca_fibre.normalization(u, sp.Matrix(L), fibre) * ca_fibre.exterior_norm(
            L, u, branch, fibre
        )
        mr = ca_fibre.normalization(u, sp.Matrix(R), fibre) * ca_fibre.exterior_norm(
            R, u, branch, fibre
        )
        poles = 1
    elif k == 4:
        import opus_b46_su9_neutral_g5_double_c_exterior as cc_fibre

        u = cc_fibre.fixture(
            *(((13, 23, 61, 65), 4, 17, 23), ((89, 97, 103, 109), 7, 25, 31))[variant]
        )
        ml = cc_fibre.normalization(u, sp.Matrix(L)) * cc_fibre.exterior_norm(L, u, branch)
        mr = cc_fibre.normalization(u, sp.Matrix(R)) * cc_fibre.exterior_norm(R, u, branch)
        poles = 1
    elif k == 3:
        u = aa_fixture(*(((83, 80, 89, 97), 3, 18, 40), ((93, 101, 109, 113), 6, 20, 45))[variant])
        ml = inside_norm(u, L) * aa_extnorm(L, u, branch)
        mr = inside_norm(u, R) * aa_extnorm(R, u, branch)
        poles = 1
    else:
        t, a, c, z = ((4, 19, 5, (61, 17, 31, 59)), (7, 23, 11, (71, 25, 41, 97)))[variant]
        u = list(fixture(k, t, a, c, 0))
        for i, v in zip(ref.EXT[k], z, strict=True):
            u[i] = v
        oa, oc, *_ = ref.EXT[k]
        ia = next(i for i in S if i in A_SLOTS)
        ic = next(i for i in S if i in (3, 7))
        ml = (
            (a - c)
            * 9**3
            * t**3
            * prod(a - u[i] for i in branch & S)
            * prod(c - u[i] for i in info["branch_indices"][2:] if i in S)
        )
        mr = F(1)
        for i, j in combinations(sorted(S), 2):
            if {i, j} & {ia, ic}:
                w = weight(j) if i in branch else weight(i) if j in branch else 0
                e = R[i][j] + w
                assert e.denominator == 1
                mr *= F(u[i] - u[j]) ** int(e)
        ml *= a_factor(L, branch, S, oa, u, True, u[oc]) * c_factor(L, branch, S, oc, u)
        mr *= a_factor(R, branch, S, oa, u, False, u[oc]) * c_factor(R, branch, S, oc, u)
        poles = (a - c) * (u[oa] - u[oc])
    if k not in (3, 4, 5, 6, 7, 8, 9):
        ml *= axial_weight(L, branch, S, u)
        mr *= axial_weight(R, branch, S, u)
    ans = rat(F(poles, 1) / ml / mr)
    for i, j in combinations(range(18), 2):
        v = u[i] - u[j] if (i in S) == (j in S) else -u[j] if i in S else u[i]
        e = L[i][j] - R[i][j]
        assert e.denominator == 1
        if v < 0 and int(e) % 2:
            ans = -ans
        w = L[i][j] + R[i][j]
        if i in branch and j in branch and i in S and j in S:
            w += F(5, 3)
        if (i in branch) != (j in branch) and (i in S) == (j in S):
            w += 2 * weight(j if i in branch else i)
        ans *= arb(abs(v)) ** rat(w)
    return ans * prod(u[i] for i in U_SLOTS - S)


def ccaa_axial(C):
    """CCAA E_ax,U_o with the two unnormalized axial Grams."""
    _, branches, L, _ = ref.STATE
    ll = cc.read(cc.DATA / "opus_b46_su9_ccaa_left_axial.jsonl.gz", cc.LEFT_GRID)
    rr = cc.read(cc.DATA / "opus_b46_su9_ccaa_right_axial.jsonl.gz", cc.RIGHT_GRID)
    projection = sp.Matrix(fo.PROJECTION_ROWS)
    raw = [{} for _ in range(5)]
    for s, t, coeffs, p, q in ll:
        xyz = list(cc.witness.sec.shape(4))
        xyz[11], xyz[15] = s, t
        scale = cc.axial_weight(L, branches, fo.S, xyz)
        vals = projection * sp.Matrix([sp.Rational(v) for v in coeffs])
        assert vals[0] == sp.Rational(p) and vals[1] == sp.Rational(q)
        for k, v in enumerate(vals):
            raw[k][s, t] = v * sp.Rational(scale)
    lhs = [cc.polynomial(q) for q in raw]
    assert lhs[0] == lhs[1] and lhs[2] == 3 * lhs[4]
    rhs = [cc.polynomial({(s, t): sp.Rational(vals[h]) for s, t, *vals in rr}) for h in range(2)]
    D = arb(3).sqrt()
    R = acb_mat(
        [[acb(rat(rhs[0][i, j]), -D * rat(rhs[1][i, j])) for j in range(7)] for i in range(7)]
    )
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(7)])
    K = G * R * G.transpose()
    return tuple(
        sum(rat(lhs[k][i, j]) * K[i, j] for i, j in product(range(7), repeat=2)) for k in (0, 4)
    )


def ledger_ratio(ledgers, i, j):
    def difference(a, b):
        return {
            k: a.get(k, 0) - b.get(k, 0) for k in a.keys() | b.keys() if a.get(k, 0) != b.get(k, 0)
        }

    return tuple(difference(a, b) for a, b in zip(ledgers[i], ledgers[j], strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-cross", action="store_true")
    parser.add_argument("--control-units", action="store_true")
    parser.add_argument("--verify-trio", action="store_true")
    parser.add_argument("--verify-aa", action="store_true")
    parser.add_argument("--recompute-aa-shape", action="store_true")
    parser.add_argument("--verify-cc", action="store_true")
    parser.add_argument("--verify-ca", action="store_true")
    parser.add_argument("--verify-ca-partner", action="store_true")
    parser.add_argument("--bare-directory", type=Path)
    parser.add_argument("--verify-axial-ca", action="store_true")
    parser.add_argument("--verify-axial-other", action="store_true")
    opt = parser.parse_args()
    opt.verify_axial_ca = opt.verify_axial_ca or opt.verify_axial_other
    if opt.verify_axial_ca and opt.bare_directory is None:
        parser.error("--verify-axial-ca also needs --bare-directory for the running subtotal")
    opt.verify_ca_partner = opt.verify_ca_partner or opt.bare_directory is not None
    opt.verify_ca = opt.verify_ca or opt.verify_ca_partner
    opt.verify_cc = opt.verify_cc or opt.verify_ca
    opt.verify_aa = opt.verify_aa or opt.verify_cc
    assert not opt.recompute_aa_shape or opt.verify_aa
    ref.init(True)
    ctx.dps = 100
    norms = []
    ledgers = []
    for k in range(
        10
        if opt.verify_axial_other
        else 9
        if opt.verify_axial_ca
        else 8
        if opt.bare_directory is not None
        else 7
        if opt.verify_ca_partner
        else 6
        if opt.verify_ca
        else 5
        if opt.verify_cc
        else 4
        if opt.verify_aa
        else 3
    ):
        q, M, P = restoration(k)
        norms.append(q)
        ledgers.append((M, P))
        if opt.control_units:
            assert all(q.overlaps(numeric_restoration(k, m)) for m in (0, 1))
        print(k, "residual pure-branch powers", len(M), len(P), "factor", q, flush=True)
    assert ledgers[0] == ledgers[1] and norms[0].overlaps(norms[1])
    assert all(q < 0 or q > 0 for q in norms)
    if opt.control_units:
        print("Independent coordinate controls", 2 * len(norms), flush=True)
    for name, i in (("magnitude", 0), ("phase", 1)):
        p, q = ledgers[0][i], ledgers[2][i]
        print(
            "Crossed-to-CCAA",
            name,
            "exponents",
            {
                k: p.get(k, 0) - q.get(k, 0)
                for k in sorted(p.keys() | q.keys())
                if p.get(k, 0) != q.get(k, 0)
            },
            flush=True,
        )
    d = Path("agents/dot/data")
    _, RR = tensors(d / "w18-outer-full")
    R = right_slope(RR)
    A, C, B = moments(d / "w18-mixed-bank", d / "w18-crossed-anchor-bank")
    E, U = ccaa_axial(C)
    eta = (U.conjugate() * E).real
    print("CCAA E and U in unnormalized axial Gram units", E, U, flush=True)
    print("CCAA functional coefficient of K", eta, flush=True)
    rows = read(d / "w18-crossed-exterior")
    pol = [
        interpolate_chart({key[1:]: v for key, v in rows.items() if key[0] == k}) for k in (0, 1)
    ]
    parts = [physical(p, k) for k, p in enumerate(pol)]
    poly = tuple(add(x, y, 1) for x, y in zip(*parts, strict=True))
    P, Q = arb("7183 +/- 101"), arb("1816.27 +/- 0.32")
    D = acb(0, arb(3).sqrt())

    def evaluate(left):
        v, _ = grouped(left[0], A, C, B, R)
        u, _ = grouped(left[1], A, C, B, R)
        return P * v - 3 * D * Q * u / 2

    individual = []
    for k, left in enumerate(parts):
        cell = evaluate(left) * norms[k] / (61 * abs(norms[2]))
        individual.append((U.conjugate() * cell).real)
    print("Projected X and Y separately", *individual, flush=True)
    # In the moving form the affine right slope at 0,9,4 is D=61.
    cross = evaluate(poly) * norms[0] / (61 * abs(norms[2]))
    rotated = (acb(arb(3).sqrt(), -1) * cross / 2).real
    print("Crossed in common units", cross, "rotation", rotated, flush=True)
    b = (U.conjugate() * cross).real
    coeff = 6 * (1 if norms[2] > 0 else -1) * eta
    low = b + arb("26298.20") * coeff
    print("Combined functional", b, "+ K ×", coeff, "K>26298.20", flush=True)
    print("Affine endpoint at K=26298.20", low, flush=True)
    if opt.verify_cross:
        assert not rotated.contains(0)
    if opt.verify_trio:
        assert (low > 0 and coeff > 0) or (low < 0 and coeff < 0)

    if opt.verify_aa:
        aa, aa_rotated = aa_projection(U, norms[3] / abs(norms[2]), opt.recompute_aa_shape)
        assert aa > arb("9.4e91") and aa < arb("1.10e92")
        assert aa_rotated > arb("8.0e49")
        assert b + aa > arb("2.87e92")
        assert coeff > 0 and low + aa > arb("2.87e92")
        print(
            "Four positive supports in the same functional",
            b + aa,
            "+ K ×",
            coeff,
            "K>26298.20",
            flush=True,
        )

    if opt.verify_cc:
        assert ledger_ratio(ledgers, 4, 2) == (
            {},
            {(i, i): F(-2) for i in ref.STATE[1] - set(BARE_T)},
        )
        from opus_b46_su9_neutral_g5_double_c_exterior import integrate

        assert norms[4].overlaps(norms[2])
        print("CC/CCAA differ only by the common branch unit-phase product", flush=True)
        vv = -integrate() * norms[4] / abs(norms[2])
        cc_coeff = (U.conjugate() * vv).real
        assert arb("2.0626e87") < cc_coeff < arb("2.0628e87")
        # The independent CC shape certificate excludes -I_K <= 6264.
        assert b + aa + 6264 * cc_coeff > arb("2.99e92")
        print(
            "Five positive supports in the same functional",
            b + aa,
            "+ K_CCAA ×",
            coeff,
            "+ (-I_K_CC) ×",
            cc_coeff,
            flush=True,
        )

    if opt.verify_ca:
        assert ledgers[5] == ledgers[0]
        if opt.verify_ca_partner:
            assert ledgers[6] == ledgers[0]
        from opus_b46_su9_neutral_g5_mixed_ca_exterior import integrate

        def ca_project(k):
            assert norms[k].overlaps(norms[0] if k == 5 else -norms[0])
            v0, v1 = integrate(fibre=MIXED[k - 5])
            ratio = norms[k] / abs(norms[2])
            # I0=(2/3)P+Q/2, I1=(4/3)P-Q. Combine coefficients before evaluating P,Q.
            Uc = U.conjugate()
            return ratio * ((Uc * (2 * v0 + 4 * v1)).real * P / 3 + (Uc * (v0 / 2 - v1)).real * Q)

        ca = ca_project(5)
        assert arb("-1.9e91") < ca < arb("-1.8e91")
        subtotal = b + aa + 6264 * cc_coeff + ca
        assert subtotal > arb("2.80e92")
        print("CA in the common functional", ca, "six-support lower bound > 2.80e92", flush=True)
        if opt.verify_ca_partner:
            partner = ca_project(6)
            print("Partner CA projection", partner, flush=True)
            assert arb("8.6e90") < partner < arb("9.2e90")
            assert subtotal + partner > arb("2.88e92")
            print("Seven-support lower bound > 2.88e92", flush=True)

    if opt.bare_directory is not None:
        from opus_b46_su9_neutral_g5_bare_exterior_contract import fibre

        assert ledger_ratio(ledgers, 7, 3) == (
            {},
            {(i, i): F(-2) for i in ref.STATE[1] - set(BARE_T)},
        )
        first, _ = ledger_ratio(ledgers, 0, 2)
        second, _ = ledger_ratio(ledgers, 7, 2)
        assert second == {k: 2 * v for k, v in first.items()}
        assert norms[7].overlaps(norms[3])
        vbare = (U.conjugate() * fibre(opt.bare_directory)).real
        bare = vbare * norms[7] / abs(norms[2])
        full = b + aa + 6264 * cc_coeff + ca + partner + bare
        assert arb("-1.79e92") < bare < arb("-1.77e92")
        assert full > arb("1.09e92")
        print(
            "Bare in the common functional", bare, "eight-support lower bound > 1.09e92", flush=True
        )

    if opt.verify_axial_ca:
        from opus_b46_su9_neutral_g5_mixed_ca_axial_exterior import integrate_axial

        def project_axial(k):
            fibre = AXIAL_MIXED[k - 8]
            a0, a1 = integrate_axial(fibre=fibre)
            ratio = norms[k] / abs(norms[2])
            return ratio * ((U.conjugate() * a0).real * P + (U.conjugate() * a1).real * Q)

        assert norms[8].overlaps(norms[0]) and ledgers[8] == ledgers[0]
        axial = project_axial(8)
        assert arb("-1.46e91") < axial < arb("-1.34e91")
        # At threshold the two cells 11↔15 have equal fibres, including phase.
        assert full + 2 * axial > arb("7.9e91")
        print(
            "Axial CA projection, each and paired",
            axial,
            2 * axial,
            "ten-support lower bound > 7.9e91",
            flush=True,
        )
        if opt.verify_axial_other:
            assert norms[9].overlaps(norms[0]) and ledgers[9] == ledgers[0]
            partner_axial = project_axial(9)
            assert arb("8.3e90") < partner_axial < arb("9.3e90")
            twelve = full + 2 * axial + 2 * partner_axial
            assert twelve > arb("9.5e91")
            print(
                "Other axial CA projection, each and paired",
                partner_axial,
                2 * partner_axial,
                "twelve-support lower bound > 9.5e91",
                flush=True,
            )


def aa_projection(U, ratio, recompute):
    from opus_b46_su9_neutral_g5_double_a_exterior_complete import DATA, contract

    one = arb(1)
    if recompute:
        from opus_b46_su9_neutral_g5_double_a_shape_certificate import integrate

        Q, J1 = integrate()
    else:
        # Rounded outward from the separate shape certificate.
        Q = (43513 * one).union(49011 * one)
        J1 = (-2411 * one).union(-2355 * one)
    v0, v1 = contract(DATA)
    u, v = -ratio * v0, ratio * (v1 - v0)

    def project(z):
        return (z * u).real * Q + (z * v).real * J1

    aa = project(U.conjugate())
    rotated = project(acb(arb(3).sqrt(), -1) / 2)
    print("AA rational collar, common units", ratio, Q, J1, flush=True)
    print("AA projected and rotated", aa, rotated, flush=True)
    return aa, rotated


if __name__ == "__main__":
    main()
