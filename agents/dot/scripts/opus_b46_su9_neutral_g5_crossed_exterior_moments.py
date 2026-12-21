"""Contract all crossed exterior Laurent monomials with the archived right slope."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_neutral_g5_axial_node_moment import NODES, both_rows
from opus_b46_su9_neutral_g5_cauchy_table_ball import read
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_outer_axial import frac
from opus_b46_su9_neutral_g5_outer_cauchy import reference_grams
from opus_b46_su9_neutral_g5_outer_full import tensors
from opus_b46_su9_neutral_g5_right_pair_ball import serialize


def right_slope(RR):
    """C-degree-one coefficient in the aligned G4 local coordinate."""
    R = np.empty((4, 7, 7, 7), dtype=object)
    sq = arb(3).sqrt()
    for p, q, i, j in product(range(4), range(7), range(7), range(7)):
        sr, si = (frac(RR[1][h][p][q][i, j] - RR[0][h][p][q][i, j]) for h in (0, 1))
        ur, ui = (frac(RR[0][h][p][q][i, j]) - 5 * s for h, s in enumerate((sr, si)))
        assert 61 * ur == 193 * sr - 810 * si
        assert 61 * ui == 193 * si + 270 * sr
        R[p, q, i, j] = acb(rat(sr), -sq * rat(si))
    return R


def moments(bank, extra):
    """All scalar tables in the integer chart, with node at 0."""
    ctx.dps = 100
    seeds = {}
    for p in range(4):
        seeds.update(read(bank / f"p{p}.jsonl"))
    assert len(seeds) == 308
    extra_seeds = {k: v for k, v in read(extra / "original.jsonl").items() if k[0] == 0}
    assert len(extra_seeds) == 28
    seeds.update(extra_seeds)
    ga, gc = reference_grams(np.array(NODES, float) / 64)
    ctx.dps = 100
    A = {(i, p): 64 ** (i + p) * ga[i][p] / arb(64) ** 8 for i, p in product(range(4), repeat=2)}
    C = {(j, q): 64 ** (j + q) * gc[j][q] / arb(64) ** 14 for j, q in product(range(7), repeat=2)}
    # m=4 and n=7 are legal for the mixed moments but not needed on
    # either isolated leg. In the recurrence m<=3 and n-1<=6.
    B = {}
    for (d, p, q), seed in seeds.items():
        lo = max(0, d - 7)
        val = seed * arb(64) ** (d + p + q - 23)
        for m in range(lo, min(4, d) + 1):
            n = d - m
            B[m, n, p, q] = val
            if m < min(4, d):
                val += A[m, p] * C[n - 1, q]
    assert len(B) == 1120
    arow, crow = both_rows(verbose=False)
    ctx.dps = 100
    A.update({(-1, i): v for i, v in enumerate(arow)})
    C.update({(-1, i): v for i, v in enumerate(crow)})
    return A, C, B


def support():
    """Enumerate the 1519 independent coefficients of the symmetric Laurent tensor."""
    mons = []
    for m, n, i, j in product(range(-1, 5), range(-1, 8), range(-1, 7), range(-1, 7)):
        exps = (m, n, i, j)
        if i > j or exps.count(-1) > 1:
            continue
        if -1 in exps and 0 in exps:
            continue
        mons.append(exps)
    assert len(mons) == 1519
    return mons


def exterior_functional(A, C, B, R):
    """Linear functional on the left tensor with the pole identities built in."""
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(-1, 7)])
    Rg = {
        (p, q): G * acb_mat(R[p, q].tolist()) * G.transpose()
        for p, q in product(range(4), range(7))
    }
    result = {}
    for m, n, i, j in support():
        if m == -1:
            prepared = [B[0, n - 1, p, q] - A[-1, p] * C[n - 1, q] for p, q in Rg]
        elif n == -1:
            prepared = [B[m - 1, 0, p, q] + A[m - 1, p] * C[-1, q] for p, q in Rg]
        else:
            prepared = [B[m, n, p, q] for p, q in Rg]
        result[m, n, i, j] = (1 if i == j else 2) * sum(
            v * Rg[p, q][i + 1, j + 1] for v, (p, q) in zip(prepared, Rg, strict=True)
        )
    return result


def right_by_axial(C, R):
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(-1, 7)])
    return {
        (p, q): G * acb_mat(R[p, q].tolist()) * G.transpose()
        for p, q in product(range(4), range(7))
    }


def grouped(L, A, C, B, R):
    """Combine exact exterior Cauchy anchors before enclosing their weights."""
    V = right_by_axial(C, R)
    weights = {}
    adjust = acb(0)
    for (m, n, i, j), v in L.items():
        if not v:
            continue
        mu, nu = (0, n - 1) if m == -1 else (m - 1, 0) if n == -1 else (m, n)
        key = mu, nu
        if key not in weights:
            weights[key] = acb_mat(4, 7)
        for (p, q), W in V.items():
            w = acb(rat(v)) * (1 if i == j else 2) * W[i + 1, j + 1]
            weights[key][p, q] += w
            if m == -1:
                adjust -= w * A[-1, p] * C[n - 1, q]
            elif n == -1:
                adjust += w * A[m - 1, p] * C[-1, q]
    out = adjust
    area = acb(0)
    raw_error = arb(0)
    for d in range(12):
        lo = max(0, d - 7)
        for p, q in V:
            subtotal = acb(0)
            correction = arb(0)
            for m in range(lo, min(4, d) + 1):
                n = d - m
                if (m, n) in weights:
                    subtotal += weights[m, n][p, q]
                    area += weights[m, n][p, q] * correction
                if m < min(4, d):
                    correction += A[m, p] * C[n - 1, q]
            out += B[lo, d - lo, p, q] * subtotal
            raw_error += (B[lo, d - lo, p, q] * subtotal).abs_upper()
    return out + area, raw_error


def from_g4(L):
    return {
        (m, n, i, j): frac(L[m][n][i, j])
        for (m, n, i, j) in support()
        if min(m, n, i, j) >= 0 and L[m][n][i, j]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("agents/dot/data"))
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    ctx.dps = 100
    LL, RR = tensors(opt.data / "w18-outer-full")
    R = right_slope(RR)
    A, C, B = moments(opt.data / "w18-mixed-bank", opt.data / "w18-crossed-anchor-bank")
    D = exterior_functional(A, C, B, R)
    ctx.dps = 60
    # Verify a dense, cancellation-heavy physical control from the G4 archive
    # and a pole-bearing synthetic control outside its polynomial subspace.
    for k, L in enumerate(LL):
        coefficients = from_g4(L)
        assert all(m + n > 0 for m, n, *_ in coefficients)
        flat = sum(rat(v) * D[key] for key, v in coefficients.items())
        got, cond = grouped(coefficients, A, C, B, R)
        assert got.overlaps(flat) and not got.contains(0)
        print("G4 exterior", k, got, "grouped anchor mass", cond, flush=True)
    from fractions import Fraction as F

    terms = {(-1, 1, 1, 1): F(7), (1, -1, 1, 1): F(-3), (2, 1, -1, 2): F(4), (0, 0, 6, 6): F(5)}
    want = sum(rat(v) * D[k] for k, v in terms.items())
    synthetic, _ = grouped(terms, A, C, B, R)
    assert synthetic.overlaps(want) and not synthetic.contains(0)
    if opt.out:
        import json

        packed = serialize([list(D.values())])[0]
        opt.out.write_text(
            "".join(
                json.dumps([k, v], separators=(",", ":")) + "\n"
                for k, v in zip(D, packed, strict=True)
            )
        )
    print(
        "Exterior Laurent functionals",
        len(D),
        "nonzero witnesses",
        D[-1, 1, 1, 1],
        D[1, -1, 1, 1],
        D[1, 1, -1, 1],
        flush=True,
    )


if __name__ == "__main__":
    main()
