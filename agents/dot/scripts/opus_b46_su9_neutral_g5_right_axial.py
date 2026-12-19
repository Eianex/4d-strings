"""Reconstruct the full right six-ordinary polynomial via axial branch masks."""

import argparse
import subprocess
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from opus_b46_su9_neutral_g5_cauchy_table import contract_six, table
from opus_b46_su9_neutral_g5_four_leg_pair import (
    CTL,
    B,
    _evaluate,
    _normalize_right,
    _points,
    _pos,
    _scale,
    _symmetric_grid,
)
from opus_b46_su9_neutral_g5_left_axial import exact_collision_mask
from opus_b46_su9_neutral_g5_right import factors
from opus_b46_su9_neutral_g5_right_pair import inputs, right_values

AX_TEST = (-1.24 + 0.03j, 1.22 - 0.08j)
PICS = (11, 15, 3)


def _coeff_axial(groups):
    keys = sorted(set().union(*(row.keys() for row in groups)))
    V = np.array(
        [
            np.polynomial.polynomial.polyfromroots(B[[bool(k >> j & 1) for j in range(12)]])
            for k in keys
        ]
    )
    assert V.shape == (len(keys), 9)
    D = np.array([[row.get(k, 0) for k in keys] for row in groups])
    out = D @ np.einsum("si,sj->sij", V, V).reshape(len(keys), 81)
    return out.reshape(len(groups), 9, 9), tuple(keys)


def check_mask_witnesses(dat, f):
    """Three exact linear separations of the omitted all-flavour zero sets."""
    names, legs, pp, gram, roots = dat
    opts, _, K = factors(legs, pp, gram, roots, PICS, lambda a, b: 1, {})
    sc = lcm(*(x.denominator for p in pp for x in p))
    t = tuple(int(-1 - sum(h[j] for g, u, h in legs)) for j in range(3)) + tuple(
        int(-sum(p[j] for p in pp) * sc) for j in range(6)
    )
    vectors = (
        (-6, 6, -6, 6, -3, -1, 1, -1, -1),
        (1, 1, 1, -1, -1, -1, 1, -1, -1),
        (-6, 6, -6, -3, 6, -1, 1, -1, -1),
    )
    for flavour, covector, target_bound in zip(
        ("F0", "F3", "F6"), vectors, ((-66, -120), (3, -15), (-66, -120)), strict=True
    ):
        sums = 0
        target = sum(x * y for x, y in zip(covector, t, strict=True))
        for i, oo in enumerate(opts):
            vals = []
            for a, (j, r) in enumerate(oo):
                if i in f:
                    exp = K[i, 11, a, 0][1] if i < 11 else K[11, i, 0, a][1]
                    if exp != int(names[i] != flavour):
                        continue
                v = tuple(int(j == p) for p in range(3)) + tuple(int(sc * x) for x in r)
                vals.append(sum(x * y for x, y in zip(covector, v, strict=True)))
            sums += max(vals)
        assert (target, sums) == target_bound and sums < target
    return True


def build(engine, workers=2, *, alternate=False, radii=None, large_circles=False):
    dat, info = inputs()
    f, o = info["branch_indices"], info["ordinary_indices"]
    assert check_mask_witnesses(dat, f)
    ra, rc = (
        ((0.73, 0.99) if alternate else (0.77, 1.04))
        if large_circles
        else ((0.23, 0.37) if alternate else (0.30, 0.42))
    )
    if radii is not None:
        ra, rc = radii
    a, c = _points(ra, 6), _points(rc, 10)
    ctl = (
        CTL
        if max(ra, rc) > 0.6
        else tuple(
            tuple(u * r / 0.92 for u, r in zip(x, (ra, rc, ra, rc), strict=True)) for x in CTL
        )
    )
    ax_test = AX_TEST if max(ra, rc) > 0.6 else (-0.48 + 0.017j, 0.492 - 0.018j)
    keys = [(x, y, z, t) for (x, z), (y, t) in product(combinations(a, 2), combinations(c, 2))]
    poses = [_pos(x, f, o) for x in keys + list(ctl)]
    groups = right_values(dat, poses, engine, omit=PICS, axial=f, workers=workers)
    vals, masks = _coeff_axial(groups)
    print("Axis masks", len(masks), "of", 495, flush=True)
    assert len(masks) == 492 and min(len(row) for row in groups) == 492
    assert {k for k in range(4096) if k.bit_count() == 8 and k not in masks} == {255, 3855, 4080}
    vals = _normalize_right(vals, poses, info, axial_integrated=True)
    test_pos = [_pos(x, f, o) for x in ctl]
    for pos in test_pos:
        pos[o[4]], pos[o[5]] = ax_test
    truth = _normalize_right(right_values(dat, test_pos, engine, omit=PICS), test_pos, info)
    for m, T in enumerate(vals[-len(ctl) :]):
        estimate = _evaluate(T, ax_test)
        # Compare the direct engine's selected branch-mask convention.
        err = abs(estimate - truth[m]) / abs(truth[m])
        print("Axial mask off-grid reconstruction", err, flush=True)
        assert err < 1e-8
    Y = _symmetric_grid(vals[: len(keys)], 6, 10)
    Z = np.fft.fftn(Y, axes=(0, 1, 2, 3)) / 3600
    nz = (slice(0, 5), slice(0, 9), slice(0, 5), slice(0, 9))
    extra = Z.copy()
    extra[nz] = 0
    print("Right axial tensor degree guard", np.max(abs(extra)) / np.max(abs(Z)), flush=True)
    assert np.max(abs(extra)) < 1e-8 * np.max(abs(Z))
    R = _scale(Z[nz], (ra, rc, ra, rc, 1, 1))
    for x, w in zip(ctl, truth, strict=True):
        err = abs(_evaluate(R, (*x, *ax_test)) - w) / abs(w)
        print("Six-variable right off-grid reconstruction", err, flush=True)
        assert err < 1e-8
    return R


def _contract_factored(L, R, B, G):
    # Independent order: C-axis Gram maps first, then the two crossings.
    Z = np.einsum("abij,ip,jq->abpq", L.reshape(60, 60, 9, 9), G, G, optimize=True)
    K = B.reshape(60, 45)
    Z = np.einsum("abpq,au,bv->uvpq", Z, K, K, optimize=True)
    return np.einsum("uvpq,uvpq->", Z, R.reshape(45, 45, 9, 9).conjugate(), optimize=True)


def left_dual(R, B, G):
    """Coefficients of the linear functional on the left numerator."""
    K = B.reshape(60, 45)
    Z = np.einsum(
        "uvpq,au,bv,ip,jq->abij",
        R.reshape(45, 45, 9, 9).conjugate(),
        K,
        K,
        G,
        G,
        optimize=True,
    ).reshape(6, 10, 6, 10, 9, 9)
    Z[exact_collision_mask()] = 0
    return Z


def key_kernels(*, angle=None, order=28, panels=8, cheb=96):
    Btab, _, G, _ = table(B, order, panels, cheb, angle=angle)
    # Complex conjugation preserves the measure and conjugates the integrand.
    for T in (Btab, G):
        assert np.max(abs(T.imag)) < 1e-12 * np.max(abs(T))
    Btab, G = Btab.real.copy(), G.real.copy()
    # b -> -b preserves the unordered branch set and the weights. The
    # crossing contributes one odd power from (a-c)^(-1).
    assert np.array_equal(B, -B[::-1])
    parityB = np.sum(np.indices(Btab.shape), axis=0) % 2 == 0
    parityG = np.sum(np.indices(G.shape), axis=0) % 2 == 1
    assert (np.count_nonzero(parityB), np.count_nonzero(parityG)) == (1350, 40)
    for T, mask in ((Btab, parityB), (G, parityG)):
        assert np.max(abs(T[mask])) < 1e-12 * np.max(abs(T))
        T[mask] = 0
    return Btab, G


def full_contraction(L, R, L4=None, R4=None):
    if L4 is not None and R4 is not None:
        # The four-leg left normalization omitted the ten fixed F
        # factors on each axial C; the six-leg tensor includes them.
        left_factor = np.prod(-1.30 - B[2:]) * np.prod(-1.60 - B[2:])
        for W, W4, scale in ((L, L4, left_factor), (R, R4, 1.0)):
            ref = np.einsum("abcdpq,p,q->abcd", W, (-1.30) ** np.arange(9), (-1.60) ** np.arange(9))
            err = np.linalg.norm(ref / scale - W4) / np.linalg.norm(W4)
            print("Fibre restriction to simultaneous crosses", err, flush=True)
            assert err < 1e-7
    Btab, G = key_kernels()
    # The branch fixture is real rational and the two axial roots are
    # identical. Both are exact constraints, not fitted numerical zeros.
    L = (L.real + L.real.swapaxes(-1, -2)) / 2
    # Both crossings use the same kernel and the right numerator is
    # symmetric under exchanging the two pairs. Only this part of L
    # contributes; do not assume further parity properties of L itself.
    swap = (2, 3, 0, 1, 4, 5)
    assert np.max(abs(R - R.transpose(swap))) < 1e-12 * np.max(abs(R))
    L = (L + L.transpose(swap)) / 2
    L[exact_collision_mask()] = 0
    check = _contract_factored(L, R, Btab, G)
    perm = 1, 0, 3, 2, 4, 5
    L, R = L.transpose(perm), R.transpose(perm)
    v = contract_six(L, R, Btab, G)
    mass = contract_six(abs(L), abs(R), abs(Btab), abs(G))
    discrepancy = abs(v - check) / max(abs(v), 1e-300)
    print("Independent contraction order", check, "relative discrepancy", discrepancy, flush=True)
    assert abs(v - check) <= 1e-12 * mass
    return v, mass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--left", type=Path)
    parser.add_argument("--right-four", type=Path)
    parser.add_argument("--left-four", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--large-circles", action="store_true")
    parser.add_argument("--radii", type=float, nargs=2)
    args = parser.parse_args()
    if args.left is None:
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_pair.cpp")
        with TemporaryDirectory() as td:
            engine = Path(td) / "right6"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", str(engine)],
                check=True,
            )
            np.save(
                args.right,
                build(
                    engine,
                    workers=args.workers,
                    alternate=args.alternate,
                    radii=args.radii,
                    large_circles=args.large_circles,
                ),
            )
    else:
        L4 = np.load(args.left_four) if args.left_four else None
        R4 = np.load(args.right_four) if args.right_four else None
        out, mass = full_contraction(np.load(args.left), np.load(args.right), L4, R4)
        print("Conditional physical six-leg integral", out, "absolute term sum", mass, flush=True)


if __name__ == "__main__":
    main()
