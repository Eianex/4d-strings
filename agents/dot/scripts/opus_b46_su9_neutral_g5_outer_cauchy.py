"""Numerical, unregulated mixed Cauchy table at the W18 exterior node."""

import argparse
from decimal import Decimal
from fractions import Fraction as F
from math import comb, pi

import numpy as np
from flint import ctx
from opus_b46_su9_neutral_g5_cauchy_boundary import (
    _cjump,
    _gauss_grid,
    _node_data,
    _parts,
    _ta,
)
from opus_b46_su9_neutral_g5_cauchy_real import _hermite
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat


def weighted(part, data, i, left, right):
    """Oriented dz times a holomorphic and an antiholomorphic branch weight."""
    a, h, sg, rest = part
    _, u, v, D, _, _ = data
    P, Q = u * D, v * D
    lq = np.log(Q[..., None] * (a - rest) * sg + P[..., None] * (a + h - rest) * sg)
    le = left[i : i + 2]
    re = right[i : i + 2]
    weights = np.delete(left, [i, i + 1])
    other = np.delete(right, [i, i + 1])
    # s/(1-s) is obtained from the sixth roots before multiplication;
    # neither endpoint is sampled by the Gaussian rule.
    s, t = P ** (1 / 6), Q ** (1 / 6)
    exp = np.rint(5 - 6 * (le + re)).astype(int)
    return (
        6
        * h ** (1 - le.sum())
        * np.conj(h) ** (-re.sum())
        * s ** exp[0]
        * t ** exp[1]
        * D ** (sum(left) + sum(right) - 2)
        * np.exp(-(lq @ weights) - (np.conj(lq) @ other))
    )


def phase(i, exponents):
    f = np.exp(-1j * pi * sum(exponents[i + 1 :]))
    return np.array([f, 1 / f])


def samples(part, i, m, cjump, degree, aa):
    a, h, sg, rest = part
    u = (1 + np.cos(pi * np.arange(degree + 1) / degree)) / 2
    z = a + h * u
    log = np.log(((1 - u[:, None]) * (a - rest) + u[:, None] * (a + h - rest)) * sg)
    f = cjump * phase(i, aa)[0] * z**m * np.exp(-log.sum(axis=-1) / 2)
    allv = np.r_[f, f[-2:0:-1]]
    coeff = np.fft.fft(allv)[: degree + 1] / degree
    coeff[[0, -1]] /= 2
    return coeff


def table(branches, order=24, panels=8, cheb=80, *, angle=0):
    """B[m,n,p,q], with m+n>0; [0,0,:,:] intentionally left NaN.

    The node is fixed at zero. Work in a real chart before rotating the path.
    In the rotated chart the same Hermite pair is recovered by homogeneity.
    """
    branch = np.asarray(branches, dtype=float)
    assert len(branch) == 10 and list(branch) == sorted(set(branch)) and 0 in branch
    rot = np.exp(-1j * angle)
    assert rot.real > 0
    b = branch * rot
    node = list(branch).index(0)
    nine = tuple(Decimal(str(v)) for v in branch if v)
    center = (nine[0] + nine[-1]) / 2
    sr = [_hermite(nine, d - 1, center) for d in range(1, 12)]
    aa = np.repeat(0.5, 10)
    cc = np.repeat(5 / 6, 10)
    gg = np.repeat(1 / 3, 10)
    cc[node] = 0.5
    gg[node] = 0
    zero = np.zeros(10)
    ds = np.arange(1, 12)[:, None, None]
    m, n, p, q = map(np.arange, (5, 8, 4, 7))

    parts = [_parts(b, i) for i in range(len(b) - 1)]
    s, w, prefix = _gauss_grid(order, panels)
    weights = np.broadcast_to(w, s.shape).ravel()
    Va = np.zeros((2, 4), complex)
    Vc = np.zeros((2, 7), complex)
    Vg = np.zeros((2, 11), complex)
    bank, coeff, jumps, err = [], [], [], []
    L = np.zeros((11, 4, 7), complex)
    GA = np.zeros((4, 4), complex)
    GC = np.zeros((7, 7), complex)

    def allprefix(values):
        prev = np.cumsum(values @ w, axis=-1)
        off = np.concatenate([np.zeros_like(prev[:, :1]), prev[:, :-1]], axis=-1)
        return values @ prefix.T + off[..., None]

    for i, edge in reversed(list(enumerate(parts))):
        data = _node_data(edge, s)
        z = data[0]
        A = weighted(edge, data, i, aa, zero)
        C = weighted(edge, data, i, cc, zero)
        H = weighted(edge, data, i, gg, zero)
        # G'(z)=z^(d-1) P9(z)^(-4/3), and P9(rot*x)=rot^9 P9(x).
        # S_rot=rot^(d-9) S(x), R_rot=rot^(d-10) R(x).
        s0 = np.array([f((z / rot).real - float(center)) for f, _ in sr]) * rot ** (ds - 9)
        r0 = np.array([f((z / rot).real - float(center)) for _, f in sr]) * rot ** (ds - 10) * H
        pa = z[None, :, :] ** p[:, None, None] * A
        wc = z[None, :, :] ** n[:, None, None] * C
        ia, ic, ig = ((y @ w).sum(axis=-1) for y in (pa, wc[:7], r0))
        AP, CP, GP = (phase(i, exps) for exps in (aa, cc, gg))
        ua_left = Va - AP[:, None] * ia
        aj = _cjump(AP[1] / AP[0], Va[0], Va[1])
        cj = _cjump(CP[1] / CP[0], Vc[0], Vc[1])
        bank.append((data, AP[0], AP[1] / AP[0], *Va.copy(), *ua_left))
        coeff.append(np.array([[samples(edge, i, mm, aj[pp], cheb, aa) for pp in p] for mm in m]))
        jumps.append((CP[0] * wc.reshape(8, 1, -1)) * cj[None, :, None])
        GA += AP[0] * np.outer(ia, aj)
        GC += CP[0] * np.outer(ic, cj)
        Vpre = allprefix(wc[:7]) - ic[:, None, None]
        Gpre = allprefix(r0) - ig[:, None, None]
        mixed = weighted(edge, data, i, gg, aa) * np.conj(edge[1]) / edge[1]
        for k, eps in enumerate((1, -1)):
            V = (Vc[k, :, None, None] + CP[k] * Vpre).reshape(7, -1)
            G = (Vg[k, :, None, None] + GP[k] * Gpre).reshape(11, -1)
            singular = (GP[k] * s0 * mixed).reshape(11, -1)
            p0 = np.conj(AP[k] * z[None, :, :] ** p[:, None, None]).reshape(4, -1)
            L += (-pi * eps / (2j)) * (
                np.einsum(
                    "dt,pt,qt,t->dpq",
                    G,
                    p0 * np.conj(A.ravel()),
                    np.conj(V),
                    weights,
                    optimize=True,
                )
                + np.einsum("dt,pt,qt,t->dpq", singular, p0, np.conj(V), weights, optimize=True)
            )
        Va = ua_left
        Vc -= CP[:, None] * ic
        Vg -= GP[:, None] * ig
    bank.reverse()
    coeff.reverse()
    TA = []
    for i, row in enumerate(bank):
        vals = np.empty((5, 4, s.size), complex)
        for mm in m:
            for pp in p:
                u = (*row[:3], *(v[pp] for v in row[3:]))
                vals[mm, pp] = _ta(parts, [co[mm, pp] for co in coeff], i, (mm, pp), u, err).ravel()
        TA.append(vals)
    T = np.concatenate(TA, axis=-1)
    J = np.concatenate(jumps[::-1], axis=-1)
    out = np.einsum("mpz,nqz,z->mnpq", T, J, np.tile(weights, len(parts)), optimize=True)
    total = m[:, None] + n
    out += L[np.maximum(0, total - 1)]
    out[0, 0] = np.nan
    out *= rot ** (1 - total[:, :, None, None] + p[None, None, :, None] + q)
    GA *= rot ** (p[None, :] - p[:, None])
    GC *= rot ** (q[None, :] - q[:, None])
    return out, GA, GC, max(err)


def recurrence(B, GA, GC):
    err = B[1:, :7] - B[:4, 1:] - np.einsum("mp,nq->mnpq", GA, GC)
    return np.linalg.norm(err) / np.linalg.norm(B[1:, :7])


def projective(B, roots, t):
    """Recover the original moments from y=x/(1-t*x), node still zero."""
    mats = []
    for D in (4, 7, 3, 6):
        T = np.zeros((D + 1, D + 1))
        for i in range(D + 1):
            for j in range(i, D + 1):
                T[i, j] = comb(D - i, j - i) * t ** (j - i)
        mats.append(T)
    aa = np.repeat(0.5, 10)
    cc = np.where(np.asarray(roots) == 0, 0.5, 5 / 6)
    K = np.prod(abs(1 - t * roots) ** (-2 * (aa + cc)))
    return K * np.einsum("im,jn,kp,lq,mnpq->ijkl", *mats, np.nan_to_num(B), optimize=True)


def relative(a, b):
    return np.linalg.norm(a[~np.isnan(a)] - b[~np.isnan(a)]) / np.linalg.norm(a[~np.isnan(a)])


def contract(left, right, B, C):
    """Contract cleared tensors in the finite-node chart, branch factors excluded."""
    assert left.shape == (5, 8, 7, 7) and right.shape == (4, 7, 7, 7)
    assert not np.any(left[0, 0]) and np.isnan(B[0, 0]).all()
    return np.einsum(
        "mnij,mnpq,ik,jl,pqkl->", left, np.nan_to_num(B), C, C, right.conj(), optimize="greedy"
    )


def contraction_control(B, C, Aref, Cref):
    # Synthetic test: numerator (a-c)*a*c²*z³*w². The pole cancels
    # directly, so the exact result factors into four scalar Grams.
    L = np.zeros((5, 8, 7, 7), complex)
    R = np.zeros((4, 7, 7, 7), complex)
    L[2, 2, 3, 2], L[1, 3, 3, 2] = 1, -1
    R[1, 4, 3, 0] = 2 + 3j
    want = complex(2, -3) * float(Aref[1][1] * Cref[2][4] * Cref[3][3] * Cref[2][0])
    err = abs(contract(L, R, B, C) / want - 1)
    print("synthetic four-mark contraction", err)
    assert err < 1e-10


def reference_grams(roots):
    """Retain the Arb balls under x=sigma/u, independently of the cut."""
    ctx.dps = 44
    sigma = F(5, 8)
    nine = tuple(F(float(x)) for x in roots if x)
    nodes = tuple(sorted(sigma / b for b in nine))
    for lam, D in ((F(1, 2), 3), (F(5, 6), 6)):
        G = gram(nodes, lam, D)
        const = rat(sigma)
        for b in nine:
            const *= rat(abs(b)) ** (-2 * rat(lam))
        yield [
            [const * rat(sigma ** (i + j)) * G[D - i][D - j] for j in range(D + 1)]
            for i in range(D + 1)
        ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", help="Save the verified fixture table as an NPZ archive")
    args = parser.parse_args()
    roots = np.array((0, 3, 7, 11, 19, 29, 37, 43, 47, 53), float) / 64
    B0, _, _, _ = table(roots, order=20, panels=6, cheb=64)
    B, A, C, e = table(roots, order=28, panels=9, cheb=112)
    t = -0.18
    P, _, _, _ = table(roots / (1 - t * roots), order=30, panels=11, cheb=128)
    P = projective(P, roots, t)
    errs = recurrence(B, A, C), relative(B, B0), relative(B, P), e
    print("recurrence, refinement, projective, endpoint", errs, flush=True)
    for k in ((1, 0, 0, 0), (0, 1, 0, 0), (2, 4, 1, 4), (4, 7, 3, 6)):
        print(k, B[k], P[k], flush=True)
    scale = 1.75
    D, _, _, _ = table(roots * scale, order=24, panels=8, cheb=96)
    idx = np.indices(B.shape)
    power = idx.sum(axis=0) - 23
    scale_err = relative(B, D / scale**power)
    print("scale error", scale_err, flush=True)
    rotated, _, _, _ = table(roots, order=28, panels=9, cheb=112, angle=0.37)
    rot_err = relative(B, rotated)
    ar, cr = reference_grams(roots)
    contraction_control(B, C, ar, cr)
    Af, Cf = (np.array([[float(v) for v in row] for row in g]) for g in (ar, cr))
    gram_err = max(relative(A, Af), relative(C, Cf))
    dif = B[1:, :7] - B[:4, 1:]
    ref = np.einsum("mp,nq->mnpq", Af, Cf)
    rec_independent = np.linalg.norm(dif - ref) / np.linalg.norm(ref)
    print("rotation", rot_err, "Arb Gram", gram_err, "Arb recurrence", rec_independent)
    print("certified B[1,0;0,0] - B[0,1;0,0]", ar[0][0] * cr[0][0])
    # Require accuracy on every finite entry, not only the dominant modes.
    ok = np.isfinite(B)
    worst_projective = np.max(abs(P[ok] / B[ok] - 1))
    print("worst relative projective entry", worst_projective)
    assert max(*errs, scale_err, rot_err, gram_err, rec_independent, worst_projective) < 1e-7
    if args.save:
        np.savez_compressed(args.save, B=B, A=A, C=C, roots=roots)


if __name__ == "__main__":
    main()
