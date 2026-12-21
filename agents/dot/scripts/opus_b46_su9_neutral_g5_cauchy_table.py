"""Full unregulated Cauchy table by reusing edge traces for all indices."""

from math import pi

import numpy as np
from opus_b46_su9_neutral_g5_cauchy_boundary import (
    _cjump,
    _gauss_grid,
    _node_data,
    _parts,
    _phase,
    _samples,
    _ta,
    _weight,
    chart_angle,
    evaluate,
    hermite,
)


def table(branch, order=24, panels=8, cheb=80, *, angle=None):
    """Return full (6,10,5,9) table, two Gram matrices, and a phase check."""
    b = np.asarray(branch, complex)
    assert len(b) == 12
    theta = chart_angle(b) if angle is None else angle
    rot = np.exp(-1j * theta)
    b = b * rot
    b = b[np.argsort(b.real)]
    assert np.all(np.diff(b.real) > 0)
    sr = [hermite(tuple(b), d) for d in range(15)]
    parts = [_parts(b, j) for j in range(len(b) - 1)]
    s, w, prefix = _gauss_grid(order, panels)
    weights = np.broadcast_to(w, s.shape).ravel()

    def phases(i, lam):
        return np.array([_phase(i, lam), 1 / _phase(i, lam)])

    Va = np.zeros((2, 5), complex)
    Vc = np.zeros((2, 9), complex)
    Vg = np.zeros((2, 15), complex)
    bank = []
    cc = []
    err = []
    L = np.zeros((15, 5, 9), complex)
    gram_a = np.zeros((5, 5), complex)
    gram_c = np.zeros((9, 9), complex)
    jumps = []
    m = np.arange(6)
    n = np.arange(10)
    for i, edge in reversed(list(enumerate(parts))):
        h = edge[1]
        data = _node_data(edge, s)
        z, _, _, D, lq, _ = data
        A = _weight(h, data, 0.5)
        C = _weight(h, data, 5 / 6)
        H = _weight(h, data, 1 / 3)
        ac = z[None, :, :] ** m[:, None, None] * A
        wc = z[None, :, :] ** n[:, None, None] * C
        Sc = np.array([S(z) for S, _ in sr])
        Rc = np.array([R(z) for _, R in sr]) * H
        ia = (ac[:5] @ w).sum(axis=-1)
        ic = (wc[:9] @ w).sum(axis=-1)
        ig = (Rc @ w).sum(axis=-1)
        AP, CP, GP = (phases(i, lam) for lam in (0.5, 5 / 6, 1 / 3))
        ua_left = Va - AP[:, None] * ia
        aj = _cjump(AP[1] / AP[0], Va[0], Va[1])
        cj = _cjump(CP[1] / CP[0], Vc[0], Vc[1])
        bank.append((data, AP[0], AP[1] / AP[0], *Va.copy(), *ua_left))
        cc.append(np.array([[_samples(edge, i, mm, aj[p], cheb) for p in range(5)] for mm in m]))
        Jc = (CP[0] * wc.reshape(10, 1, -1)) * cj[None, :, None]
        jumps.append(Jc)
        gram_a += AP[0] * np.outer(ia, aj)
        gram_c += CP[0] * np.outer(ic, cj)

        # The primitive G knows only m+n, not the two degrees separately.
        def allprefix(values):
            prev = np.cumsum(values @ w, axis=-1)
            off = np.concatenate([np.zeros_like(prev[:, :1]), prev[:, :-1]], axis=-1)
            return values @ prefix.T + off[..., None]

        Vpre = allprefix(wc[:9]) - ic[:, None, None]
        Gpre = allprefix(Rc) - ig[:, None, None]
        mixed = 6 * h ** (-2 / 3) * D**8 * np.exp(-lq / 3 - np.conj(lq) / 2)
        for k, eps in enumerate((1, -1)):
            V = (Vc[k, :, None, None] + CP[k] * Vpre).reshape(9, -1)
            G = (Vg[k, :, None, None] + GP[k] * Gpre).reshape(15, -1)
            # Work with regular and singular pieces of G separately.
            s_scaled = (GP[k] * Sc * mixed).reshape(15, -1)
            n_only = np.conj(AP[k] * z[None, :, :] ** np.arange(5)[:, None, None]).reshape(5, -1)
            L += (-pi * eps / (2j)) * (
                np.einsum(
                    "dt,pt,qt,t->dpq",
                    G,
                    n_only * np.conj(A.ravel()),
                    np.conj(V),
                    weights,
                    optimize=True,
                )
                + np.einsum("dt,pt,qt,t->dpq", s_scaled, n_only, np.conj(V), weights, optimize=True)
            )
        Va = ua_left
        Vc -= CP[:, None] * ic
        Vg -= GP[:, None] * ig
    bank.reverse()
    cc.reverse()
    Cproj = np.concatenate(jumps[::-1], axis=-1)
    first = []
    for i in range(len(parts)):
        vals = np.empty((6, 5, s.size), complex)
        for mm in m:
            for p in range(5):
                data, pa, mu, rup, rlo, lup, llo = bank[i]
                ua = (data, pa, mu, rup[p], rlo[p], lup[p], llo[p])
                vals[mm, p] = _ta(parts, [co[mm, p] for co in cc], i, (mm, p), ua, err).ravel()
        first.append(vals)
    T = np.concatenate(first, axis=-1)
    out = np.einsum("mpz,nqz,z->mnpq", T, Cproj, np.tile(weights, len(parts)), optimize=True)
    out += L[m[:, None] + n[None, :]]
    out *= rot ** (
        -(
            m[:, None, None, None]
            + n[None, :, None, None]
            - np.arange(5)[None, None, :, None]
            - np.arange(9)[None, None, None, :]
            - 1
        )
    )
    gram_a *= rot ** (np.arange(5)[None, :] - np.arange(5)[:, None])
    gram_c *= rot ** (np.arange(9)[None, :] - np.arange(9)[:, None])
    return out, gram_a, gram_c, max(err)


def recurrence(B, A, C):
    val = np.einsum("mp,nq->mnpq", A, C)
    delta = B[1:, :9] - B[:5, 1:] - val
    return np.linalg.norm(delta) / np.linalg.norm(val)


def contract_six(left, right, kernel, gram_c):
    """Contract given ordinary-position polynomials; branch prefactors are external.

    Both tensors use axes (C1,A2,C2,A0,C3,C4). left has already had the
    two simple denominators (A2-C1)(A0-C2) removed. right is holomorphic
    input; conjugated once here for the sphere pairing.
    """
    assert left.shape == (10, 6, 10, 6, 9, 9)
    assert right.shape == (9, 5, 9, 5, 9, 9)
    assert kernel.shape == (6, 10, 5, 9) and gram_c.shape == (9, 9)
    return np.einsum(
        "cadbef,acuv,bdwx,ey,fz,vuxwyz->",
        left,
        kernel,
        kernel,
        gram_c,
        gram_c,
        right.conj(),
        optimize="greedy",
    )


def test_contraction(B, C):
    # Sparse polynomials are a focused orientation/axis regression, not
    # a physical coefficient tensor. Use asymmetric complex weights.
    rng = np.random.default_rng(1907)
    L = np.zeros((10, 6, 10, 6, 9, 9), complex)
    R = np.zeros((9, 5, 9, 5, 9, 9), complex)
    for T in (L, R):
        for _ in range(8):
            idx = tuple(rng.integers(T.shape))
            T[idx] = rng.normal() + 1j * rng.normal()
    expected = 0j
    for c, a, d, b, e, f in zip(*np.nonzero(L), strict=True):
        for v, u, x, w, y, z in zip(*np.nonzero(R), strict=True):
            expected += (
                L[c, a, d, b, e, f]
                * np.conj(R[v, u, x, w, y, z])
                * B[a, c, u, v]
                * B[b, d, w, x]
                * C[e, y]
                * C[f, z]
            )
    got = contract_six(L, R, B, C)
    assert abs(got - expected) < 1e-12 * (1 + abs(expected))
    return got


if __name__ == "__main__":
    from time import perf_counter

    real = np.linspace(-0.55, 0.55, 12)
    box = real + 1j * np.array([0, *[((3 * j + 1) % 7 - 3) / 125 for j in range(1, 11)], 0])
    poly = np.exp(2j * pi * np.arange(12) / 12)
    for name, b in (("uniform", real), ("complex", box), ("polygon", poly)):
        start = perf_counter()
        B, A, C, e = table(b, 28, 8, 96)
        run = perf_counter() - start
        check = recurrence(B, A, C)
        print(name, "seconds", run, "recurrence", check, "endpoints", e, flush=True)
        for ind in ((1, 0, 0, 0), (3, 4, 2, 4), (5, 9, 4, 8), (2, 3, 3, 5)):
            t = evaluate(b, ind, 28, 8, 96)
            delta = abs(B[ind] - t) / (1 + abs(t))
            print(name, ind, complex(B[ind]), complex(t), delta, flush=True)
            assert delta < 1e-8
        assert e < 1e-8 and check < 1e-8
        if name == "complex":
            print("synthetic six-leg contraction", complex(test_contraction(B, C)), flush=True)
        if name == "polygon":
            mask = (
                np.arange(6)[:, None, None, None]
                + np.arange(10)[None, :, None, None]
                - np.arange(5)[None, None, :, None]
                - np.arange(9)[None, None, None, :]
                - 1
            ) % 12 != 0
            print(
                "rotation max",
                np.max(abs(B[mask])),
                "inverse max",
                np.max(abs(B + B[::-1, ::-1, ::-1, ::-1])),
                flush=True,
            )
            assert np.max(abs(B[mask])) < 1e-7
            assert np.max(abs(B + B[::-1, ::-1, ::-1, ::-1])) < 1e-7
