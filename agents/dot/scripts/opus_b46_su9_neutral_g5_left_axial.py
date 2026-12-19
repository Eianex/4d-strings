"""Batched axial interpolation for the rational SU(9) W18 left block.

Both axial insertions occupy the same-sign slots of each of two Wick
determinants. Their dependence is evaluated with complementary minors and
a two-dimensional nullspace instead of evaluating 81 fresh sheet sums.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path

import numpy as np
from opus_b46_su9_neutral_g5_algebraic import _sheet_recipes, integral_frame, run
from opus_b46_su9_neutral_g5_four_leg_pair import (
    CTL,
    LROOTS,
    OROOTS,
    B,
    ComplexField,
    _evaluate,
    _points,
    _scale,
)
from opus_b46_su9_neutral_g5_left_extended import complementary_minors, eliminate, grid, transformed


def _hadamard(n):
    k = 1 << n
    return np.array([[(-1) ** (i & j).bit_count() for j in range(k)] for i in range(k)])


def _minors(mat):
    """Skew matrix of signed maximal minors of (r by r+2) matrices."""
    _, _, vh = np.linalg.svd(mat.astype(complex, copy=False), full_matrices=True)
    N = vh[..., -2:, :].conjugate()
    W = N[..., 0, :, None] * N[..., 1, None, :] - N[..., 1, :, None] * N[..., 0, None, :]
    n = W.shape[-1]
    row, col = np.triu_indices(n, 1)
    w = W[..., row, col]
    idx = np.argmax(abs(w), axis=-1)
    i, j = row[idx], col[idx]
    keep = np.arange(n) != i[..., None]
    keep &= np.arange(n) != j[..., None]
    ids = np.broadcast_to(np.arange(n), keep.shape)[keep].reshape(*i.shape, n - 2)
    if mat.dtype == np.dtype(np.clongdouble) and mat.dtype != np.dtype(complex):
        return complementary_minors(mat, ids, i, j)
    minor = np.take_along_axis(mat, ids[..., None, :], axis=-1)
    norm = np.linalg.det(minor) * (-1.0) ** (1 + i + j)
    denom = np.take_along_axis(w, idx[..., None], axis=-1)[..., 0]
    return W * (norm / denom)[..., None, None]


class LeftAxial:
    def __init__(self, axial, branches=None):
        self.ax = np.asarray(axial, dtype=np.result_type(np.asarray(axial).dtype, complex))
        use_extended = self.ax.dtype != np.dtype(complex)
        dtype = np.longdouble if use_extended else float
        self.branch = (
            np.arange(-11, 12, 2, dtype=dtype) / 20
            if branches is None
            else np.asarray(branches, dtype=self.ax.dtype)
        )
        self.det = eliminate if use_extended else np.linalg.det
        branch = self.branch
        E = np.array(integral_frame((*LROOTS, *OROOTS)))
        n = len(branch)
        self.n = n
        co = [i for i in range(8) if np.any(E[:, i])]
        PQ = [
            (
                tuple((i, k) for i, v in enumerate(E) for k in range(max(0, v[j]))),
                tuple((i, k) for i, v in enumerate(E) for k in range(max(0, -v[j]))),
            )
            for j in co
        ]
        uses = [tuple(sorted({i - n for i, k in (*P, *Q) if i >= n})) for P, Q in PQ]
        assert [len(P) for P, Q in PQ] == [4, 10, 3, 5, 4]
        assert uses == [(1, 3, 4, 5), (0, 2, 4, 5), (2, 3), (0, 1), ()]
        self.recipes = tuple(_sheet_recipes(uses, 6, (1, 3)))
        masks = np.zeros((462, n), bool)
        for k, sub in enumerate(combinations(range(1, n), 5)):
            masks[k, list((0, *sub))] = True
        P, Q = PQ[-1]
        ap = sum((k % 2 == 1) == masks[:, i] for i, k in P)
        bn = sum((k % 2 == 1) != masks[:, i] for i, k in Q)
        self.T = masks[ap == bn]
        assert len(self.T) == 210
        ib0 = np.subtract.outer(branch, branch)
        np.fill_diagonal(ib0, 1)
        ib0 = 1 / ib0
        np.fill_diagonal(ib0, 0)
        self.cc = self.T @ ib0.T / 2 - ib0.sum(axis=1) / 4
        self.PQ = PQ
        self.cache = []
        self.vectors = []
        full = (PQ[0][0][:-2], PQ[0][1]), (PQ[1][0], PQ[1][1][:-2]), *PQ[2:]
        for (P, Q), use in zip(full, uses, strict=True):
            self.cache.append(self._prepare(P, Q, tuple(i for i in use if i < 4)))
        for ch, orient in ((0, 1), (1, -1)):
            ends = PQ[ch][1 if orient > 0 else 0]
            idx, degree = map(np.asarray, zip(*ends, strict=True))
            assert np.max(idx) < n
            ab = (degree[None, :] % 2 == 1) == self.T[:, idx]
            dc = np.where(ab, 1, -1) * self.cc[:, idx]
            d = 1 / (orient * (self.ax[:, None] - branch[idx][None, :]))
            core = np.where(
                degree[None, None, :] == 2,
                d[None, :, :] * (dc[:, None, :] + orient * d[None, :, :]),
                d[None, :, :],
            )
            self.vectors.append(np.stack([core * ab[:, None, :], core * ~ab[:, None, :]], axis=1))
        self.branch_only = self.det(self._matrices(self.cache[-1], branch)[:, 0])

    def _prepare(self, P, Q, used):
        ix, ell = map(np.asarray, zip(*P, strict=True))
        jx, k = map(np.asarray, zip(*Q, strict=True))
        ii, jj = self.n > ix, self.n > jx
        mask = np.ones((210, len(P), len(Q)), bool)
        aa = (ell[None, :] % 2 == 1) == self.T[:, np.minimum(ix, self.n - 1)]
        bb = (k[None, :] % 2 == 1) == self.T[:, np.minimum(jx, self.n - 1)]
        da = np.where(
            ell[None, :] == 2, np.where(aa, 1, -1) * self.cc[:, np.minimum(ix, self.n - 1)], 0
        )
        db = np.where(
            k[None, :] == 2, np.where(bb, 1, -1) * self.cc[:, np.minimum(jx, self.n - 1)], 0
        )
        mask &= ~((ii[:, None] & jj[None, :])[None, :, :] & (aa[:, :, None] == bb[:, None, :]))
        signs = np.array(list(product((1, -1), repeat=len(used))), int).reshape(
            1 << len(used), len(used)
        )
        src = np.zeros((len(signs), len(P)), int)
        dst = np.zeros((len(signs), len(Q)), int)
        for j, i in enumerate(used):
            src[:, ix == self.n + i] = signs[:, j, None]
            dst[:, jx == self.n + i] = signs[:, j, None]
        num = np.where(
            ii[None, None, :, None],
            np.where(
                jj[None, None, None, :], 1, np.where(aa[:, None, :, None], 1, dst[None, :, None, :])
            ),
            np.where(
                jj[None, None, None, :],
                np.where(bb[:, None, None, :], 1, src[None, :, :, None]),
                src[None, :, :, None] + dst[None, :, None, :],
            ),
        )
        return ix, jx, ell, k, da[:, :, None], db[:, None, :], mask, num, _hadamard(len(used))

    @staticmethod
    def _matrices(cache, z):
        ix, jx, ell, k, da, db, mask, num, _ = cache
        dd = 1 / (z[ix, None] - z[jx][None, :])
        l2 = ell[:, None] == 2
        k2 = k[None, :] == 2
        core = np.where(
            l2 & k2,
            dd * (da * db + dd * (da - db) - 2 * dd**2),
            np.where(l2, dd * (da - dd), np.where(k2, dd * (db + dd), dd)),
        )
        return core[:, None, :, :] * mask[:, None, :, :] * num

    def raw(self, a, c, b, d):
        branch = self.branch
        z = np.r_[branch, [c, a, d, b]]
        Q = []
        for ch in range(2):
            MM = self._matrices(self.cache[ch], z)
            if ch == 1:
                MM = MM.swapaxes(-1, -2)
            W = _minors(MM)
            W = np.einsum("sgij,gf->sfij", W, self.cache[ch][-1], optimize=True)
            V = self.vectors[ch]
            T = np.einsum("suzr,sfrt,svwt->sfuvzw", V, W, V, optimize=True)
            Q.append(T.reshape(210, 16, len(self.ax), len(self.ax)))
        for ch in (2, 3):
            MM = self._matrices(self.cache[ch], z)
            F = self.det(MM) @ self.cache[ch][-1]
            Q.append(F)

        weights = []
        for x in (a, b):
            P = np.prod(x - branch)
            part = np.prod(np.where(self.T, x - branch, 1.0), axis=1)
            weights.append((1 / part, part / P))
        ans = np.zeros((len(self.ax), len(self.ax)), dtype=self.ax.dtype)
        for mask, bits in self.recipes:
            w = Q[2][:, mask[2]] * Q[3][:, mask[3]] * self.branch_only
            w *= weights[0][bits[0]] * weights[1][bits[1]]
            ans += np.einsum("s,sij,sij->ij", w, Q[0][:, mask[0]], Q[1][:, mask[1]], optimize=False)
        return ans / 4  # Each of the two axial determinants omits a four-sign Walsh factor.

    def normalized(self, x):
        a, c, b, d = x
        branch = self.branch
        prefactor = (
            (a - c)
            * (b - d)
            * np.prod(a - branch)
            * np.prod(b - branch)
            * np.prod(c - branch[2:])
            * np.prod(d - branch[2:])
        )
        ax = np.prod(self.ax[:, None] - branch[None, 2:], axis=1)
        return self.raw(a, c, b, d) * prefactor * ax[:, None] * ax[None, :]


def exact_left_degree():
    """Verify the charge bounds controlling all finite divisor powers."""
    E = np.array(integral_frame((*LROOTS, *OROOTS)))
    branches, ordinary = E[:12], E[12:][[1, 0, 3, 2, 4, 5]]
    assert np.all(np.sum(ordinary * ordinary, axis=1) == 2)
    odd = np.array([1, 0, 1, 0, 0, 0])
    # The Jacobian dz_cover/dz gives t^-1 and extracting y gives
    # another t^-1 for A. The surviving powers in z-b=t^2 are integral.
    allowed_branch_power = ((ordinary @ branches.T) - odd[:, None]) // 2
    degree_clear = np.array([12, 10, 12, 10, 10, 10])
    for i, row in enumerate(allowed_branch_power):
        assert np.min(row) >= -1
        if not odd[i]:
            assert np.min(row[:2]) >= 0
    gram = ordinary @ ordinary.T
    simple = tuple((i, j) for i, j in combinations(range(6), 2) if gram[i, j] < 0)
    assert simple == ((0, 1), (2, 3)) and all(gram[i, j] == -1 for i, j in simple)
    # Two determinant endpoints decay as z^-2. Each odd sheet weight
    # supplies z^-6. Clearing the two crossing poles adds one per endpoint.
    degree = degree_clear - 2 - 6 * odd + np.array([1, 1, 1, 1, 0, 0])
    assert tuple(degree) == (5, 9, 5, 9, 8, 8)
    return tuple(int(k) for k in degree)


def collision_orders():
    """Forbidden numerator coefficients at the unramified origin.

    With ordinary points in S approaching an unmarked point, the least left
    power is min[(|P_+|²+|P_-|²)/2-|S|] over the two-sheet allocations.
    Clearing the two crossed denominators adds one for each fully internal
    pair. The separated branch prefactors are analytic and nonzero there.
    """
    assert np.all(B != 0)
    E = np.array(integral_frame((*LROOTS, *OROOTS))[-6:])[[1, 0, 3, 2, 4, 5]]
    for k in range(2, 7):
        for inds in combinations(range(6), k):
            P = E[list(inds)]
            degree = min(
                (np.sum((a @ P) ** 2) + np.sum(((1 - a) @ P) ** 2)) // 2 - k
                for a in map(np.array, product((0, 1), repeat=k))
            ) + sum(set(pair).issubset(inds) for pair in ((0, 1), (2, 3)))
            if degree > 0:
                yield inds, int(degree)


def exact_collision_mask():
    powers = np.indices((6, 10, 6, 10, 9, 9))
    out = np.zeros(powers.shape[1:], dtype=bool)
    rules = tuple(collision_orders())
    assert len(rules) == 29
    for inds, degree in rules:
        out |= sum(powers[j] for j in inds) < degree
    assert np.count_nonzero(out) == 4138
    return out


def check():
    print("Exact left ordinary degrees", exact_left_degree(), flush=True)
    axis = _points(1.19, 9)
    S = LeftAxial(axis)
    for x in CTL:
        m = S.raw(*x)
        assert np.linalg.norm(m - m.T) < 1e-10 * np.linalg.norm(m)
        a, c, b, d = x
        for i, j in ((0, 2), (4, 6), (7, 8)):
            ref = run(
                B,
                [c, a, d, b, axis[i], axis[j]],
                LROOTS,
                OROOTS,
                ComplexField(),
                physical=True,
                quiet=True,
            )
            err = abs(ref - m[i, j]) / abs(ref)
            print("Axial minors vs direct sheet sum", err, flush=True)
            assert err < 1e-8


_WORKER = None


def _init(axis, branches=None):
    global _WORKER
    _WORKER = LeftAxial(axis, branches)


def _job(x):
    return _WORKER.normalized(x)


def full(rr, workers, *, extended=False, offsets=(0,) * 6, branches=None):
    assert rr[4] == rr[5] and offsets[4] == offsets[5]
    shape = (6, 10, 6, 10, 9, 9)
    pts = product(
        *[
            grid(r, n, t, extended=extended)
            for r, n, t in zip(rr[:4], shape[:4], offsets[:4], strict=True)
        ]
    )
    axis = grid(rr[4], 9, offsets[4], extended=extended)
    with ProcessPoolExecutor(
        max_workers=workers, initializer=_init, initargs=(axis, branches)
    ) as pool:
        vals = []
        for j, W in enumerate(pool.map(_job, pts, chunksize=8), 1):
            vals.append(W)
            if j % 300 == 0:
                print("Batched left fibres", j, flush=True)
    data = np.array(vals).reshape(shape)
    spectrum = (
        transformed(data, offsets) if extended or any(offsets) else np.fft.fftn(data) / data.size
    )
    T = _scale(spectrum, rr)
    ax = [(-1.24 + 0.03j) * rr[4] / 1.19, (1.22 - 0.08j) * rr[5] / 1.19]
    check_axis = LeftAxial(np.asarray(ax, dtype=axis.dtype), branches)
    for x in CTL:
        x = tuple(u * r / 0.92 if max(rr) < 0.6 else u for u, r in zip(x, rr[:4], strict=True))
        ref = check_axis.normalized(x)[0, 1]
        z = _evaluate(T, (*x, *ax))
        err = abs(z - ref) / abs(ref)
        print("Six-variable left off-grid reconstruction", err, flush=True)
        assert err < 1e-7
    return T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--large-circles", action="store_true")
    parser.add_argument("--radii", nargs=6)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--offsets", nargs=6, default=("0",) * 6)
    args = parser.parse_args()
    check()
    if args.save is None:
        return
    if args.large_circles:
        rr = (
            (".81", ".96", ".72", "1.06", "1.24", "1.24")
            if args.alternate
            else (".73", ".92", ".82", "1.10", "1.19", "1.19")
        )
    else:
        rr = (
            (".185", ".27", ".225", ".32", ".40", ".40")
            if args.alternate
            else (".27", ".34", ".30", ".39", ".43", ".43")
        )
    if args.radii is not None:
        rr = tuple(args.radii)
    dtype = np.longdouble if args.extended else float
    if args.extended and np.finfo(dtype).nmant <= np.finfo(float).nmant:
        raise RuntimeError("The host does not provide extended precision")
    np.save(
        args.save,
        full(
            tuple(map(dtype, rr)),
            args.workers,
            extended=args.extended,
            offsets=tuple(map(dtype, args.offsets)),
        ),
    )


if __name__ == "__main__":
    main()
