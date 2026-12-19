"""Interval batch of the two axial positions in the separated W18 left block."""

import argparse
from fractions import Fraction as F
from itertools import combinations
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, ctx
from opus_b46_su9_neutral_g5_algebraic import Arb, _walsh, run
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_left_axial import LeftAxial
from opus_b46_su9_neutral_g5_right_pair_ball import _phase


def mat(rows):
    return acb_mat(rows.shape[0], rows.shape[1], rows.ravel().tolist())


def _match(pattern, allowed=None):
    """Exact maximum bipartite row matching on the structural nonzero mask."""
    cols = list(range(pattern.shape[1])) if allowed is None else allowed
    adj = [tuple(j for j in cols if row[j]) for row in pattern]
    used = {}

    def push(i, visited):
        for j in adj[i]:
            if j in visited:
                continue
            visited.add(j)
            if j not in used or push(used[j], visited):
                used[j] = i
                return True
        return False

    for i in range(pattern.shape[0]):
        if not push(i, set()):
            return ()
    return tuple(sorted(used))


def _plan(pattern, rectangular):
    cols = _match(pattern)
    if not cols:
        return ()
    if not rectangular:
        return (cols,)
    n = pattern.shape[1]
    pool = [cols]
    for i, j in combinations(range(n), 2):
        test = tuple(k for k in range(n) if k not in (i, j))
        if test != cols and _match(pattern, test):
            pool.append(test)
    return tuple(pool)


def _skew(M, pool):
    """Ball matrix of signed maximal minors, safely covers rank drops."""
    n = M.shape[1]
    if not pool:
        return acb_mat(n, n)
    for keep in pool:
        a, b = [j for j in range(n) if j not in keep]
        C = mat(M[:, keep])
        d = C.det()
        if d.contains(0):
            continue
        try:
            q = C.solve(-mat(M[:, (a, b)])).tolist()
        except (ValueError, ZeroDivisionError):
            continue
        u, v = [acb(0)] * n, [acb(0)] * n
        u[a] = v[b] = acb(1)
        for k, (x, y) in zip(keep, q, strict=True):
            u[k], v[k] = x, y
        signed = (-1) ** (1 + a + b) * d
        return acb_mat(
            n, n, [signed * (u[i] * v[j] - v[i] * u[j]) for i in range(n) for j in range(n)]
        )
    W = acb_mat(n, n)
    for keep in pool:
        i, j = [h for h in range(n) if h not in keep]
        d = (-1) ** (1 + i + j) * Arb.det(M[:, keep].tolist())
        W[i, j], W[j, i] = d, -d
    return W


class LeftAxialBall:
    def __init__(self, axial, branches=None):
        self.ax = tuple(axial)
        # Only the combinatorial skeleton is imported from LeftAxial.
        mid = [complex(float(x.real.mid()), float(x.imag.mid())) for x in axial]
        template = LeftAxial(mid)
        self.PQ = template.PQ
        self.T = template.T
        self.recipes = template.recipes
        self.n = len(axial)
        if branches is None:
            branches = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
        self.B = np.array(branches, dtype=object)
        ib = np.empty((12, 12), dtype=object)
        for i, j in np.ndindex(ib.shape):
            ib[i, j] = acb(0) if i == j else 1 / (self.B[i] - self.B[j])
        cc = self.T.astype(object) @ ib.T / 2 - ib.sum(axis=1) / 4
        self.cache = []
        self.plans = []
        for ch, d in enumerate(template.cache):
            ix, jx, ell, k, _, _, mask, num, _ = d
            mi, mj = np.minimum(ix, 11), np.minimum(jx, 11)
            aa = (ell[None, :] % 2 == 1) == self.T[:, mi]
            bb = (k[None, :] % 2 == 1) == self.T[:, mj]
            da = np.where(ell[None, :] == 2, np.where(aa, 1, -1).astype(object) * cc[:, mi], 0)
            db = np.where(k[None, :] == 2, np.where(bb, 1, -1).astype(object) * cc[:, mj], 0)
            self.cache.append(
                (ix, jx, ell, k, da[:, :, None], db[:, None, :], mask, num.astype(object))
            )
            pattern = mask[:, None, :, :] & (num != 0)
            if ch == 1:
                pattern = pattern.swapaxes(-1, -2)
            self.plans.append([[_plan(row, ch < 2) for row in group] for group in pattern])
        U = []
        for ch, orient in ((0, 1), (1, -1)):
            ends = self.PQ[ch][1 if orient > 0 else 0]
            idx, degree = map(np.asarray, zip(*ends, strict=True))
            ab = (degree[None, :] % 2 == 1) == self.T[:, idx]
            dc = np.where(ab, 1, -1).astype(object) * cc[:, idx]
            delta = 1 / (orient * (np.array(self.ax, dtype=object)[:, None] - self.B[idx][None, :]))
            core = np.where(
                degree[None, None, :] == 2,
                delta[None, :, :] * (dc[:, None, :] + orient * delta[None, :, :]),
                delta[None, :, :],
            )
            buf = np.stack(
                [core * ab[:, None, :].astype(object), core * (~ab)[:, None, :].astype(object)],
                axis=1,
            )
            U.append([acb_mat(2 * self.n, len(idx), v.ravel().tolist()) for v in buf])
        self.U = U
        self.Ut = [[u.transpose() for u in group] for group in U]
        self.branch_only = [
            self._det(4, s, 0, V[0]) for s, V in enumerate(self._matrices(4, self.B))
        ]

    def _det(self, ch, s, g, M):
        if not self.plans[ch][s][g]:
            return acb(0)
        return Arb.det(M.tolist())

    def _matrices(self, ch, z):
        ix, jx, ell, k, da, db, mask, num = self.cache[ch]
        dd = 1 / (z[ix, None] - z[jx][None, :])
        l2 = ell[:, None] == 2
        k2 = k[None, :] == 2
        core = np.where(
            l2 & k2,
            dd * (da * db + dd * (da - db) - 2 * dd**2),
            np.where(l2, dd * (da - dd), np.where(k2, dd * (db + dd), dd)),
        )
        return core[:, None, :, :] * mask[:, None, :, :].astype(object) * num

    def normalized(self, x):
        a, c, b, d = x
        Z = np.r_[self.B, [c, a, d, b]]
        Q = []
        for ch in range(2):
            MM = self._matrices(ch, Z)
            if ch == 1:
                MM = MM.swapaxes(-1, -2)
            W = np.empty((210, 16, self.n, self.n), dtype=object)
            for s, M in enumerate(MM):
                u, ut = self.U[ch][s], self.Ut[ch][s]
                parts = [_skew(m, ps) for m, ps in zip(M, self.plans[ch][s], strict=True)]
                for f, w in enumerate(_walsh(parts, lambda a, b: a + b, lambda a: -a)):
                    buf = np.array((u * w * ut).entries(), dtype=object).reshape(
                        2, self.n, 2, self.n
                    )
                    W[s, 4 * f : 4 * f + 4] = buf.transpose(0, 2, 1, 3).reshape(4, self.n, self.n)
            Q.append(W)
        for ch in (2, 3):
            MM = self._matrices(ch, Z)
            Q.append(
                np.array(
                    [
                        _walsh(
                            [self._det(ch, s, g, m) for g, m in enumerate(M)],
                            lambda a, b: a + b,
                            lambda a: -a,
                        )
                        for s, M in enumerate(MM)
                    ],
                    dtype=object,
                )
            )
        weights = []
        for z in (a, b):
            P = np.prod(z - self.B)
            part = np.prod(np.where(self.T, z - self.B, 1), axis=1)
            weights.append((1 / part, part / P))
        ans = np.full((self.n, self.n), acb(0), dtype=object)
        for (f, g, h, k, _), (i, j) in self.recipes:
            w = Q[2][:, h] * Q[3][:, k] * self.branch_only * weights[0][i] * weights[1][j]
            use = np.array([not x.is_zero() for x in w])
            if np.any(use):
                ans += np.sum(w[use, None, None] * Q[0][use, f] * Q[1][use, g], axis=0)
        prefac = (
            (a - c)
            * (b - d)
            * np.prod(a - self.B)
            * np.prod(b - self.B)
            * np.prod(c - self.B[2:])
            * np.prod(d - self.B[2:])
        )
        ax = np.prod(np.array(self.ax, dtype=object)[:, None] - self.B[None, 2:], axis=1)
        return ans * prefac * ax[:, None] * ax[None, :] / 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=144)
    args = parser.parse_args()
    ctx.prec = args.bits
    B = tuple(acb(rat(F(2 * j - 11, 20))) for j in range(12))
    z = tuple(rat(F(43, 100)) * _phase(j, 9) for j in range(9))
    x = tuple(
        rat(F(r)) * _phase(i, n)
        for r, i, n in ((".27", 1, 6), (".34", 2, 10), (".30", 2, 6), (".39", 4, 10))
    )
    t = perf_counter()
    S = LeftAxialBall(z)
    print(
        "Constructed static geometry, structurally supported entries",
        [sum(bool(ps) for group in plan for ps in group) for plan in S.plans],
        "seconds",
        perf_counter() - t,
        flush=True,
    )
    t = perf_counter()
    Y = S.normalized(x)
    print("81 axial samples seconds", perf_counter() - t, flush=True)
    a, c, b, d = x
    for i, j in ((0, 4), (1, 3), (2, 8)):
        value = run(B, [c, a, d, b, z[i], z[j]], LROOTS, OROOTS, Arb, physical=True, quiet=True)
        value *= (a - c) * (b - d) * np.prod([q - v for q in (a, b) for v in B])
        value *= np.prod([q - v for q in (c, d, z[i], z[j]) for v in B[2:]])
        assert Y[i, j].overlaps(value), (Y[i, j], value)
        assert Y[i, j].overlaps(Y[j, i])
        print(i, j, Y[i, j], value, flush=True)
    print("Max sample radius", max(float(y.real.rad().max(y.imag.rad())) for y in Y.ravel()))


if __name__ == "__main__":
    main()
