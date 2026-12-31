# ruff: noqa: E402, E501, E701, E702, E731, E741
"""build-copy23: copy 23 of (8,5,4) (build_one4.py) with the tree-level couplings it inherits from the string with superpartners: a fermion mass takes the scalar FIELD, never its conjugate  (R18300-R18309)

show [NUM]  : the fields on, their hand, sector and exact charge u; which fermions are inherited
"""
import collections
import itertools
import sys

import build_one4 as O
import numpy as np

C = collections.Counter


class Point:
    """copy NUM with the exact charge u of build-one4 (2 Q, 3 d, 1 L protected)"""
    def __init__(self, num=23):
        K, s, p, H, F, E8, Y = O.places("8,5,4,0,9", int(num)); self.K, self.s, self.p, self.H, self.F, self.E8, self.Y = K, s, p, H, F, E8, Y
        self.D4 = next(r for a, r, x in s.G if a == "D4"); self.fsec, self.bsec = s.out["f"][2], s.out["s"][2]; self.hf, self.hb = p.fr[:, 6:].sum(1), p.br[:, 6:].sum(1)
        q8 = lambda x: np.round(x @ H.T).astype(int); one = np.eye(7, dtype=int); self.PH = np.linalg.pinv(H) @ H; self.q8f, self.q8b = q8(p.f), q8(p.b)
        self.S = np.flatnonzero(((self.q8b == one[1]).all(1) | (self.q8b == one[5]).all(1)) & (p.lb == 0).all(1) & (self.hb >= 0)); on, _ = p.neutral(); self.neutral = on[np.abs(p.b[on] @ self.D4.T).max(1) < 1e-6]
        # u: rule of build-one4, found again as the direction where three SO(8) eights have the charge -1/2 of the bilinear that joins both opposites of Q
        V = np.vstack([p.b[self.neutral], p.b[self.S] @ (np.eye(33) - self.PH)]); w = np.linalg.svd(V, full_matrices=False); B7 = w[2][w[1] > 1e-6]; x = V @ B7.T; best = None
        for c in itertools.combinations(range(len(x) - 1), len(B7) - 2):
            A = x[[*c, -1]]; U = np.linalg.svd(A)
            if U[1][-1] < 1e-6: continue
            u = U[2][-1] @ B7; q = p.f @ u; k = np.abs(q[np.abs(q) > 1e-5]).min(); q = q / k
            if np.allclose(sorted(np.abs(q[F["Q"][0]])), [1, 1, 1, 5, 5]) and np.allclose(np.abs(q[F["Q"][1]]), 3) and abs(abs(u @ p.f.sum(0) / k) - 24) < .01 and self.count(q) == [2, 0, 3, 1, 0]: best = u / k * np.sign(u @ p.f.sum(0)); break
        self.u = best; self.qf, self.qb = np.round(p.f @ best, 3) + 0., np.round(p.b @ best, 3) + 0.; self.on = self.neutral[np.abs(self.qb[self.neutral]) < 1e-6]


    def count(self, q):
        """pairs left by the exact charge q, by kind"""
        out = []
        for a, b in self.F.values(): x, y = C(np.round(q[a], 2).tolist()), C((np.round(-q[b], 2) + 0.).tolist()); out.append(min((x - y).total(), (y - x).total()))
        return out


def show(num="23"):
    q = Point(num); p, s = q.p, q.s
    print("groups", [(a, x) for a, _, x in s.G], "| fermions by (s sector, hand)", C(zip(q.fsec[:, 2].tolist(), q.hf.tolist(), strict=True)), "| scalars", C(zip(q.bsec[:, 2].tolist(), q.hb.tolist(), strict=True)))
    print("28 field", [(int(i), "28" if q.q8b[i, 1] else "28b", tuple(q.bsec[i].tolist()), float(q.qb[i])) for i in q.S], "| fermion 28b hand", [(tuple(q.fsec[i].tolist()), float(q.hf[i]), float(q.qf[i])) for i in np.flatnonzero((q.q8f == np.eye(7, dtype=int)[5]).all(1))])
    A2 = [r for a, r, x in s.G if a == "A2" and np.abs(r @ p.S[:2].T).max() < 1e-6][0]
    ok = (p.lb == 0).all(1) & ~q.q8b.any(1); print("neutral scalars of hand 0 (one of each pair twice)", [(int(i), tuple(q.bsec[i].tolist()), float(q.qb[i]), "SO(8)" if np.abs(p.b[i] @ q.D4.T).max() > 1e-6 else "whole") for i in np.flatnonzero(ok & (q.hb == 0))][:40])
    print("fields of charge 0 (index, sector, weight under the other SU(3))", [(int(i), tuple(q.bsec[i].tolist()), tuple(np.round(p.b[i] @ A2.T).astype(int).tolist())) for i in q.on])
    print("neutral scalars with charge", [(int(i), float(q.qb[i]), tuple(q.bsec[i].tolist())) for i in q.neutral if q.qb[i]])
    for k, (a, b) in q.F.items(): print(k, "fields", [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i]), tuple(np.round(p.f[i] @ A2.T).astype(int).tolist())) for i in a], "| opposites", [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i]), tuple(np.round(p.f[i] @ A2.T).astype(int).tolist())) for i in b])
    print("eights", [(k, [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i])) for i in a], [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i])) for i in b]) for k, (a, b) in q.E8.items()])


def snf(A):
    """whole solutions: returns a function that says if t is a whole combination of the rows of A (all whole numbers)"""
    A = [list(map(int, r)) for r in A]; piv = []; c = 0
    while A and c < len(A[0]):
        while True:
            nz = [r for r in A if r[c]]
            if not nz: break
            m = min(nz, key=lambda r: abs(r[c])); rest = [r for r in A if r is not m]; rest = [[a - (r[c] // m[c]) * b for a, b in zip(r, m, strict=True)] for r in rest]
            if not any(r[c] for r in rest): piv.append((c, m)); A = [r for r in rest if any(r)]; break
            A = [m, *rest]
        c += 1

    def inside(t):
        t = list(map(int, t))
        for c, m in piv:
            if t[c] % m[c]: return False
            k = t[c] // m[c]; t = [a - k * b for a, b in zip(t, m, strict=True)]
        return not any(t)
    return inside


def match(A, B, ok):
    """largest number of pairs"""
    from scipy.optimize import linear_sum_assignment
    if not len(A) or not len(B): return 0
    w = np.array([[bool(ok(a, b)) for b in B] for a in A]) * 1; i, j = linear_sum_assignment(-w); return int(w[i, j].sum())


def parity(num="23"):
    """masses allowed at ANY order: total left vector a whole combination of those of the fields on and of the four weights of J (scalar 28)"""
    q = Point(num); p = q.p; z = lambda x: np.round(72 * np.atleast_2d(x)).astype(int)
    al = np.vstack([r for _, r, _ in q.s.G if np.abs(r @ np.vstack([p.S, q.H, q.D4]).T).max() < 1e-6]); print("other simple force broken by the fields:", len(al), "simple roots")
    for name, use in (("fields of charge 0 and the 28", True), ("without the 28", False)):
        J = []                                                                # S = v J: components (1,2), (3,4), (5,6), (7,8) of the 28
        if use:
            i = next(i for i in q.S if q.q8b[i, 1]); w = p.b[i] - p.b[i] @ q.PH; f = [np.eye(7)[k] - (np.eye(7)[k - 1] if k else 0) if k < 7 else -np.eye(7)[6] for k in range(8)]; f = np.array(f) if q.q8b[i, 1] else -np.array(f); D = np.linalg.pinv(q.H).T; J = [w + (f[k] + f[k + 1]) @ D for k in (0, 2, 4, 6)]
        inside = snf(z(np.vstack([p.b[q.on], *([J] if use else [])])).tolist()); ok = lambda a, b: inside(z(p.f[a] + p.f[b])[0])
        print("##", name, "| fields on", len(q.on))
        for k, (a, b) in q.F.items():
            if len(b): print("  ", k, "pairs", min(len(a), len(b)), "allowed by u", match(a, b, lambda i, j: abs(q.qf[i] + q.qf[j]) < .01), "allowed by every charge", match(a, b, ok))
        # eights: components; a mass joins two components with opposite total charge once J is on: any two components of the eights of opposite hypercharge
        e = np.flatnonzero(((np.abs(q.q8f).sum(1) == 1) & ((q.q8f[:, 0] == 1) | (q.q8f[:, 6] == 1))) | (np.abs(q.q8f).sum(1) == 2) & False); rows = []
        same = lambda i: np.flatnonzero((np.abs(p.f - p.f @ q.PH - (p.f[i] - p.f[i] @ q.PH)).max(1) < 1e-6) & (p.fr == p.fr[i]).all(1) & (q.fsec == q.fsec[i]).all(1))
        up, dn = [i for i in e if q.Y[i] > .1], [i for i in e if q.Y[i] < -.1]; can = lambda i, j: any(inside(z(p.f[a] + p.f[b])[0]) for a in same(i) for b in same(j))
        for i in up: rows.append((int(i), int(q.fsec[i, 2]), float(q.qf[i]), [int(j) for j in dn if can(i, j)]))
        print("   half charges +1/2 (index, c, u, partners allowed)", rows, "| -1/2", [(int(j), int(q.fsec[j, 2]), float(q.qf[j])) for j in dn], "| pairs that can weigh", match(up, dn, can), "of", len(up))
        for w in {tuple(v) for v in np.round(p.f @ q.D4.T).astype(int).tolist() if min(v) >= 0 and any(v)}:
            h = np.flatnonzero((np.round(p.f @ q.D4.T).astype(int) == w).all(1)); neg = lambda i: np.flatnonzero((np.abs(p.f @ q.D4.T + p.f[i] @ q.D4.T).max(1) < 1e-6) & (np.abs(p.f - p.f @ np.linalg.pinv(q.D4) @ q.D4 - (p.f[i] - p.f[i] @ np.linalg.pinv(q.D4) @ q.D4)).max(1) < 1e-6)); print("   SO(8)", w, [(int(i), int(q.fsec[i, 2]), float(q.qf[i])) for i in h], "own or mutual masses", [(int(i), int(j)) for i in h for j in h if i <= j and any(inside(z(p.f[i] + p.f[k])[0]) for k in neg(j))])


if __name__ == "__main__": {"show": show, "parity": parity}[sys.argv[1]](*sys.argv[2:])
