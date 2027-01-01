# ruff: noqa: E501, E731, E741, N803, N806
"""build-weakthree: the direction in which the weak SU(3) of string 73 becomes SU(2) (report build-weakthree.md; needs local/twelve_*_8.pkl of build_twelve.py)

fields NUMBER:PLACE  : neutral scalars by box, plane and forces; mass products of the extra pairs with one of them
"""
import collections
import sys

import build_ten as T10
import build_twelve as W
import numpy as np
from build_nolock import KIND

C = collections.Counter
ONE = np.array([0] * 6 + [12] * 3)


def moves():
    """labels (E6 part, in twelfths) of the roots that the supercurrent adds in each plane when the picture goes up; order twelve: weights equal to the exponents"""
    _, _, _, _, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / 12
    v = np.array([1, 7, -8]) / 12
    out = []
    for i in range(3):
        ok = [r for r in r6 if abs((q := r @ x - v[i]) - round(q)) < 1e-6]
        out.append(np.round(12 * np.array(ok) @ S.T).astype(int))
    return out


def reach(most=3):
    """{number of moves in planes (1, 2, 3): set of sums of the E6 labels}"""
    M, out = moves(), {(0, 0, 0): {(0,) * 6}}
    for _ in range(most):
        for n, s in list(out.items()):
            if sum(n) < most:
                for i in range(3):
                    k = tuple(a + (b == i) for b, a in enumerate(n))
                    out.setdefault(k, set()).update(tuple((np.array(x) + m).tolist()) for x in s for m in M[i])
    return out


class Str:
    """chiral fields of string NUMBER:PLACE in even boxes: scalars (p, z) and fermions (p, z of their chiral field), z = labels with plane sum 12"""
    def __init__(self, name):
        i, j = map(int, name.split(":"))
        self.d, self.o = W.look(W.load()[i])[j]
        o = self.o
        p, s = o.p, o.s
        self.S = np.array(p.S)
        up = np.flatnonzero(p.br[:, 6:].sum(1) == 12)
        self.p, self.z, self.box = p.b[up], p.br[up], (12 - s.out["s"][2][up, 0]) % 12
        self.idx = {int(a): b for b, a in enumerate(up)}
        fe = np.flatnonzero(p.fr[:, 6:].sum(1) == -6)
        self.fp, self.fz = p.f, p.fr + np.array([0] * 6 + [6] * 3)
        assert set(fe) <= set(np.flatnonzero(s.out["f"][2][:, 2] == 0))
        self.chir = np.isin(np.arange(len(p.f)), fe)
        self.neutral = np.array([self.idx[int(a)] for a in o.neutral if int(a) in self.idx])
        self.R = reach()
        self.key = lambda a: tuple(np.round(72 * a).astype(int).tolist())
        self.at = collections.defaultdict(list)
        for a in range(len(self.p)):
            self.at[self.key(self.p[a])].append(a)
        weak = next(r for n, r, w in s.G if (np.abs(self.S[3] @ r.T) > 1e-6).any())
        col = next(r for n, r, w in s.G if (np.abs(self.S[:2] @ r.T) > 1e-6).any())
        self.wr = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(weak) @ weak).max(1) < 1e-6]
        self.cr = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(col) @ col).max(1) < 1e-6]
        self.names = [(f"{n}@{w}" + ("weak" if r is weak else "colour" if r is col else ""), r) for n, r, w in s.G]

    def ok(self, zs):
        """product of chiral fields with labels zs (sum of p already zero): allowed by the right-moving side"""
        s = np.sum(zs, 0)
        n = (s[6:] - 12) / 12
        if (n < -1e-9).any() or (n != np.round(n)).any() or n.sum() != len(zs) - 3:
            return False
        return tuple((-s[:6]).astype(int).tolist()) in self.R.get(tuple(int(x) for x in n), ())

    def rep(self, p):
        """charges: non-zero labels under every simple force"""
        out = []
        for n, r in self.names:
            l = np.round(r @ p).astype(int)
            if l.any():
                out.append(n + "".join(f"{x:+d}" if x else "0" for x in l))
        return " ".join(out) or "single"

    def born(self, a, z):
        return f"box {a}" if a else "plane " + str(int(np.argmax(z[6:])) + 1)

    def mass(self, A, B, on):
        """{(i, j): fields phi of ON with a product f_i f_j phi}"""
        out = {}
        for i in A:
            for j in B:
                if self.chir[i] and self.chir[j]:
                    v = [a for a in on if np.abs(self.fp[i] + self.fp[j] + self.p[a]).max() < 1e-6 and self.ok([self.fz[i], self.fz[j], self.z[a]])]
                    if v:
                        out[int(i), int(j)] = v
        return out


def fields(name):
    st = Str(name)
    F = st.o.p.F
    print("neutral chiral scalars", len(st.neutral))
    c = C()
    for a in st.neutral:
        c[st.born(st.box[a], st.z[a]), st.rep(st.p[a])] += 1
    for k, v in sorted(c.items()):
        print("   ", v, *k)
    for k in KIND:
        m = st.mass(F[k], F["~" + k], st.neutral)
        print(k, "pairs: rows", [st.rep(st.fp[i]) for i in F[k]] if len(F[k]) < 7 else len(F[k]), "columns", [st.rep(st.fp[i]) for i in F["~" + k]] if len(F["~" + k]) < 7 else len(F["~" + k]))
        for (i, j), v in sorted(m.items()):
            print("     ", int(np.flatnonzero(F[k] == i)[0]), int(np.flatnonzero(F["~" + k] == j)[0]), [(int(a), st.born(st.box[a], st.z[a]), st.rep(st.p[a])) for a in v])


if __name__ == "__main__":
    {"fields": fields}[sys.argv[1]](*sys.argv[2:])
