# ruff: noqa: E501, E731, E741, N803, N806
"""build-planeamp: collisions of two families that are two turned planes, in the strings of one generator (report build-planeamp.md)

Needs build_onebest.py, build_oneturn.py and data/build_oneturn_strings.txt of branch build-excess on the path (first argument LIST = that file).
table LIST NUMBER    : string NUMBER: labels of every ordinary fermion, every product of four massless fermions that the charges allow, lowest pole in each channel
scalars LIST NUMBER  : the massless scalars that the box-0 fields exchange
amp                  : the amplitude as a function of the plane: twins, sum of the two orders, residues at levels 0 and 1, first corrections (symbolic and with numbers)
"""
import ast
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def strings(path):
    for row in open(path):
        if row.startswith("#"):
            continue
        z = [x.strip() for x in row.split("|")]
        yield int(z[0]), "alone True" in row, np.array(ast.literal_eval(z[-2].replace("place36", ""))) / 36, np.array(ast.literal_eval(z[-1].replace("V36", ""))) / 36


class Matter:
    """left-handed massless fermions with P, R (six + three components), name and plane"""
    def __init__(self, place, v):
        import build_onebest as O
        import build_oneturn as T
        from build_choose import right
        from build_nolock import Place
        T.other("E6E6E6A2A2")                                                # lattice of the list
        s = O.One(vb=[v[T.OFF[i]:T.OFF[i + 1]] for i in range(len(T.TYPES))]).spectrum()
        p = self.p = Place(s, place)
        self.P, self.box = p.f, s.out["f"][2][:, 0]
        self.w, self.lab = np.round(72 * p.f).astype(int), p.fr.astype(int)
        self.R = np.c_[p.fr[:, :6] / 6 @ right()["inv"], p.fr[:, 6:] / 6]
        assert np.abs((self.P**2).sum(1) - 2).max() < 1e-6 and np.abs((self.R**2).sum(1) - .75).max() < 1e-6
        a, b, x, c = place
        col = (2 * a + b) / 3, (a + 2 * b) / 3
        y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
        g = p.g * np.round(self.P @ np.array([a, b, c]).T).astype(int)
        tri, weak, Y = (g[:, 0] - g[:, 1]) % 3, g[:, 2] != 0, np.round(6 * p.g * self.P @ y).astype(int)
        q = p.F["Q"][0]
        if tri[q] == 2:
            tri = -tri % 3
        sg = 1 if Y[q] == 1 else -1
        kind = {(1, True, 1): "Q", (2, False, -4): "u", (2, False, 2): "d", (0, True, -3): "L", (0, False, 6): "e"}
        kind |= {((-t) % 3, w, -h): "~" + k for (t, w, h), k in list(kind.items())}
        self.kind = [kind.get((int(t), bool(w), int(sg * h)), "") if not g[i, :2].all() or t else "" for i, (t, w, h) in enumerate(zip(tri, weak, Y, strict=True))]
        self.sum = self.lab[:, 6:].sum(1)
        self.plane = np.where((self.box == 0) & (self.sum == -3), np.argmax(self.lab[:, 6:], 1) + 1, 0)
        self.G = s.G
        self.name = [f"{k}{pl}" if pl else f"{k}({b})" if k else "" for k, pl, b in zip(self.kind, self.plane, self.box, strict=True)]


def levels(M, i, j, k, l):
    """left-handed i, j -> k, l: first pole in s (ij), t (ik), u (il)"""
    P, R = M.P, M.R
    return tuple(round(float(1 + max(a, b)), 3) for a, b in ((P[i] @ P[j], R[i] @ R[j] - .75), (-P[i] @ P[k], -R[i] @ R[k] - .25), (-P[i] @ P[l], -R[i] @ R[l] - .25)))


def products(M):
    """all i j -> k l (left, left to left, left) between ordinary fields that charges allow, besides i j -> i j; and all products of four left-handed ones"""
    on = [i for i, n in enumerate(M.name) if n]
    by = collections.defaultdict(list)
    for i, j in itertools.combinations_with_replacement(on, 2):
        by[tuple(M.w[i] + M.w[j]) + tuple(M.lab[i] + M.lab[j])].append((i, j))
    out = collections.defaultdict(C)
    for v in by.values():
        for (i, j), (k, l) in itertools.combinations(v, 2):
            a, b = sorted((M.name[i], M.name[j])), sorted((M.name[k], M.name[l]))
            if a > b:
                a, b, i, j, k, l = b, a, k, l, i, j
            s, t, u = levels(M, i, j, k, l)
            out[tuple(a), tuple(b)][s, *sorted((t, u))] += 1
    four = C()
    for x, v in by.items():
        for i, j in v:
            for k, l in by.get(tuple(-z for z in x), ()):
                four[tuple(sorted(M.name[q] for q in (i, j, k, l)))] += 1
    return out, four


def table(path, num="12"):
    z = next(r for r in strings(path) if r[0] == int(num))
    M = Matter(z[2], z[3])
    print("string", num, "+".join(f"{a}@{w}" for a, _, w in M.G), "| fermions", len(M.P), "of our kinds", sum(bool(n) for n in M.name), "| sums of the plane labels", C(M.sum.tolist()))
    n = C(M.name)
    print("weights by name", {k: v for k, v in sorted(n.items()) if k})
    first = {}
    for i, x in enumerate(M.name):
        if M.plane[i] and x not in first:
            first[x] = i
    for k in ("Q", "u", "e"):
        v = [first.get(f"{k}{q}") for q in (1, 2, 3)]
        G = np.array([[max(M.P[i] @ M.P[j] for j in np.flatnonzero(np.array(M.name) == f"{k}{b + 1}")) for b in range(3)] for i in v])
        print("  ", k, "P.P between planes, same weight:", G.round(2).tolist())
    out, four = products(M)
    print("products of four left-handed fields:", dict(four))
    print("i j -> k l, other than elastic (names; lowest level in s, and in the other two channels):")
    keep = collections.defaultdict(C)
    for (a, b), c in out.items():
        if a == b:
            keep["same names both sides (colour, weak or copies change)", ""].update(c)
        else:
            keep[" ".join(a), " ".join(b)].update(c)
    for k, c in sorted(keep.items(), key=str):
        if not any("~" in x for x in k):
            print("   ", *k[:1], "->", *k[1:], dict(c))
    print("with a mirror field ~:", sum(any("~" in x for x in k) for k in keep), "kinds")


def scalars(path, num="12"):
    """the massless scalars that a pair of left-handed fields makes in box 0, and the pairs that share one; those with colour join quarks to leptons"""
    z = next(r for r in strings(path) if r[0] == int(num))
    M = Matter(z[2], z[3])
    p = M.p
    print("bosons of the string", p.b.shape, p.br.shape, "norms P", C(np.round((p.b**2).sum(1), 3).tolist()), "first labels", p.br[:3].tolist())
    on = [i for i, n in enumerate(M.name) if n and M.plane[i]]
    have = {tuple(a) for a in np.round(72 * p.b).astype(int)}
    by = collections.defaultdict(C)
    for i, j in itertools.combinations(on, 2):
        if levels(M, i, j, i, j)[0] == 0 and M.plane[i] != M.plane[j]:
            w = tuple(M.w[i] + M.w[j])
            by[w, 6 - M.plane[i] - M.plane[j]][" ".join(sorted((M.name[i], M.name[j])))] += 1
    print("pairs with a massless scalar in s, its plane, in the list of bosons (P or -P):")
    for k, v in C((pl, tuple(sorted(c)), w in have, tuple(-x for x in w) in have) for (w, pl), c in by.items()).items():
        print("   plane", k[0], k[1], "P listed", k[2], "-P listed", k[3], "| weights", v)


def ratio(l, r, x, y, w):
    """the six Gammas; l, r = (13, 12, 14)"""
    from mpmath import gamma, rgamma
    return gamma(1 + l[0] - x) * gamma(1 + l[1] - y) * gamma(1 + l[2] - w) * rgamma(x - r[0]) * rgamma(y - r[1]) * rgamma(w - r[2])


def amp():
    """x, y, w = (s, t, u)/M1^2, x + y + w = 0; i(1) j(3) -> i j; A_same for one plane, A_diff for two; ell = P_i.P_j"""
    import mpmath as m
    m.mp.dps = 30
    same, diff = (0, -1, -1), (-1, -1, 0)
    L = lambda e: (e, -2, -e)
    x, y = m.mpf("0.37"), m.mpf("-0.21")
    w = -x - y
    print("twins (ell 2): A_diff/A_same", m.nstr(ratio(L(2), diff, x, y, w) / ratio(L(2), same, x, y, w), 12), "| w/x", m.nstr(w / x, 12))
    print("   A_same + A_diff + A_diff crossed (t and u exchanged)", m.nstr(ratio(L(2), same, x, y, w) + ratio(L(2), diff, x, y, w) + ratio((2, -2, -2), (-1, 0, -1), x, y, w), 6))
    h, x0 = m.mpf(10) ** -12, m.mpf("0.3")
    for e in (2, 1, 0, -1):
        for name, r in (("same", same), ("diff", diff)):
            res = [h * ratio(L(e), r, x0, n + h, -x0 - n - h) for n in (0, 1)]
            # the sign of the gauge phase is fixed by the graviton: -(x - w)/2y at low energy; then the massless exchanges are taken away
            g = -m.sign(res[0] / (e - x0))
            rest = []
            for a, b in ((1, -.4), (1, -.7), (1, .3)):
                a, b = m.mpf(a) * m.mpf(10) ** -10, m.mpf(b) * m.mpf(10) ** -10
                c = -a - b
                pole = e / b - (a - c) / (2 * b)
                if name == "same" and e == 2:
                    pole += 2 / c - (a - b) / (2 * c)
                if name == "same" and e == 1:
                    pole += 1 / c
                if name == "diff" and e == -1:
                    pole -= 1 / a
                rest.append(m.nstr(-g * ratio(L(e), r, a, b, c) - pole, 5))
            print(f"ell {e:2d} {name}: residue in y at 0 and 1 (x = 0.3): {[m.nstr(-g * z, 7) for z in res]} | left at E -> 0 after the massless exchanges, three angles: {rest}")
    print("fixed angle, x = iE: log|A| for E = 5, 10, 20, 40 (falls linearly = exponentially soft)")
    for name, r in (("same", same), ("diff", diff)):
        v = [m.log(abs(ratio(L(1), r, E * m.exp(0.3j), -0.4 * E * m.exp(0.3j), -0.6 * E * m.exp(0.3j)))) for E in (5, 10, 20, 40)]
        print("  ", name, [m.nstr(z, 6) for z in v])
    print("Regge, y = -0.3, x = E e^{0.3i}: d log|A| / d log E, E = 50 -> 100", [m.nstr((m.log(abs(ratio(L(1), r, 100 * m.exp(0.3j), m.mpf("-0.3"), m.mpf("0.3") - 100 * m.exp(0.3j)))) - m.log(abs(ratio(L(1), r, 50 * m.exp(0.3j), m.mpf("-0.3"), m.mpf("0.3") - 50 * m.exp(0.3j))))) / m.log(2), 6) for r in (same, diff)], "(2y + 1 = 0.4 expected)")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
