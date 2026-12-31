# ruff: noqa: E501, E731, E741, N803, N806
r"""build-noexo: strings whose sectors of fractional charge have no massless state (report build-noexo.md)

identity [N]     : counts of left norms in the turned sector against the two exact identities (order three, order six)
tables NAME OUT  : input of build_noexo.cpp: for every label the norm of V, the class of 6V and the norms (<= 2) of the vectors of class g + V
"""
import collections
import itertools
import sys

import build_pure53
import numpy as np

build_pure53.install()
import sixth_lattices_engine as Q  # noqa: E402

E, C, U = Q.E, collections.Counter, 216


def count(L, V, m=1, cap=2.):
    """{h = p^2/2: number of p in I* + m V}, h <= 1"""
    out = C()
    for w, _ in L.star:
        poly = C({0: 1})
        for t, i, g in zip(L.types, V, w, strict=True):
            n = C(np.round(E.vectors(t, i, g, m)[1] * U).astype(int).tolist())
            new = C()
            for a, x in poly.items():
                for b, y in n.items():
                    if a + b <= cap * U:
                        new[a + b] += x * y
            poly = new
        out.update(poly)
    return {round(k / U / 2, 5): v for k, v in sorted(out.items())}


def eta(powers, most):
    """product of eta(tau/d)^r without the leading power, in steps of q^(1/6), up to q^most"""
    n = round(6 * most) + 1
    s = np.zeros(n, object)
    s[0] = 1
    for d, r in powers.items():
        for k in range(1, n):
            step = 6 * k // d
            if 6 * k % d or step >= n:
                continue
            for _ in range(abs(r)):
                if r > 0:
                    s[step:] = s[step:] - s[:-step]
                else:
                    for i in range(step, n):
                        s[i] += s[i - step]
    return s


def identity(most="12"):
    rng, L = np.random.default_rng(1), E.Left("E6E6E6A2A2")
    f = eta({1: -28, 2: 5, 3: 4, 6: 1}, 1)
    print("weights of the lighter left states, order six, h = 1, 5/6, ... 0:", list(f))
    lab = [E.comp(t)[4] for t in L.types]
    for order in (3, 6):
        keep = [[i for i, (a, _, _) in enumerate(x) if order == 6 or all(k % 2 == 0 for k in a)] for x in lab]
        n = 0
        while n < int(most):
            V = tuple(int(rng.choice(k)) for k in keep)
            q = sum(lab[i][k][1] @ lab[i][k][1] for i, k in enumerate(V))
            if order == 3:
                ok = tuple(E.klass(t, 3 * lab[i][V[i]][1]) for i, t in enumerate(L.types)) in L.words and abs(q * 1.5 - round(q * 1.5)) < 1e-6
            else:
                ok = tuple(lab[i][k][2] for i, k in enumerate(V)) in L.words and abs(q * 3 - round(q * 3)) < 1e-6
            if not ok:
                continue
            n += 1
            c = count(L, V)
            g = lambda h, c=c: c.get(round(h, 5), 0)
            if order == 3:
                print(3, V, c, "81 + 9 n(2/3) - 27 n(1/3) =", 81 + 9 * g(2 / 3) - 27 * g(1 / 3))
            else:
                print(6, V, c, "sum of weights =", sum(int(f[k]) * g(1 - k / 6) for k in range(7)), "| 2V:", {h: x for h, x in count(L, V, 2).items() if h < 1}, "| 3V:", {h: x for h, x in count(L, V, 3).items() if h < 1})


def tables(name, path):
    L = E.Left(name)
    ts = sorted(set(L.types))
    with open(path, "w") as f:
        print(len(ts), file=f)
        for t in ts:
            lab, ng = E.comp(t)[4], Q.NCLASS.get(t, 1 if t == "E8" else 3)
            print(len(lab), ng, file=f)
            for i, (_, v, c) in enumerate(lab):
                print(round(v @ v * U), c, file=f)
                for g in range(ng):
                    n = sorted(set(np.round(E.vectors(t, i, g, 1)[1] * U).astype(int).tolist()))
                    assert np.abs(E.vectors(t, i, g, 1)[1] * U - np.round(E.vectors(t, i, g, 1)[1] * U)).max(initial=0) < 1e-5
                    print(len(n), *n, file=f)
        print(len(L.types), *[ts.index(t) for t in L.types], file=f)
        print(len(L.star), file=f)
        for w, j in L.star:
            print(*w, j, file=f)


if __name__ == "__main__":
    assert itertools
    dict(identity=identity, tables=tables)[sys.argv[1]](*sys.argv[2:])
