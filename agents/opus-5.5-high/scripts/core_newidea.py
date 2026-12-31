"""core-newidea: how many ways three gravity waves of a closed string can join.

Side of cost 1 (content 24): N = E + K.  Side of cost 1/2 (content 12): N = E.
E = e1.e2 e3.k1 + cyclic (a pair of polarisations meets), K = e1.k2 e2.k3 e3.k1.
Exact integers, complexified kinematics (two null pairs plus still directions).
Tree level, flat space. It does not prove the general statement: see the report.
"""

from fractions import Fraction as F
from itertools import product


def dot(a, b):
    """Metric: x+ x- + y+ y- pairs, then unit directions."""
    still = sum(p * q for p, q in zip(a[4:], b[4:], strict=True))
    return a[0] * b[1] + a[1] * b[0] + a[2] * b[3] + a[3] * b[2] + still


def vec(d, **c):
    names = {"xp": 0, "xm": 1, "yp": 2, "ym": 3}
    v = [0] * d
    for k, x in c.items():
        v[names[k] if k in names else 4 + int(k[1:])] = x
    return tuple(v)


def sides(e, k):
    e1, e2, e3 = e
    k1, k2, k3 = k
    ee = dot(e1, e2) * dot(e3, k1) + dot(e2, e3) * dot(e1, k2) + dot(e3, e1) * dot(e2, k3)
    return ee, dot(e1, k2) * dot(e2, k3) * dot(e3, k1)


def waves(basis):
    """Traceless symmetric tensors as lists of (coeff, i, j) on a transverse basis."""
    n = len(basis)
    g = [[dot(a, b) for b in basis] for a in basis]
    out = []
    # basis = (null, null', still...): only g[0][1] and the still diagonal are non-zero
    out += [[(1, 0, 0)], [(1, 1, 1)]]
    for i in range(2, n):
        out += [[(1, 0, i), (1, i, 0)], [(1, 1, i), (1, i, 1)]]
        out += [[(1, i, j), (1, j, i)] for j in range(i + 1, n)]
        out.append([(2 * g[0][1], i, i), (-g[i][i], 0, 1), (-g[i][i], 1, 0)])
    for w in out:  # trace = sum of T^{ab} g_ab
        assert sum(c * g[i][j] for c, i, j in w) == 0
    return out


def rank(rows):
    rows, r = [list(map(F, x)) for x in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c] / rows[r][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def structures(d):
    """Vectors of the three terms R, R^2, R^3 over all triples of gravity waves."""
    k1, k2 = vec(d, xp=1), vec(d, yp=1)
    k = (k1, k2, tuple(-a - b for a, b in zip(k1, k2, strict=True)))
    still = [vec(d, **{f"e{i}": 1}) for i in range(d - 4)]
    b = [[vec(d, ym=1), vec(d, yp=1), *still], [vec(d, xm=1), vec(d, xp=1), *still],
         [vec(d, xm=1, ym=-1), vec(d, xp=1, yp=-1), *still]]
    for q, basis in zip(k, b, strict=True):
        assert dot(q, q) == 0 and all(dot(q, v) == 0 for v in basis)
    n = d - 2
    tab = {t: sides([b[a][t[a]] for a in range(3)], k) for t in product(range(n), repeat=3)}
    w = [waves(x) for x in b]
    r1, r2, r3 = [], [], []
    for t in product(*w):
        s = [0, 0, 0]
        for (c1, i1, j1), (c2, i2, j2), (c3, i3, j3) in product(*t):
            c, (el, kl), (er, kr) = c1 * c2 * c3, tab[i1, i2, i3], tab[j1, j2, j3]
            s = [s[0] + c * el * er, s[1] + c * (el * kr + kl * er), s[2] + c * kl * kr]
        if any(s):
            r1.append(s[0])
            r2.append(s[1])
            r3.append(s[2])
    return r1, r2, r3


def delay(n):
    """Spread of e_ik e_jk d_i d_j b^(2-n) (or log b) at b = (1,0,...): is it zero for all e?"""
    hess = [F(n - 1) if i == 0 else F(-1) for i in range(n)]  # up to a common factor; traceless
    assert sum(hess) == 0
    pats = [{(i, i): 1, (j, j): -1} for i in range(n) for j in range(i + 1, n)]
    pats += [{(i, j): 1, (j, i): 1} for i in range(n) for j in range(i + 1, n)]
    return {sum(v * v * hess[i] for (i, _), v in p.items()) for p in pats}


def main():
    print("D | ways with sides 24+24, 24+12, 12+12 | second term (R^2) present?")
    for d in range(4, 8):
        r1, r2, r3 = structures(d)
        n3 = rank([r1, r2, r3])
        n2 = rank([r1, r2])
        print(d, "|", n3, n2, rank([r1]), "|", any(r2))
        assert any(r2) == (d > 4) and any(r3) and any(r1)
        assert (n3, n2) == ((2, 1) if d == 4 else (3, 2))
    # explicit triple of waves for every D >= 5: h1 = {a,e}, h2 = {b,e}, h3 = c c
    d = 5
    k1, k2 = vec(d, xp=1), vec(d, yp=1)
    k = (k1, k2, tuple(-x - y for x, y in zip(k1, k2, strict=True)))
    a, b, c, e = vec(d, ym=1), vec(d, xm=1), vec(d, xm=1, ym=-1), vec(d, e0=1)
    print("explicit triple, D >= 5: K(a,b,c) =", sides((a, b, c), k)[1])
    print("  E(e,e,c) =", sides((e, e, c), k)[0], " E(a,b,c) =", sides((a, b, c), k)[0])
    print("transverse directions n | values of e_ik e_jk d_i d_j h over patterns of the wave")
    for n in range(2, 10):
        v = sorted(delay(n))
        print(n, f"(D = {n + 2})", [str(x) for x in v])
        assert (v == [0]) == (n == 2)


if __name__ == "__main__":
    main()
