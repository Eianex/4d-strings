# ruff: noqa: E501, E741
r"""D = 8, right turn by 1/p (p = 5, 7, 11, 13, 17, 19) with (-1)^F in the group: complete lists  (task origin-25).

Lam_p = part of II_(18,2) turned by g.  Special point: rank p - 1, determinant p, signature (p - 3, 2), fixed right plane (report, section 5); C = its complement, even, positive, rank 21 - p, determinant p.
All the C of the genus: neighbours at 2 from one of them.  g = e(v.w) on C (order N = 2 p), turns by j/p (j = 2 .. (p-1)/2) on the other planes of Lam_p.
Sectors: odd k (every state on the right levels is physical), then even k (two phases), then h = g^p at the fixed plane: momenta (q, x), q in C* + p v, x in Z[z], q^2 + x.x = 1, 0 < x_R^2 < 1.
Run: python FILE p
"""
import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from origin20_energy import lll
from origin20_room import enum
from origin25_frames import Left
from origin25_scan import number, scan
from origin25_shifts import GEN, Coset, Family, right_levels
from origin25_square import h_units, sector


def cartan_a(n):
    return 2 * np.eye(n, dtype=int) - np.eye(n, k=1, dtype=int) - np.eye(n, k=-1, dtype=int)


def join(*a):
    n = sum(len(x) for x in a)
    g, k = np.zeros((n, n), int), 0
    for x in a:
        g[k:k + len(x), k:k + len(x)] = x
        k += len(x)
    return g


def e(n):
    g = cartan_a(n)
    g[n - 1, n - 2] = g[n - 2, n - 1] = 0
    g[n - 1, 2] = g[2, n - 1] = -1
    return g


def glued(p):
    """E7 + <2 p> + half vector: rank 8, determinant p, p = 5 mod 8."""
    g = join(e(7), [[2 * p]]).astype(float)
    for y in itertools.product((0, 1), repeat=7):
        x = np.r_[np.array(y), 1] / 2
        z = g @ x
        if np.abs(z - np.round(z)).max() < 1e-9 and abs(x @ g @ x % 2 - 1) > .9:
            T = np.eye(8)
            T[7] = x
            return np.round(T @ g @ T.T).astype(int)
    raise ValueError


def small(n, p):
    """An even positive form of rank 4 and determinant p, by trial."""
    for d in itertools.combinations_with_replacement((2, 4, 6), n):
        for o in itertools.product((-1, 0, 1), repeat=n * (n - 1) // 2):
            g = np.diag(d)
            g[np.triu_indices(n, 1)] = o
            g = g + np.triu(g, 1).T
            if round(np.linalg.det(g)) == p and np.linalg.eigvalsh(g)[0] > 0:
                return g
    raise ValueError


START = {5: lambda: join(e(8), glued(5)), 7: lambda: join(e(8), cartan_a(6)), 11: lambda: cartan_a(10), 13: lambda: glued(13), 17: lambda: small(4, 17), 19: lambda: np.array([[2, 1], [1, 10]])}


def lattice(G):
    return Left(np.linalg.cholesky(np.asarray(G, float)), None, "")


def genus(G, tries=400, seed=0):
    """{(roots, number of vectors of norm <= 6): Left} reached by neighbours at 2."""
    rng = np.random.default_rng(seed)

    def key(L):
        return L.label(), len(enum(L.G, 4.1)), len(enum(L.G, 6.1)) if L.rank < 12 else 0
    L = lattice(G)
    out = {key(L): L}
    todo = [L]
    while todo:
        L = todo.pop()
        g = np.round(L.G).astype(int)
        for _ in range(tries):
            v = rng.integers(0, 2, len(g))
            if not v.any():
                continue
            n = v @ g @ v
            if n % 8:                                                  # v + 2 u with v.u odd changes v^2 by 4 mod 8
                if n % 4:
                    continue
                k = np.flatnonzero((g @ v + np.diag(g) // 2 * 0) % 2)
                k = [i for i in k if (v @ g @ v + 4 * (g[i] @ v) + 4 * g[i, i]) % 8 == 0]
                if not k:
                    continue
                v = v + 2 * np.eye(len(g), dtype=int)[k[0]]
            c = g @ v % 2
            if not c.any():
                continue
            i = np.flatnonzero(c)[0]
            T = np.eye(len(g))
            for j in np.flatnonzero(c):
                T[j, i] += 1 if j != i else 0
            T[i, i] = 2                                                # basis of {x : x.v even}
            B = np.r_[T, [v / 2]]
            M = hnf(B)
            h = M @ g @ M.T
            R = lll(h)
            h = np.round(R @ h @ R.T).astype(int)
            assert (np.diag(h) % 2 == 0).all() and round(np.linalg.det(h)) == round(np.linalg.det(g))
            N = lattice(h)
            q = key(N)
            if q not in out:
                out[q] = N
                todo.append(N)
    return out


def hnf(B):
    """Basis of the lattice spanned by the rows of 2 B (whole numbers), over 2."""
    A, n, out = np.round(2 * B).astype(object), B.shape[1], []
    A = [list(map(int, r)) for r in A]
    for c in range(n):
        while True:
            nz = [r for r in A if r[c]]
            if len(nz) <= 1:
                break
            m = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not m:
                    f = r[c] // m[c]
                    for i in range(n):
                        r[i] -= f * m[i]
        out.append(nz[0])
        A = [r for r in A if r is not nz[0]]
    return np.array(out, float) / 2


def unit(p):
    """Unit of the real subfield, negative only at the first place: values at the places j = 1 .. (p-1)/2."""
    m = (p - 1) // 2
    j = np.arange(1, m + 1)
    c = [np.sin(np.pi * a * j / p) / np.sin(np.pi * j / p) * (1 if a % 2 else (-1.)**(j + 1)) for a in range(2, m + 1)]   # real cyclotomic units
    for s in itertools.product((0, 1), repeat=len(c)):
        u = np.prod([x**k for x, k in zip(c, s, strict=True)], axis=0) if any(s) else np.ones(m)
        for sg in (1, -1):
            w = sg * u
            if (w < 0).sum() == 1:
                k = int(np.flatnonzero(w < 0)[0]) + 1                 # move the place k to 1
                q = [(k * i) % p for i in j]
                return np.array([w[min(x, p - x) - 1] for x in q])
    raise ValueError


def light(p):
    """[(class, x_L^2, x_R^2)] of the x in Z[z] with 0 < x_R^2 < 1 and x_L^2 < 2, and a check of the lattice."""
    u, m = unit(p), (p - 1) // 2
    P = np.exp(2j * np.pi / p * np.outer(np.arange(p - 1), np.arange(1, m + 1)))
    f = 2 / p * np.abs(u)
    G = (P * f @ P.conj().T).real
    S = (P * (f * np.sign(u)) @ P.conj().T).real
    D = np.eye(p - 1) - np.eye(p - 1, k=1)                             # z^i (1 - z)
    D[-1] = np.r_[np.ones(p - 2), 2.]
    K = D @ S @ D.T
    assert np.abs(K - np.round(K)).max() < 1e-6 and (np.round(np.diag(K)) % 2 == 0).all() and round(np.linalg.det(K)) == p and (np.linalg.eigvalsh(K) < 0).sum() == 2
    a = enum_any(G, 3.)
    r = f[0] * np.abs(a @ P[:, 0])**2
    l = np.einsum("ij,jk,ik->i", a, S, a) + r
    k = (r < 1 - 1e-9) & (l < 2)
    return sorted({(int(s) % p, round(x, 8), round(y, 8)) for s, x, y in zip(a[k].sum(1), l[k], r[k], strict=True)}, key=lambda t: t[2])


def enum_any(G, bound):
    T = lll(G)
    a = enum(T @ G @ T.T, bound) @ T
    return np.r_[a, -a]


def glue(L, p, xs):
    """{class: vector of C* with norm -(x.x) mod 2}."""
    out = {0: np.zeros(L.C.shape[1])}
    for s, l, r in xs:
        if s in out:
            continue
        for d, k in itertools.product(L.dual, range(1, p)):
            y = (k * k * (d @ d) + l - r) % 2
            if min(y, 2 - y) < 1e-5:
                out[s] = k * d
                break
        else:
            raise ValueError
    return out


def main():
    p = int(sys.argv[1])
    xs = light(p)
    print("p", p, "light x of Z[z] (class, x_L^2, x_R^2):", xs[:4], len(xs), flush=True)
    S = genus(START[p](), 400 if p > 7 else 60)
    print("genus:", [(L.label(), L.det, len(L.autos())) for L in S.values()], flush=True)
    odd = [k for k in range(1, p, 2)]
    lev = {k: right_levels(k, p) for k in range(1, p)}
    extra = tuple(Fr(j * s, p) % 1 for j in range(2, (p + 1) // 2) for s in (1, -1))
    rest = []
    for L in S.values():
        F = Family(L, np.eye(L.rank, dtype=int), p, extra)
        assert abs(F.sector(1)[4] - 1) < 1e-6
        GEN[p] = (1, 3)
        tot, _, _, good = scan(F)
        st = Counter({"sectors 1 and 3": tot - len(good)})
        g, C = glue(L, p, xs), Coset(L.C)
        for v in good:
            x = p * L.dual @ v
            if np.abs(x - np.round(x)).max() < 1e-6:
                st["h = (-1)^F"] += 1
                continue
            bad = next((k for k in odd[2:] if number(F, k, v, lev[k])), None)
            if bad:
                st["odd sectors"] += 1
                continue
            r = None
            for s, l, y in xs:
                q = C(g[s] + p * v, 1 - l + y) if 1 - l + y > -1e-6 else []
                if len(q) and np.abs((q * q).sum(1) - (1 - l + y)).min() < 1e-6:
                    r = y
                    break
            if r is not None:
                st["h with x_R^2 < 1"] += 1
                continue
            if any(sector(F, k, v)[0] == "forced" for k in range(2, p, 2)):
                st["even sectors"] += 1
                continue
            st["LEFT"] += 1
            rest.append((L.label(), L.C, v, [sector(F, k, v)[0] for k in range(2, p, 2)], h_units(F, v)))
        print(p, "|", L.label(), "shifts", tot, dict(st), flush=True)
    print("left:", len(rest), Counter((x[0], tuple(x[3]), x[4]) for x in rest))
    pickle.dump(rest, open(f"/tmp/origin-25/prime{p}.pkl", "wb"))


if __name__ == "__main__":
    main()
