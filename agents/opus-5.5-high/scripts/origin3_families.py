# ruff: noqa: E501
r"""How many families can a Z3 orbifold have?  Nothing about three is put in (task origin-3).

Index of a D = 4 vacuum on SO(10) at level 1: Phi = N E4 eta^9 (theta_16 - theta_16bar), N the net number of 16.  Any integer N gives integers at every level: tower().
z3_bound(): in any Z3 orbifold (right turn 1/3, 1/3, -2/3, any left action) Phi = 3 F + T, F on Gamma0(3) with integer coefficients and T its image at the other cusp, integer too.
    F, G (T = the integer powers of G) span a lattice of rank 3; the value of N on it decides whether modular invariance forces multiples of 3.
z3_e8(): all Z3 orbifolds of E8 x E8 with shift V and lines a1, a2, a3 (order 3) that keep an SO(10) of one E8.  Modulo 3 the data are vectors of A3/3A3 + E8'/3E8' (E8 > SO(10) x SU(4)).
    Exact count: N = 3 (untwisted 4s of SU(4)) + (fixed points with a 16 - with a 16bar).
genus(V, lines, z): Phi through q^3 of one such model by lattice sums, not using the count: the check.      Run: python FILE
"""

import itertools
from collections import Counter
from math import comb

import numpy as np
import origin2_weights as ow

T = 12


def mul(a, b):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(len(a))]


def power(a, k):
    out = [1] + [0] * (len(a) - 1)
    for _ in range(k):
        out = mul(out, a)
    return out


def inv(a):
    out = [1]
    for n in range(1, len(a)):
        out.append(-sum(a[i] * out[n - i] for i in range(1, n + 1)))
    return out


def euler(m=1, top=T):
    """prod (1 - q^(m n))"""
    a = [1] + [0] * (top - 1)
    for n in range(m, top, m):
        a = [a[i] - (a[i - n] if i >= n else 0) for i in range(top)]
    return a


def eisenstein4(top=T):
    return [1] + [240 * sum(d**3 for d in range(1, n + 1) if n % d == 0) for n in range(1, top)]


def tower():
    """Net 16s by level for N = 1: E4 eta^9 / q^(3/8); all integers, first one 1, so every integer N is allowed by the index."""
    return mul(eisenstein4(), power(euler(), 9))


def z3_bound():
    """Integer solutions: F = 27 a C B^2 (al B^2 + 27 be B C + 729 ga C^2), G = a B C^2 (729 al C^2 + 27 be B C + ga B^2), B = eta(t)^9/eta(3t)^3, C = eta(3t)^9/eta(t)^3, a = theta(A2).
    With F, G integer: 27 al = A, 27 be = b, ga = g integers.  N = 3 A + (coefficient q^3 of G)."""
    e1, e3 = euler(1), euler(3)
    B, C = mul(power(e1, 9), power(inv(e3), 3)), [0, *mul(power(e3, 9), power(inv(e1), 3))][:T]
    a = [1] + [6 * sum((d % 3 == 1) - (d % 3 == 2) for d in range(1, n + 1) if n % d == 0) for n in range(1, T)]
    assert [x + 27 * y for x, y in zip(B, C, strict=True)] == power(a, 3)
    com = mul(a, mul(C, power(B, 2)))
    B2, BC, C2 = power(B, 2), mul(B, C), power(C, 2)
    f = [mul(com, x) for x in (B2, [27 * y for y in BC], [27 * 729 * y for y in C2])]                 # per unit of A, b, g
    com = mul(a, mul(B, C2))
    g = [mul(com, x) for x in ([27 * y for y in C2], BC, B2)]
    delta = [0, *power(e1, 24)][:T]
    h = mul(eisenstein4(), delta)
    n = []
    for x, y in zip(f, g, strict=True):
        tot = [3 * x[k] + (y[3 * k] if 3 * k < T else 0) for k in range(T // 3)]
        assert tot == [tot[1] * k for k in h[: T // 3]]                     # always N E4 Delta
        n.append(tot[1])
    return {"N for A, b, g = 1": n, "gcd": int(np.gcd.reduce(n)), "g[q^3]": [y[3] for y in g]}


# ---- all Z3 orbifolds of E8 x E8 with a level-1 SO(10) ----------------------------------------------------
LAM = np.array([[3, -1, -1, -1], [-1, 3, -1, -1], [-1, -1, 3, -1], [-1, -1, -1, 3]])     # 4 lambda_j, the four weights of the 4; = lambda_j mod 3


def coords():
    """A3/3A3: vectors x of A3 (sum zero, integers) mod 3; products as integers are defined mod 3."""
    r = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]])
    return np.array([np.array(c) @ r for c in itertools.product((0, 1, 2), repeat=3)])


def key(x):
    """Class of x in A3/3A3 through its products with the four weights (they separate the classes)."""
    return tuple(int(k) for k in np.rint(LAM @ x / 4).astype(int) % 3)


def z3_e8():
    pts = coords()
    keys = [key(x) for x in pts]
    assert len(set(keys)) == 27
    plus = {key(-e) for e in LAM}      # x_f = -e_j: a 16 at the fixed point; +e_j: a 16bar
    minus = {key(e) for e in LAM}
    half = (pts @ pts.T) % 3
    norm = ((pts**2).sum(1) // 2) % 3
    k3 = np.array(keys)
    subs = kernels()
    found = Counter()
    example = {}
    ok = {}
    # V up to the permutations of the four weights and the sign (which exchanges 16 and 16bar)
    reps = {}
    for v in range(27):
        reps.setdefault(min(tuple(sorted(s * x % 3 for x in keys[v])) for s in (1, 2)), v)
    for v in reps.values():
        for al in itertools.combinations_with_replacement(range(27), 3):
            idx = (v, *al)
            gram = half[np.ix_(idx, idx)]
            q = norm[list(idx)]
            # quadratic form on the formal vectors t in F3^4: t.gram.t/2 -> cross terms + norms
            un = [int(k) for j, k in enumerate(k3[v]) if all(k3[i][j] == 0 for i in al)]
            a = un.count(1) - un.count(2)
            sig = (gram.tobytes(), q.tobytes())
            if sig not in ok:
                ok[sig] = [z for z in subs if all(not (gram @ t % 3).any() and (sum(q[i] * t[i] ** 2 for i in range(4)) + sum(gram[i, j] * t[i] * t[j] for i in range(4) for j in range(i))) % 3 == 0 for t in z[0])]
            for basis, zero in ok[sig]:
                b = 0
                for f in zero:
                    x = tuple(((k3[v] + f[0] * k3[al[0]] + f[1] * k3[al[1]] + f[2] * k3[al[2]]) % 3).tolist())
                    b += (x in plus) - (x in minus)
                n = 3 * a + b
                found[abs(n)] += 1
                example.setdefault(abs(n), (a, b, pts[v].tolist(), [pts[i].tolist() for i in al], [list(map(int, t)) for t in basis]))
    return found, example


def kernels():
    """Subspaces K of F3^4 (relations of the hidden parts of V, a1, a2, a3) with the affine points (1, f) they contain."""
    vecs = [np.array(t) for t in itertools.product((0, 1, 2), repeat=4)]
    def add(s, t):
        return frozenset(tuple((x + c * y) % 3 for x, y in zip(u, t, strict=True)) for u in s for c in range(3))
    vecs = [tuple(map(int, t)) for t in vecs]
    out, layer = {}, {frozenset([(0, 0, 0, 0)]): []}
    while layer:
        out.update({s: ([np.array(t) for t in b], [u[1:] for u in s if u[0] == 1]) for s, b in layer.items()})
        layer = {add(s, t): [*b, t] for s, b in layer.items() for t in vecs if t not in s}
    return list(out.values())


# ---- one model in full, by lattice sums --------------------------------------------------------------------
SPIN = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / 2


def explicit(n_wanted, seed=0):
    """3V, 3a1, 3a2, 3a3 as vectors of E8 + E8' (rows, 16 coordinates; SO(10) in the first five) realising the stored example with |N| = n_wanted."""
    _, _, v, al, rel = z3_e8()[1][n_wanted]
    rel = [np.array(t) for t in rel]
    x = np.array([v, *al])
    vis = np.c_[np.zeros((4, 5)), x @ SPIN]
    e8 = ow.e8_vectors(8) / 2
    rng = np.random.default_rng(seed)
    e8 = e8[rng.permutation(len(e8))]
    # hidden parts: free vectors for a complement of the relations
    span = {(0, 0, 0, 0)}
    def add(s, t):
        return {tuple((a + c * b) % 3 for a, b in zip(u, t, strict=True)) for u in s for c in range(3)}
    for t in rel:
        span = add(span, t)
    free = []
    for t in np.eye(4, dtype=int):
        if tuple(int(k) for k in t) not in span:
            free.append(t)
            span = add(span, tuple(int(k) for k in t))
    chosen = []
    for t in free:
        want = [-(vis[np.argmax(u)] @ vis[np.argmax(t)]) for u in free[: len(chosen)]]
        n = vis[np.argmax(t)] @ vis[np.argmax(t)]
        good = (np.rint((e8**2).sum(1) + n) % 6 == 0) & ((e8**2).sum(1) > 0)
        for w, c in zip(want, chosen, strict=True):
            good &= np.rint(e8 @ c - w) % 3 == 0
        for c in e8[good]:      # independent mod 3 of the ones already chosen: no combination lies in 3 E8
            if all(not in3(sum(k * y for k, y in zip(ks, [*chosen, c], strict=True))) for ks in itertools.product((0, 1, 2), repeat=len(chosen) + 1) if any(ks)):
                chosen.append(c)
                break
        else:
            raise ValueError("no hidden vector")
    hid = np.zeros((4, 8))
    for t, c in zip(free, chosen, strict=True):
        hid[np.argmax(t)] = c
    for i in range(4):          # the others through the relations
        if not any(t[i] for t in free):
            for cs in itertools.product((0, 1, 2), repeat=len(rel)):
                r = sum((c * t for c, t in zip(cs, rel, strict=True)), np.zeros(4, int)) % 3
                if r[i] == 1 and all(r[j] == 0 or any(t[j] for t in free) for j in range(4) if j != i):
                    hid[i] = -sum(int(r[j]) * hid[j] for j in range(4) if j != i)
                    break
    w = np.c_[vis, hid]
    g = w @ w.T
    assert np.all(np.rint(g) % 3 == 0) and np.all(np.rint(np.diag(g)) % 6 == 0)
    return w


def in3(y):
    """Is y in 3 E8?"""
    y = np.rint(2 * y / 3 * 1e6) / 1e6
    return bool(np.allclose(y, np.rint(y)) and len({int(k) % 2 for k in np.rint(y)}) == 1 and int(np.rint(y).sum()) % 4 == 0)


def genus(w, z):
    """[degree][order of q] of Phi, both signs of the twisted part, for 3 (V, a1, a2, a3) = rows of w and a direction z of the 16 charges."""
    top, deg = ow.TOP, ow.DEG
    e8 = ow.e8_vectors(2 * (top - 1)) / 2

    def mom(p, y):
        x = p @ y
        return np.array([(x**j).sum() for j in range(deg)])

    def table(p, y, cls, n):
        out = {}
        for k in set(zip(n.tolist(), map(tuple, cls.tolist()), strict=True)):
            sel = (n == k[0]) & (cls == np.array(k[1])).all(1)
            out[k] = mom(p[sel], y)
        return out

    def both(u, v):
        return np.array([sum(comb(j, i) * u[i] * v[j - i] for i in range(j + 1)) for j in range(deg)])

    e1, e3 = euler(1, 40), euler(3, 40)
    # untwisted: p.a integer, sign from p.V, left oscillators B
    B = mul(power(e1, 9), power(inv(e3), 3))[:top]
    tabs = [table(e8, z[i : i + 8], np.rint(e8 @ w[:, i : i + 8].T).astype(int) % 3, np.rint((e8**2).sum(1)).astype(int) // 2) for i in (0, 8)]
    un = np.zeros((deg, top))
    for (n1, c1), u in tabs[0].items():
        for (n2, c2), v in tabs[1].items():
            c = [(a + b) % 3 for a, b in zip(c1, c2, strict=True)]
            if n1 + n2 < top and c[0] and not any(c[1:]):
                un[:, n1 + n2] += 3 * (1 if c[0] == 1 else -1) * both(u, v)
    un = np.array([mul(list(r), B) for r in un])
    # twisted: 27 fixed points, p in E8 + E8 + V_f, energies in thirds; oscillators prod (1 - q^n)^9 / (1 - q^(n/3))^3
    C = mul(power(e3, 9), power(inv(e1), 3))
    big = ow.e8_vectors(14) / 2
    cache = {}

    def coset(s, i):
        k = (i, tuple(int(a) for a in np.rint(2 * s)))
        if k not in cache:
            p = big + s / 3
            n = np.rint(9 * (p**2).sum(1)).astype(int)
            sel = n <= 18 * (top - 1)
            p, n = p[sel], n[sel]
            cache[k] = {m: mom(p[n == m], z[i : i + 8]) for m in set(n.tolist())}
        return cache[k]

    tw = np.zeros((deg, top))
    for f in itertools.product((0, 1, 2), repeat=3):
        s = w[0] + np.array(f) @ w[1:]
        s = np.concatenate([reduce3(s[:8]), reduce3(s[8:])])
        for n1, u in coset(s[:8], 0).items():
            for n2, v in coset(s[8:], 8).items():
                m = n1 + n2
                e = m / 6 + 1            # 3 (p^2/2 + 1/3)
                if e <= 3 * (top - 1) + 1e-9:
                    assert abs(e - round(e)) < 1e-9, "level matching"
                    e = round(e)
                    uv = both(u, v)
                    for k in range(top):
                        if 3 * k >= e:
                            tw[:, k] += C[3 * k - e] * uv
    tw *= np.array([0.0, 2.0] * (deg // 2))[:, None]        # theta and theta^2: charge conjugates with opposite sign
    return un, tw


def reduce3(s):
    """Short representative of s modulo 3 E8 (keeps the coset sums inside the stored vectors)."""
    e8 = ow.e8_vectors(4) / 2
    while True:
        d = ((s - 3 * e8) ** 2).sum(1)
        if d.min() > (s**2).sum() - 1e-9:
            return s
        s = s - 3 * e8[d.argmin()]


def check(n, seed=1):
    """Full index of the example: (residual of the modular test through degree 7 and q^3, N read from degree 5 in SO(10) directions, gauge roots, 16s in the massless list)."""
    w = explicit(n)
    z = np.random.default_rng(seed).normal(size=16) / 2
    un, tw = genus(w, z)
    res = {s: ow.residual(4, un + s * tw, (z**2).sum())[0] for s in (1, -1)}
    s = min(res, key=res.get)
    y = np.zeros(16)
    y[:5] = [0.7, 0.3, 0.9, 0.5, 0.4]
    u2, t2 = genus(w, y)
    phi = u2 + s * t2
    # sum over a 16 of (p.y)^5 = 5! y1...y5 (odd in every y, degree 5)
    r = e8_roots()
    keep = (np.rint(r @ w.T).astype(int) % 3 == 0).all(1)
    return {"residual": res[s], "other sign": res[-s], "N": (phi[5] / 120 / np.prod(y[:5])).round(8).tolist(), "gauge roots": int(keep.sum())}


def e8_roots():
    r = ow.e8_vectors(2) / 2
    r = r[(r**2).sum(1) > 1]
    return np.r_[np.c_[r, 0 * r], np.c_[0 * r, r]]


if __name__ == "__main__":
    print("net 16s by level for N = 1:", tower()[:8])
    print("Z3, modular bound:", z3_bound())
    f, ex = z3_e8()
    print("Z3 on E8 x E8, |N| of 16s found (number of data, not of models):", sorted(f.items()))
    for n in sorted(ex):
        print("  N =", n, "a, b, 3V in A3, lines in A3, relations of the hidden parts:", ex[n])
    for n in (1, 3, 4, 6, 10, 36):
        print("full index of the example N =", n, check(n))
