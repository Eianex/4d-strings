"""Cover R5029's E6 transposition 6A elements and every primitive marked plane.

Use the Opus-b R5031 checkout (3080cb02) on PYTHONPATH. A cover by
orbits of explicit Weyl subgroups, not a full inequivalence proof.
"""

from collections import Counter
from itertools import combinations
from math import gcd

import numpy as np
import sympy as sp
from strings4d.niemeier_completion import GluedModelNiemeier
from strings4d.niemeier_glue import niemeier

from strings4d import front_b37 as a
from strings4d import front_b39 as b
from strings4d import front_b43 as c
from strings4d.leech import short_vectors_exact

N = "E6^4"
S = niemeier(N)[1]
gs = S[:6, :6]
roots = np.array([v for v in short_vectors_exact(gs.tolist(), 2) if any(v)], dtype=np.int64)
assert len(roots) == 72


def geom(w):
    f, g, B = a.fixed_lattice(N, w)
    G = sp.Matrix(g.tolist())
    det = int(G.det())
    T = sp.Matrix(f.tolist()) * B
    sv = short_vectors_exact(g.tolist(), 4)
    vs = np.array([v for v in sv if (sp.Matrix([v]) * G * sp.Matrix(v))[0] == 4], dtype=np.int64)
    J = np.array(g.tolist(), dtype=np.int64)
    vm = vs @ J
    ip = vm @ vs.T
    assert len(vs) > 0
    found = []
    seen = set()
    rfix = sum((sp.Matrix([v]) * G * sp.Matrix(v))[0] == 2 for v in sv)
    for i, j in zip(*np.where(np.triu(ip == -2, 1)), strict=True):
        u, v = vs[i], vs[j]
        key = frozenset(tuple(x) for y in (u, v, u + v) for x in (y, -y))
        if key in seen:
            continue
        seen.add(key)
        pairs = list(combinations(range(8), 2))
        if gcd(*(int(u[k] * v[l] - u[l] * v[k]) for k, l in pairs)) != 1:
            continue
        nu, nv = vm[i], vm[j]
        d = gcd(*(int(nu[k] * nv[l] - nu[l] * nv[k]) for k, l in pairs))
        if 12 * det != 1728 * d * d:
            continue
        K = sp.Matrix([u.tolist(), v.tolist()]) * T
        if not a.h1_holds(N, K.row(0), K.row(1), w):
            continue
        mom = K * S
        nh = []
        for k in range(4):
            z = mom[:, 6 * k : 6 * k + 6]
            n = sum(not any(z * sp.Matrix(r.tolist())) for r in roots)
            nh.append(n)
        found.append((tuple(nh), K))
    print(det, rfix, len(vs), len(seen), len(found), Counter(n for n, K in found), flush=True)
    return det, rfix, found


def generators(w):
    W = np.array(b.weyl_group("E", 6), dtype=np.int32)
    eye = np.eye(6, dtype=np.int32)
    a = np.array(w.tolist(), dtype=np.int32)
    bins = a.reshape(4, 6, 4, 6).transpose(0, 2, 1, 3)
    for i, j in [(0, 0), (1, 1), (2, 3)]:
        m = bins[i, j]
        ni = bins[j, i]
        z = m if i == j else m @ ni
        Mi = np.round(np.linalg.inv(m)).astype(np.int32)
        assert np.array_equal(m @ Mi, eye)
        central = W[(W @ z == z @ W).all(axis=(1, 2))]
        small = []
        sub = {eye.tobytes(): eye}
        for item in central:
            if item.tobytes() in sub:
                continue
            small.append(item)
            queue = list(sub.values())
            for p in queue:
                for s in small:
                    q = p @ s
                    if q.tobytes() not in sub:
                        sub[q.tobytes()] = q
                        queue.append(q)
        assert len(sub) == len(central)
        print(i, len(central), len(small), flush=True)
        for u in small:
            G = np.eye(24, dtype=np.int32)
            G[6 * i : 6 * i + 6, 6 * i : 6 * i + 6] = u
            if i != j:
                G[6 * j : 6 * j + 6, 6 * j : 6 * j + 6] = Mi @ u @ m
            assert np.array_equal(a @ G, G @ a)
            yield G


def key(K):
    u, v = K
    return frozenset(tuple(x) for r in (u, v, u + v) for x in (r, -r))


def main():
    aut = b.code_automorphisms(N)

    def mat(s, d):
        m = np.zeros((24, 24), dtype=np.int64)
        for i, j in enumerate(s):
            m[6 * i : 6 * i + 6, 6 * j : 6 * j + 6] = b.perm_matrix(d[i])
        return m

    one = [(s, d) for s, d in aut if sum(i != j for i, j in enumerate(s)) == 2]
    sig, diag = one[0]
    m = mat(sig, diag)
    B = [mat(s, d) for s, d in aut]
    assert {(p @ m @ p.T).tobytes() for p in B} == {mat(s, d).tobytes() for s, d in one}
    jobs = b.six_a_elements(N, sig, diag)
    print(sig, len(jobs), flush=True)
    rows = []
    for w, cycles in jobs:
        print(cycles, flush=True)
        det, _, found = geom(w)
        gs = list(generators(w))
        D = {}
        for n, K in found:
            raw = 3 * K
            R = np.array(raw.tolist(), dtype=np.int32)
            assert raw.tolist() == R.tolist()
            D[key(R)] = (n, K, R)
        assert len(D) == len(found)
        left = set(D)
        rec = []
        while left:
            k = min(left, key=lambda z: sorted(z))
            n, K, R = D[k]
            orbit = {k}
            q = [R]
            for s in q:
                for g in gs:
                    z = s @ g
                    t = key(z)
                    if t not in orbit:
                        orbit.add(t)
                        q.append(z)
            assert orbit <= left and {D[x][0] for x in orbit} == {n}
            left -= orbit
            model = GluedModelNiemeier("E6^4", K.row(0), K.row(1), w)
            glue = c.model_glue(model)
            typ, words = glue["type"], glue["words"]
            d1 = tuple(sorted(c.d1_with_plane(words, k) for k in range(4)))
            h1 = tuple(a.h1_holds(N, z.row(0), z.row(1), w) for z in c.planes(model))
            assert all(h1)
            if typ == "repetition":
                # Separate the primary support before interpreting the four textures.
                binary = {c.support(c.two_part(q)) for q in words}
                ternary = {tuple((4 * x) % 1 for x in q) for q in words}
                assert binary == {(0, 0, 0, 0), (1, 1, 1, 1)}
                assert Counter(sum(c.support(t)) for t in ternary) == {0: 1, 3: 2}
                assert d1 == (3, 3, 3, 9)
            row = (det, len(orbit), n, typ, d1, sum(h1))
            rec.append(row)
            print(row, flush=True)
        rows.extend(rec)
    assert len(rows) == 7 and sum(r[1] for r in rows) == 600
    assert Counter({r[3]: sum(t[1] for t in rows if t[3] == r[3]) for r in rows}) == {
        "one-line": 222,
        "mixed": 162,
        "repetition": 216,
    }


if __name__ == "__main__":
    main()
