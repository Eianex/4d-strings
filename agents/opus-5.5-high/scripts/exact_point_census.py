# ruff: noqa: E501
"""Does the symmetry of (I, h) decide the anomalous U(1)? Complete census of 2157 Z6-II models (task exact-point).

For a Z6-II model without half period the net spectrum depends only on the even lattice I fixed by the twist and on
the shift h modulo I* (e6_siblings.py). So T = sum of the charges of the left-handed fermions satisfies g T = T for every
g in Stab(h) = {g in O(I): g h = h mod I*}. Here: f = dimension of the space of vectors fixed by Stab(h) against T, for
every class (I, h) of the genus (16 lattices, mass formula). Stab(h) from random Schreier generators: the space found
contains the true one, so f = 0 is exact.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ORB5.pkl OUT.json
"""

import json
import sys
from collections import Counter

import e6_siblings as es
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components


def actions(g):
    """Points h = x/3 + y/2 with level matching, the matrices of O(I) and their permutations of the points."""
    ms, part = es.generators(g), []
    ms = ms + [np.round(np.linalg.inv(m)).astype(int) for m in ms]
    for p, mod in ((3, 3), (2, 4)):
        piv, lift = es.reduction(g, p)
        k = len(piv)
        q = np.array(np.unravel_index(np.arange(p**k), (p,) * k)).T
        x = q @ lift
        ok = np.flatnonzero(np.einsum("ni,ni->n", x @ g, x) % mod == 0)
        where = np.full(len(q), -1)
        where[ok] = np.arange(len(ok))
        w = p ** np.arange(k - 1, -1, -1)
        part.append((x[ok], [where[q[ok] @ ((lift @ m @ g)[:, piv] % p) % p @ w] for m in ms]))
    return ms, part


def fixed_space(gens):
    """Orthonormal rows spanning {v: v t = v for all t}."""
    m = np.hstack([t - np.eye(14) for t in gens])
    u, s, _ = np.linalg.svd(m)
    return u[:, np.r_[s, np.zeros(14 - len(s))][:14] < 1e-8].T


def lattice(cl, like, rng):
    g = np.array(cl["gram of I"], int)
    ms, ((x3, a3), (x2, a2)) = actions(g)
    n2, n = len(x2), len(x3) * len(x2)
    perm = [(i[:, None] * n2 + j[None]).ravel().astype(np.int32) for i, j in zip(a3, a2, strict=True)]
    rows = np.tile(np.arange(n, dtype=np.int32), len(ms))
    graph = coo_matrix((np.ones(len(rows), np.int8), (rows, np.concatenate(perm))), shape=(n, n)).tocsr()
    lab = connected_components(graph, directed=False)[1]
    first, size = np.unique(lab, return_index=True)[1], np.bincount(lab)
    assert len(first) == cl["shifts"]
    only, out = es.Only(g, like), []
    roots2, roots1 = es.pf.level_two_roots(g), es.pf.of_norm(g, 2)
    for a, s in zip(first, size, strict=True):
        order, pred = breadth_first_order(graph, a, directed=True)
        assert len(order) == s

        def word(b, a=a, pred=pred):
            """Matrix t with a t = b, along the tree."""
            t = np.eye(14, dtype=int)
            while b != a:
                p = pred[b]
                k = next(k for k in range(len(ms)) if perm[k][p] == b)
                t, b = ms[k] @ t, p
            return t

        gens = []
        for _ in range(40):
            b = order[rng.integers(len(order))]
            k = rng.integers(len(ms))
            t = word(b) @ ms[k] @ np.round(np.linalg.inv(word(perm[k][b]))).astype(int)
            assert (t @ g @ t.T == g).all()
            gens.append(t)
        v = fixed_space(gens)
        h = x3[a // n2] / 3 + x2[a % n2] / 2
        h6 = np.round(6 * h @ g).astype(int)
        z = np.linalg.inv(g)
        for t in gens[:5]:
            d = (h @ t - h) @ g
            assert np.abs(d - np.round(d)).max() < 1e-8
        net = Counter()
        for (_, q), m in only.left(h).items():
            net[q] += m
            net[tuple(-c for c in q)] -= m
        tr = sum((np.array(q) * m for q, m in net.items()), np.zeros(14)) / 12 @ z
        assert np.abs(tr - (tr @ v.T) @ v).max() < 1e-6 or not len(v) and np.abs(tr).max() < 1e-6
        un = np.array([r / 2 for r in roots2 if r @ h6 % 6 == 0] + [r for r in roots1 if r @ h6 % 6 == 0]).reshape(-1, 14)
        out.append({"size": int(s), "f": len(v), "T2": round(float(tr @ g @ tr), 4), "chiral": sum(abs(m) for m in net.values()) // 2,
                    "abelian rank": 14 - (int(np.linalg.matrix_rank(un)) if len(un) else 0),
                    "x": x3[a // n2].tolist(), "y": x2[a % n2].tolist()})
    return out


def main(orb5, path):
    like, rng, res = es.twist_of(orb5), np.random.default_rng(1), []
    for i, cl in enumerate(json.loads(es.DATA.read_text())):
        rows = lattice(cl, like, rng)
        res.append(rows)
        print(i, len(rows), Counter((r["f"], r["T2"] == 0, r["chiral"] > 0) for r in rows).most_common(), flush=True)
        with open(path, "w", encoding="utf8") as fh:
            json.dump(res, fh)


if __name__ == "__main__":
    main(*sys.argv[1:])
