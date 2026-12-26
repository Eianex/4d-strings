# ruff: noqa: E501
"""Exact lattice test of W -> -W (task e62f-check). Own code.

Look for G = (left automorphism; half turn of one right plane, which exchanges its simple roots in the shift basis) that commutes with N and maps
the lattice Lam of e62f_check_spectrum.py (all shifts and the torsion are inside it) to itself, and keeps psi. Left part: a permutation of the
blocks with diagram flips, times a Weyl element of each E6 (all 51840 are tried) and of each A2.
Run: python FILE KEY PLANES(01|10) TORSION OUT.npy
"""

import itertools
import sys

import numpy as np
from e62f_check_spectrum import FLIP, D, build, cartan


def weyl(k):
    c = cartan(k)
    gens = []
    for i in range(k):
        m = np.eye(k, dtype=np.int8)
        m[:, i] -= c[:, i].astype(np.int8)  # row vector x -> x - (x.a_i) a_i
        gens.append(m)
    seen = {np.eye(k, dtype=np.int8).tobytes()}
    todo = [np.eye(k, dtype=np.int8)]
    for m in todo:
        for s in gens:
            n = m @ s
            b = n.tobytes()
            if b not in seen:
                seen.add(b)
                todo.append(n)
    return np.array(todo, dtype=np.int64)


def left_maps(o):
    """Block permutations with diagram flips that preserve L and commute with nu."""
    ks = o.kinds
    out = []
    for p6 in itertools.permutations(range(2)):
        for p2 in itertools.permutations(range(2, 7)):
            perm = (*p6, *p2)
            for fl in itertools.product((0, 1), repeat=7):
                g = np.zeros((22, 22), dtype=np.int64)
                for i, k in enumerate(ks):
                    g[o.at[i], o.at[perm[i]]] = np.eye(k, dtype=np.int64)[FLIP[k] if fl[i] else range(k)]
                if (g @ o.nu != o.nu @ g).any():
                    continue
                if all(o.key(v) == [0] * 22 for v in o.L.astype(np.int64) @ g):
                    out.append((perm, fl, g))
    return out


def signs(o, g):
    """Image of the classes r1, r2, r3 as a 3 x 3 signed matrix (rows), read by products with the classes."""
    r = o.R3
    m = (3 * (r @ g @ o.gl @ r.T)) // D**2 % 3  # r_i^2 = 2/3 mod 1
    return np.where(m == 2, 1, np.where(m == 1, -1, 0))


if __name__ == "__main__":
    key, pl, t = sys.argv[1], tuple(int(x) for x in sys.argv[2]), int(sys.argv[3])
    o, _ = build(key, pl, t)
    r = []
    for i in range(3):
        # class glued to (2, 1)/3 in plane i
        w1 = [np.round(np.linalg.inv(cartan(k))[0] * D).astype(np.int64) for k in o.kinds]
        for w in itertools.product(range(3), repeat=7):
            v = np.concatenate([c * x for c, x in zip(w, w1, strict=True)])
            z = np.zeros(32, dtype=np.int64)
            z[:22] = v
            z[22 + 2 * i: 24 + 2 * i] = np.array([2, 1]) * D // 3
            q = o.gam @ o.g @ z
            if (q % D**2 == 0).all():
                r.append(v)
                break
    o.R3 = np.array(r)
    maps = left_maps(o)
    print("left maps", len(maps))
    we = weyl(6)
    wa = weyl(2)
    print("Weyl groups", len(we), len(wa))
    ab = np.stack([o.A, o.B])
    dual = o.lam @ o.g  # x in Lam iff dual x = 0 mod D^2
    found = []
    for perm, fl, g in maps:
        m = signs(o, g)
        if (np.abs(m) != np.eye(3)).any():
            continue
        neg = [i for i in range(3) if m[i, i] == -1]
        # right part: half turn of the planes whose class changes sign
        gr = np.eye(32, dtype=np.int64)
        gr[:22, :22] = g
        for i in neg:
            gr[22 + 2 * i: 24 + 2 * i, 22 + 2 * i: 24 + 2 * i] = [[0, 1], [1, 0]]
        im = ab @ gr  # images of the shifts, to be brought back by Weyl elements block by block
        # block conditions: u (g x) - x in the weight lattice of the block
        cand = []
        for i, k in enumerate(o.kinds):
            w = we if k == 6 else wa
            x = im[:, o.at[i]]
            y = ab[:, o.at[i]]
            d = np.einsum("ai,nij->naj", x, w) - y
            ok = ((d @ cartan(k)) % D == 0).all((1, 2))
            cand.append(np.flatnonzero(ok))
        n = [len(c) for c in cand]
        print("perm", perm, "flips", fl, "planes turned", neg, "Weyl candidates per block", n)
        if not all(n):
            continue
        # one solution for the moved blocks: identity where possible
        hits, kept = 0, 0
        for c in itertools.product(*(cand[i][:40] for i in range(2)), *(cand[i][:1] for i in range(2, 6)), cand[6]):
            u = np.eye(32, dtype=np.int64)
            for i, k in enumerate(o.kinds):
                u[o.at[i], o.at[i]] = (we if k == 6 else wa)[c[i]]
            f = gr @ u
            if (f @ o.N != o.N @ f).any():
                continue
            if ((o.lam @ f @ dual.T) % D**2 == 0).all():
                ps = all(o.psi(v) == o.psi(v @ f) for v in o.fix)
                hits += 1
                kept += ps
                if ps and kept == 1:
                    found.append((perm, fl, neg, f, ps))
        print("   automorphisms of Lam among them", hits, "with psi kept", kept)
    np.save(sys.argv[4], np.array([f[3] for f in found]))
    print("found", [(f[0], f[1], f[2], f[4]) for f in found])
