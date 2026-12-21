"""External labels that can enter the W18 separator annihilating W16."""

from collections import Counter
from itertools import combinations_with_replacement, product

import numpy as np
import sympy as sp
from opus_b46_su9_flavor_monoid import STARS
from opus_b46_su9_star_quadratic import dm
from opus_b46_su9_star_w18_contact_rank import (
    alljets,
    batches,
    exact,
    factors,
    geometry,
    label_of,
    pairing,
    parms,
    project,
    rat,
    vec,
)
from opus_b46_su9_star_w18_transfer import transfer


def expected_labels():
    ns = {
        tuple(sum(f in t for t in stars) for f in range(9))
        for stars in combinations_with_replacement(STARS, 4)
    }
    assert len(ns) == 120
    return {(n, c, a) for n, c, a in product(ns, range(5), range(3)) if (c + a) % 2 == 0}


def run():
    blocks = factors()
    V0, V1, G0, G1, Gq = alljets(*transfer(), blocks)
    idx, ch, ids, sg = geometry(blocks)
    rho = sp.sqrt(-3)
    ell = sp.zeros(1, 16)
    for j, a in zip(
        (0, 1, 2, 9),
        (
            -sp.Rational(253, 26) + sp.Rational(83, 78) * rho,
            sp.Rational(30, 91) * (1 - rho),
            -sp.Rational(9, 7) - sp.Rational(135, 91) * rho,
            1,
        ),
        strict=True,
    ):
        ell[0, j] = a
    t = ((0, ()), (3, ()), (6, ()))
    example = (
        (0, ((0, ()), (0, (0,)), (3, ()))),
        (0, ((3, ()), (6, ()), (6, (0,)))),
        (0, t),
        (0, t),
    )
    z = label_of([idx[t] for t in example], ids, sg)
    u = sp.Matrix(exact((V0, V1), (G0, G1), z))
    v = sp.Matrix(exact((V0, V1), (np.zeros_like(G0), Gq), z, True))
    sep = (dm(ell) * dm(u)).to_Matrix()[0]
    assert sep == (-11212448861174400 - 3864929697417600 * rho) / sp.Integer(3533641944391)
    assert not any((dm(ell) * dm(v)).to_Matrix())
    print("Nonzero genus-five separator", sep, flush=True)

    F, _ = rat((V0, V1))
    D, _ = rat(project(ell, (G0, G1)))
    pairs, cases = pairing(blocks, ch, ids, V0, "split")
    digits = [13**i for i in range(9)]
    base = 13**9
    eid = np.array(
        [
            sum(digits[i] for i, _ in t) + base * (c + 5 * sum(w.count(0) for _, w in t))
            for c, t in idx
        ],
        dtype=np.int64,
    )
    codes = [eid[p].sum(axis=1) for p in pairs]
    found = set()

    # Each nonzero modular value is already an exact nonzero witness for
    # its label. The monoid and parity bound the total label set above,
    # so no zero via modular testing is used in this support certificate.
    p = 100000081
    assert sp.isprime(p) and 24 * p * p < 2**63
    r = int(sp.sqrt_mod(-3, p))

    def root_support(root):
        support = set()
        V = tuple(vec(f, p, root) for f in F)
        G = tuple(vec(f, p, root) for f in D)
        cache = {}

        def block(ori, ix):
            key = ori, id(ix)
            if key not in cache:
                x, y, u, w = (z % p for z in batches(V, G, pairs[ori], ids, sg, ix, not ori))
                good = np.any(np.hstack((x, y, u[0], w[0])), axis=1)
                cache[key] = (ix[good], x[good], y[good], u[0, good], w[0, good])
            return cache[key]

        for a, b in cases:
            ia, x, y, u, w = block(0, a)
            ib, X, Y, U, W = block(1, b)
            i, j = np.nonzero((w @ X.T + u @ Y.T + y @ U.T + x @ W.T) % p)
            support.update(np.unique(codes[0][ia[i]] + codes[1][ib[j]]).tolist())
        return support

    for root in (r, -r):
        found.update(root_support(root))
    labels = {(tuple(z // d % 13 for d in digits), z // base % 5, z // (5 * base)) for z in found}
    assert labels == expected_labels()
    orbits = {min((tuple(n[p[i]] for i in range(9)), c, a) for p in parms()) for n, c, a in labels}
    assert (len(labels), len(orbits)) == (960, 184)
    print("Exact external support", len(labels), "orbits", len(orbits), flush=True)
    print("Composition counts", Counter((c, a) for _, c, a in labels), flush=True)


if __name__ == "__main__":
    run()
