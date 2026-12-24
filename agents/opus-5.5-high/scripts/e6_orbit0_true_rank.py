"""Orbit 0: gauge bosons that carry no charge under the rank-14 Cartan (warning of 2026-12-24).

Method 1: the exact projected partition function (front_a3) labels every massless vector with its
14 charges and with pL^2/2 of its lattice momentum; a hidden neutral boson has charge 0, pL^2/2 = 1.
Method 2: such a boson needs a purely left-moving lattice vector of norm 2 with zero projection on
the fixed lattice I, i.e. sum_i theta^i v = 0. All the norm-2 vectors of the pure left lattice are
listed and projected. No projection signs are used, so an empty list is a proof.
Run: PYTHONPATH="src;agents/opus-5.5-high/scripts" python FILE
"""

import json
from collections import Counter

import e6_orbit_spectra as es
import e6_orbit_toral as et
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact


def main():
    m = es.model(json.loads(es.DATA.read_text())[0])
    toral, a = et.toralise(m), next(iter(f25.chiral_shifts(m).values()))
    spec, _ = et.spectrum(m, toral, a)
    count = Counter()
    for sector, c in fa.gauge_bosons(spec).items():
        for (q, pl2), n in c.items():
            count[sector, "charged" if any(q) else "neutral", str(pl2)] += n
    print("method 1, vectors by (sector, charge, pL^2/2):", dict(count))
    right = m.coords[:, 24:]
    den = sp.ilcm(*(sp.Rational(x).q for x in right))
    _, u, r = fa._int_row_reduce((den * right).tolist())
    left = sp.Matrix(u[r:])
    gram = left * m.gram * left.T
    print("pure left lattice: rank", left.rows, "det", gram.det())
    v = np.array([list(map(int, x)) for x in short_vectors_exact(gram.tolist(), 2)])
    g = np.array(gram.tolist(), int)
    v = v[np.einsum("ij,jk,ik->i", v, g, v) == 2]
    full = v @ np.array(left.tolist(), int)
    rest = np.array(toral[0].tolist(), int)
    acc, w = np.zeros_like(full), full
    for _ in range(6):
        acc, w = acc + w, w @ rest
    assert (w == full).all()
    print("method 2, roots:", len(v), "fixed by the twist:",
          int((full @ rest == full).all(1).sum()),
          "with zero projection on I:", int((~acc.any(1)).sum()))


if __name__ == "__main__":
    main()
