# ruff: noqa: E501, E731, E741
r"""Isolation against net matter in D = 4 (task origin-7, question 3): drawn left shifts of order 6 on the lattice of T3 (same right side, N = 1, fixed seed).

Every model is an exact lattice of signature (22, 9).  Printed: unbroken roots, largest c over all right parts (all fields, no Standard Model condition), the same with
the order of the plane, and the net matter = sum over charges of |n(q) - n(-q)| / 2.
c = 0 for every right part and N = 1: no direction of test A type.  All sectors have index 1 (inner twists).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [number of models]
"""

import sys
from collections import Counter

import numpy as np
import origin6_lattice as la
from origin5_grow import flat
from origin6_limit import key


def one(d, s):
    """(roots, {right part: (fields, c)}, net matter) for the left shift s (vector of R^30)."""
    old = la.V.copy()
    b = la.model({**d, "s vector": s})[0]
    assert (old == la.V).all()
    f, r = la.massless(b)
    J = np.r_[np.zeros(28), np.ones(3)]
    roots = r[:, :22]
    cls, net, seen = la.classes(f), Counter(), set()
    for v in f:
        if v @ J > 0:
            net[key(v[:22])] += 1
    chir = sum(abs(n - net.get(tuple(-x for x in k), 0)) for k, n in net.items()) / 2 if net else 0
    rows = []
    for c in cls.values():
        c = np.array(c)
        if key(-c[0, 22:]) in seen:
            continue
        seen.add(key(c[0, 22:]))
        rows.append((len(c), flat(c[:, :22], roots)[0]))
    # right vectors of norm 1 with p = 0: extra supersymmetry; their class also holds the 22 neutral moduli, which are not in f
    den = 720
    a = la.from_pari(la.pari.qfminim(la.to_pari(la.integral(b @ b.T * den)), den, None, 0)[2]).T
    free = 2 * int((np.abs(((a.astype(float) @ b)[:, :22]) ** 2).sum(1) < 1e-6).sum()) if a.size else 0
    return len(roots), sorted(rows, reverse=True), chir, free


def draw(d, n, seed=0):
    """Random s = v / 6, v in the invariant left lattice I, short, level matched."""
    from fractions import Fraction as Fr

    six = lambda z: np.array([float(Fr(x)) for x in z])
    root, base = la.lattice(six(d["u"]), six(d["w"]))
    f = np.array([six(d["u"]) @ root, six(d["w"]) @ root])
    pr = np.eye(root.shape[1]) - f.T @ np.linalg.inv(f @ f.T) @ f
    dual = la.reduce_basis(base @ pr, 60)
    inv = la.reduce_basis(np.linalg.inv(dual @ dual.T) @ dual, 60)
    s0 = six(d["s"]) @ root
    rng = np.random.default_rng(seed)
    out = [s0]
    while len(out) < n:
        s = rng.choice([-2, -1, 1, 2, 3], size=len(inv)) * (rng.random(len(inv)) < rng.choice([0.05, 0.1, 0.2, 0.5])) @ inv / 6
        if abs((6 * (s @ s - s0 @ s0) + 1e-6) % 2) < 1e-4:
            out.append(s)
    return out


if __name__ == "__main__":
    d = la.load()
    for s in draw(d, int(sys.argv[1]) if len(sys.argv) > 1 else 40):
        try:
            r, rows, net, free = one(d, s)
        except (StopIteration, AssertionError) as e:
            print("skipped", type(e).__name__, flush=True)
            continue
        print("N = 1" if not free else "more supersymmetry", "roots", r, "net", net, "c max", max((x[1] for x in rows), default=0), "(fields, c)", rows, flush=True)
