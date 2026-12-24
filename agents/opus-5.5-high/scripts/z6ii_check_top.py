r"""Cubic couplings Q u^c H_u of a Z2 x Z6-II content (task z6ii-check), from z6ii_check_engine.py.

A cubic term of the superpotential needs, for its three left-handed fermions: sum of the 14 charges = 0;
number of x-twisted fields even; right momenta (exact, x does not touch them): sum P = 0 (6 numbers)
and sum r = (-1/2, -1/2, -1/2) (this is H-momentum plus the space-group rule of eta); and, when the
three fields are not twisted by x, sum of the 22 left momenta = 0 for some choice of p or x p. With D = 1
copy in the x sector the three-point function of the surviving terms is a product of non-zero
exponentials; the only sum is over p and x p, and both terms are equal because every state is invariant.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [CONTENT ...]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import z6ii_check_engine as ze


def load(i):
    data = json.loads(ze.DATA.read_text(encoding="utf8"))
    rec = next(r for r in data["models"] if r["content"] == i)
    m = ze.Model(rec, data["form"], ze.right_shift())
    ze.analyse(m)
    return m


def orient(m):
    """Weights with the sign for which the net families are Q, u, d, L, e; sets m.sign."""
    c = ze.content(m, m.chi)
    q = (0, 1, 1, 1)
    m.sign = 1 if c[q] > c[ze.bar(q)] else -1
    return m.sign


def states(m):
    """Left-handed states: dict(charge, weights, a, b, P, r, p, osc), one entry for each copy."""
    s, out = orient(m), []
    w = m.weights([c[0] for c in m.chiral])
    for (q, a, b, pr, osc, n, p), t in zip(m.chiral, w, strict=True):
        for i in range(n):
            out.append({"q": np.array(q), "w": tuple((s * t).tolist()), "a": a, "b": b, "P": pr[:6],
                        "r": np.round(6 * pr[7:]).astype(int), "p": p, "osc": osc, "copy": i})
    return out


def allowed(m, fields):
    """Selection rules of a coupling of any number n of left-handed fields: for n > 3 the n - 3 picture
    changes add right momenta, so only charges, parity of x and the class of eta are tested."""
    if sum(f["q"] for f in fields).any() or sum(f["a"] for f in fields) % 2:
        return False
    if len(fields) > 3:
        return sum(f["b"] for f in fields) % 6 == 0
    if np.abs(sum(f["P"] for f in fields)).max() > ze.EPS:
        return False
    if tuple(sum(f["r"] for f in fields)) != (-3, -3, -3):
        return False
    if any(f["a"] for f in fields):
        return True
    v = [(f["p"], f["p"] @ m.xa) for f in fields]
    return any(np.abs(sum(c)).max() < ze.EPS for c in itertools.product(*v))


def couplings(m):
    """(list of (i, j, k), Q states, u states, H states) for one component of colour and isospin."""
    st = states(m)
    s1 = {(0, 1, 1, 1): None}
    by = defaultdict(list)
    for x in st:
        by[x["w"]].append(x)
    # Q with colour weight (0, 1), T3 = +1/2, 6Y = 1; u^c with colour (0, -1), 6Y = -4; H_u with T3 = -1/2
    qs, us, hs = by[0, 1, 1, 1], by[0, -1, 0, -4], by[0, 0, -1, 3]
    assert s1
    out = []
    neutral = 0
    hq = defaultdict(list)
    for k, h in enumerate(hs):
        hq[tuple(h["q"].tolist())].append(k)
    for i, q in enumerate(qs):
        for j, u in enumerate(us):
            for k in hq.get(tuple((-q["q"] - u["q"]).tolist()), []):
                neutral += 1
                if allowed(m, (q, u, hs[k])):
                    out.append((i, j, k))
    return out, qs, us, hs, neutral


def main(which):
    for i in which:
        m = load(i)
        c, qs, us, hs, neutral = couplings(m)
        print(f"content {i}: Q {len(qs)}, u^c {len(us)}, H_u {len(hs)}; neutral triples {neutral}, "
              f"allowed {len(c)}")
        rng = np.random.default_rng(1)
        mat = np.zeros((len(qs), len(us)))
        for a, b, k in c:
            mat[a, b] += rng.normal()
            print("  Q", a, (qs[a]["a"], qs[a]["b"]), "u", b, (us[b]["a"], us[b]["b"]), "H", k,
                  (hs[k]["a"], hs[k]["b"]))
        single = Counter()
        for k in {k for _, _, k in c}:
            x = np.zeros_like(mat)
            for a, b, l in c:
                if l == k:
                    x[a, b] = rng.normal()
            single[int(np.linalg.matrix_rank(x))] += 1
        print("  rank with every H_u on", np.linalg.matrix_rank(mat), "| H_u components by rank",
              dict(single))


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]] or [3])
