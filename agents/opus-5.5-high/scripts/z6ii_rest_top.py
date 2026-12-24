"""Cubic Q u^c H_u couplings of the three-family models of z6ii_rest_hits.py, by selection rules.

Rules: the 14 charges sum to 0, the sector labels sum to 0 (a mod 2, b mod 6), and the internal
H-momenta of the three left-handed fermions sum to that of a superpotential term, (1, 1, 1)/2 up to
the common sign. The rule for the right lattice momenta (sum of P_R in the root lattice of E6 and
its phases) is only tested by class. A coupling listed here is ALLOWED, its coefficient is not
computed. `charges only` uses the 14 charges and nothing else: zero entries there closes a cubic
top for good. Extra Q, u pairs are included among the rows and columns.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE HITS.json
"""

import json
import sys
from collections import Counter, defaultdict

import numpy as np
import z3xz6_index as zx
import z6ii_rest_hits as zh
import z6ii_rest_index as zr


def momenta():
    """{(b, class, phase): Counter(3 internal H-momenta x 6)} of left-handed fermions."""
    m = zr.right()
    v, r = m.vr[0], m.r[0]
    out = defaultdict(Counter)
    for b in range(6):
        for c, p, x in m.right_states((b,)):
            if abs(x[0] + 0.5) < 1e-6:
                ph = -(p - b * v / 2) @ zr.zi.C @ v - (x - b * r / 2) @ r
                out[b, c, round(ph * 72) % 72][
                    tuple(np.round(6 * x[1:]).astype(int).tolist())] += 1
    return dict(out)


def states(row, mom):
    """[(sector, class, H-momentum, integer charges, copies, orthonormal charges)]."""
    m = zh.model(row)
    out = []
    for a in (0, 1):
        for b in range(6):
            q, c, ph, w = m.left(a, b)
            if not len(q):
                continue
            e = zr.sc.euclid(q)
            for (bb, cc, p), hs in mom.items():
                if bb != b:
                    continue
                hit = (c == cc) & zr.near(ph + p / 72) & (w > 0)
                if not hit.any():
                    continue
                z = np.round(72 * e[hit] @ zx.basis(m.case).T).astype(int)
                u, first, inv = np.unique(z, axis=0, return_index=True, return_inverse=True)
                n = np.bincount(inv.ravel(), w[hit])  # a pair {p, nu p} has two halves
                for t, y, k in zip(u, e[hit][first], n, strict=True):
                    out += [(a, b, cc, h, tuple(t.tolist()), round(k * x), y)
                            for h, x in hs.items()]
    return out


def top(row, mom):
    """The up matrix: rows = copies of Q, columns = copies of u^c, one weight of each. For charge
    rules alone and for all rules: entries, number of distinct H_u, and the largest rank for one
    H_u copy and for all of them (random coefficients)."""
    a, b, w, f = (np.array(x) for x in row["frame"])
    st = states(row, mom)
    e = np.array([s[6] for s in st])
    lab = np.round(np.stack([2 * e @ a, 2 * e @ b, 2 * e @ w], 1)).astype(int)
    y = np.round(6 * e @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]).astype(int)
    kind = defaultdict(list)
    for s, t, z in zip(st, lab.tolist(), y.tolist(), strict=True):
        kind[(*t, z)] += [s[:5]] * s[5]
    # Q weight (0, 1, 1), u weight (0, -1, 0), H_u weight (0, 0, -1); all conjugate if the net Q
    # of this frame is negative
    net = zr.sc.weight_counts(*zh.model(row).net(), [(a, b, w, f)])[0][0]
    assert abs(net) == 3
    g = 1 if net > 0 else -1
    qs, us, hs = (kind[tuple(g * i for i in k)] for k in
                  ((0, 1, 1, 1), (0, -1, 0, -4), (0, 0, -1, 3)))
    out = {"copies of Q, u, H_u": [len(qs), len(us), len(hs)]}
    rng = np.random.default_rng(1)
    for name, full in (("charges only", False), ("all rules", True)):
        mats, sect = [], set()
        for h in hs:
            m = np.zeros((len(qs), len(us)))
            for i, q in enumerate(qs):
                for j, u in enumerate(us):
                    if any(x + y_ + z for x, y_, z in zip(q[4], u[4], h[4], strict=True)):
                        continue
                    if full and ((q[0] + u[0] + h[0]) % 2 or (q[1] + u[1] + h[1]) % 6
                                 or (q[2] + u[2] + h[2]) % 3
                                 or any(x + y_ + z != 3 for x, y_, z in
                                        zip(q[3], u[3], h[3], strict=True))):
                        continue
                    m[i, j] = rng.normal()
                    sect.add((q[:2], u[:2], h[:2]))
            if m.any():
                mats.append(m)
        out[name] = {"H_u copies": len(mats), "entries": sum(int((m != 0).sum()) for m in mats),
                     "rank, one H_u": max((int(np.linalg.matrix_rank(m)) for m in mats), default=0),
                     "rank, all H_u": int(np.linalg.matrix_rank(sum(mats))) if mats else 0,
                     "sectors": sorted(sect) if full else len(sect)}
    return out


def main(path):
    mom = momenta()
    print("H-momenta x 6 of left-handed fermions:",
          {b: sorted({h for k, v in mom.items() if k[0] == b for h in v}) for b in range(6)})
    for i, x in enumerate(json.load(open(path, encoding="utf8"))):
        res = top(x["row"], mom)
        print(i, x["group"], json.dumps(res), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
