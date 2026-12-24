"""Cubic Q u^c H_u couplings of the three-family models of z6ii_rest_hits.py, by selection rules.

Rules: the 14 charges sum to 0, the sector labels sum to 0 (a mod 2, b mod 6), and the internal
H-momenta of the three left-handed fermions sum to that of a superpotential term, (1, 1, 1)/2 up to
the common sign. The rule for the right lattice momenta (sum of P_R in the root lattice of E6 and
its phases) is only tested by class. A coupling listed here is ALLOWED, its coefficient is not
computed. Entries are counted as pairs (copies of Q) x (copies of u) with some H_u.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE HITS.json
"""

import json
import sys
from collections import defaultdict

import numpy as np
import z3xz6_index as zx
import z6ii_rest_hits as zh
import z6ii_rest_index as zr


def momenta():
    """{(b, class, phase): [3 internal H-momenta x 6]} of the left-handed massless fermions."""
    m = zr.right()
    v, r = m.vr[0], m.r[0]
    out = defaultdict(set)
    for b in range(6):
        for c, p, x in m.right_states((b,)):
            if abs(x[0] + 0.5) < 1e-6:
                ph = -(p - b * v / 2) @ zr.zi.C @ v - (x - b * r / 2) @ r
                out[b, c, round(ph * 72) % 72].add(tuple(np.round(6 * x[1:]).astype(int).tolist()))
    return dict(out)


def states(row, mom):
    """[(sector, class, H-momentum, integer charges, orthonormal charges, weight)]."""
    m = zh.model(row)
    out = []
    for a in (0, 1):
        for b in range(6):
            q, c, ph, w = m.left(a, b)
            e = zr.sc.euclid(q) if len(q) else q
            for (bb, cc, p), hs in mom.items():
                if bb != b:
                    continue
                hit = (c == cc) & zr.near(ph + p / 72) & (w > 0)
                z = np.round(72 * e[hit] @ zx.basis(m.case).T).astype(int) if hit.any() else []
                for t, y in zip(z, e[hit], strict=True):
                    out += [(a, b, cc, h, tuple(t.tolist()), y) for h in hs]
    return out


def top(row, mom):
    """Allowed (Q charge, sector) x (u charge, sector) entries, colour weight fixed."""
    a, b, w, f = (np.array(x) for x in row["frame"])
    st = states(row, mom)
    e = np.array([s[5] for s in st])
    lab = np.round(np.stack([2 * e @ a, 2 * e @ b, 2 * e @ w], 1)).astype(int)
    y = np.round(6 * e @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]).astype(int)
    kind = defaultdict(set)
    for s, t, z in zip(st, lab.tolist(), y.tolist(), strict=True):
        kind[(*t, z)].add(s[:5])
    # Q weight (0, 1, 1), u weight (0, -1, 0), H_u weight (0, 0, -1); all conjugate if the net Q
    # of this frame is negative
    net = zr.sc.weight_counts(*zh.model(row).net(), [(a, b, w, f)])[0][0]
    assert abs(net) == 3
    for g in (1 if net > 0 else -1,):
        qs, us, hs = (kind[tuple(g * i for i in k)] for k in
                      ((0, 1, 1, 1), (0, -1, 0, -4), (0, 0, -1, 3)))
        hits = set()
        for q in qs:
            for u in us:
                for h in hs:
                    if (q[0] + u[0] + h[0]) % 2 or (q[1] + u[1] + h[1]) % 6:
                        continue
                    if (q[2] + u[2] + h[2]) % 3:
                        continue
                    if any(i + j + k for i, j, k in zip(q[4], u[4], h[4], strict=True)):
                        continue
                    r = tuple(i + j + k for i, j, k in zip(q[3], u[3], h[3], strict=True))
                    if r == (3, 3, 3):  # 6 x (1/2, 1/2, 1/2)
                        hits.add((q, u, q[:2], u[:2], h[:2]))
        return {"entries": len({(x[0], x[1]) for x in hits}),
                "sectors (a, b) of Q, u, H_u": sorted({x[2:] for x in hits})}


def main(path):
    mom = momenta()
    print("H-momenta x 6 of left-handed fermions:",
          {b: sorted({h for k, v in mom.items() if k[0] == b for h in v}) for b in range(6)})
    for i, x in enumerate(json.load(open(path, encoding="utf8"))):
        res = top(x["row"], mom)
        print(i, x["group"], json.dumps(res), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
