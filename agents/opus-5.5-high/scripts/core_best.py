# ruff: noqa: E501, E701, E702, E741
"""core-best: one integer identity decides whether any symmetry can keep the Higgs of an A2^3 string light together with all masses  (report core-best.md)

G = group of all selection-rule charges of the massless fields (22 left charges, twist sectors, right-moving rules), hypercharge included, t = charge of W.
A symmetry of any order, ordinary or R, continuous or finite, is a character of G.  A product is allowed iff its charge is t under all of them.
Control: the identity with one field left out (it must fail).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_best.py LABELS.pkl      LABELS from allorders_labels.py (seconds)
"""
import sys

import numpy as np
from core_generic import coord
from generic_count_lib import Model, hnf, inside


def main(path):
    m = Model(path)
    x = m.x.astype(object); t = m.t.astype(object)
    base = hnf(m.mods)                                                       # zero of G
    zero = lambda v: inside(base, v)                                         # noqa: E731
    ix = lambda k: [j for j, z in enumerate(m.type) if z == k]               # noqa: E731
    s = lambda k: sum((x[j] for j in ix(k)), 0 * t); n = lambda k: len(ix(k))    # noqa: E731
    print("fields", {k: n(k) for k in sorted(set(m.type)) if k != "1"}, "| types", sorted(set(m.type)))
    q, l = s("Q") + s("Qb") + s("d") + s("db"), s("L") + s("H") + s("e") + s("eb")
    e8, e3 = s("T1,1,0,0"), s("T0,0,2,0"); n8, n3 = n("T1,1,0,0"), n("T0,0,2,0")
    # sums of the full-rank matrices, for a light pair (hu, hd):   down = q + 3 hd - nd t,  lepton = l - hu - hd + 3 hd - nl t
    nd, nl = n("d") + n("Qb"), n("H") - 1 + n("e")
    assert n("Q") + n("db") == nd and n("L") - 1 + n("eb") == nl
    # down - lepton + 4 (sum over octets of 2 x8 - t) - (sum over triplets of 2 x3 - t)  =  hu + hd - t   <=>   I = 0
    ident = q - l + 8 * e8 - 2 * e3 - (nd - nl + 4 * n8 - n3 - 1) * t
    print("IDENTITY  down - lepton + 4 octets - triplets = Hu + Hd - W :", zero(ident), "| times 2, 3, 6:", [zero(k * ident) for k in (2, 3, 6)])
    print("order of the charge of W in G:", next(k for k in range(1, 100) if zero(k * t)))
    print("control, one field left out:", sum(zero(ident - x[j]) for k in ("Q", "Qb", "d", "db", "L", "H", "e", "eb") for j in ix(k)), "of", sum(n(k) for k in ("Q", "Qb", "d", "db", "L", "H", "e", "eb")), "hold")
    B = hnf([*m.x.tolist(), m.t.tolist(), *m.mods]); K = [coord(B, v) for v in m.mods]
    def rk(p):
        a = [[v % p for v in r] for r in K]; r = 0
        for c in range(len(B)):
            i = next((i for i in range(r, len(a)) if a[i][c]), None)
            if i is None: continue
            a[r], a[i] = a[i], a[r]; f = pow(a[r][c], -1, p); a[r] = [v * f % p for v in a[r]]
            a = [z if j == r or not z[c] else [(u - z[c] * w) % p for u, w in zip(z, a[r], strict=True)] for j, z in enumerate(a)]; r += 1
        return len(B) - r
    print("independent symmetries of order p (hypercharge included), p = 2, 3, 5, 7:", [rk(p) for p in (2, 3, 5, 7)])
    H, L = ix("H"), ix("L")
    print("Higgs mass itself allowed with every value off:", sum(zero(x[a] + x[b] - t) for a in H for b in L), "of", len(H) * len(L), "| largest number", int(np.abs(ident.astype(float)).max()))


if __name__ == "__main__":
    main(sys.argv[1])
