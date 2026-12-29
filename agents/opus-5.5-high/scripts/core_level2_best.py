# ruff: noqa: E501
r"""CORE-15, point 3: string 271 of core_families_h, the only kind (four equal rows) with levels (2, 2, 10/3), three net families, joined copies and a cubic term H Q u  (R10980-R10999).

h = diag(1, w, w, w, w, w^2) in both blocks and an SU(6) x U(1) element of E6, phase 1/3.  Exact signs; D = 0 for the whole gauge group and F = 0 at cubic order.
"u kept" / "Q kept": the two neutral values that would give a cubic mass to the u (or Q) of the top term are zero.        python core_level2_best.py [OUT.json]
"""
import json
import sys
from collections import Counter

import numpy as np
from core_families import ZERO, _near, group, readings
from core_families_states import irreps, nice, sm_labels
from core_level2_orders import load, orders, rep
from core_level2_scan import components, components_L, light, tables
from core_level2_signs import Signed
from core_level2_vacuum import adjoints, joiners
from sixth_susy_engine import cubics

key = lambda y: tuple((np.round(36 * y) + 0.).tolist())   # noqa: E731


def reading(S, M):
    """The reading whose neutral fields join both copies."""
    readings(S, levels=[(2, 2)])
    for *_, A, B, W in S.three:
        z = np.abs(np.c_[sum(M.P @ x.T for x in A), sum(M.P @ y for y in B), M.P @ W]).max(1) < 1e-6
        if all(len(q) for q in joiners(M, np.flatnonzero(z).tolist(), A, B)):
            lab = sm_labels(M.P, A, B, W)
            r = irreps(lab)
            return A, B, W, 1 if r.get((0, 1, 1, 1), 0) > r.get((1, 0, 1, -1), 0) else -1, lab
    return None


if __name__ == "__main__":
    d = json.load(open("../data/core_families_h.json"))[271]
    S, ch, M = load(d)
    print("string 271", d["h"], "t", d["t"], group(S.roots()), "| lowest left level of the sectors g, g^2, g^3 (with every power of h):", d["left vacuum"])
    Z = Signed(S, M, cubics(ch))
    A, B, W, g, lab = reading(S, M)
    T, zero = M.P.sum(0), [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
    N, c, t = set(zero), components(lab, g), tables(ch, Z.cu)
    r = irreps(lab)
    print("E_root W = 0:", Z.check(), "| fields", len(ch), nice({(a2, a1, w, -y): v for (a1, a2, w, y), v in r.items()} if g < 0 else r))
    print("left levels by element g^a h^b:", {(a, b): round(sum(float(min((_near(8, key(a * S.V[i] + b * S.U[i]), 2.)**2).sum(1), default=9)) for i in range(2)) / 2 - 1, 4) for a in range(4) for b in range(3)}, "+ the E6 part")
    assert len(ZERO) == 8
    mir = lambda i, f: {j: [x for x, _ in t.get((i, j), []) if x in N] for j in c[f + "b"] if any(x in N for x, _ in t.get((i, j), []))}   # noqa: E731
    for f in "Qu":
        for i in c[f]:
            same = [j for j in c[f] if j != i and np.abs(M.P[i] - M.P[j]).max() < 1e-6]
            print("  ", f, i, "sector", M.a[i], rep(S, M.P[i]), "planes", np.round(M.h[i], 2), "| same left charge:", same, "| mirrors with a cubic mass {mirror: values}:", mir(i, f))
    L = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
    top = [(a, b, x) for a in c["Q"] for b in c["u"] for x, _ in t.get((a, b), []) if x in c["H"]]
    down = [(a, b, x) for a in c["Q"] for b in c["d"] for x, _ in t.get((a, b), []) if x in L]
    print("  H Q u:", top, "| sectors", [tuple(int(M.a[i]) for i in q) for q in top])
    print("  L Q d:", down)
    b0, out = Z.singlets(A, B, zero), {}
    Q1, u1, _ = next(q for q in top if not mir(q[0], "Q") and mir(q[1], "u"))
    Q2, u2, _ = next(q for q in top if mir(q[0], "Q") and not mir(q[1], "u"))
    offu, offQ = ([x for v in mir(i, f).values() for x in v] for i, f in ((u1, "u"), (Q2, "Q")))
    for nm, off in (("no condition", []), ("u kept", offu), ("Q kept", offQ), ("both kept", offu + offQ)):
        b = b0
        if off:
            _, s, vh = np.linalg.svd(b0[[zero.index(x) for x in off]])
            b = b0 @ vh[int((s > 1e-9).sum()):].T
        z, V = Z.solve(zero, b, joiners(M, zero, A, B), tries=10, T=T)
        q = light(ch, Z.cu, lab, g, coef=Z.sign, v=z)
        out[nm] = {"zero values": off, "D and F violation / (sum v^2)^2": V / (np.abs(z)**2).sum()**2, "broken, left": Z.broken(z), "pairs (fields, mirrors, heavy)": q[0], "up masses": q[1], "down masses": q[2], "adjoints (fields, mass, eaten, left)": adjoints(Z, lab, z, S, A, B, W)}
        print(nm, out[nm], flush=True)
    on = [i for i in zero if i not in offu]
    single = [i for i in c["Q"] if not mir(i, "Q")]
    us = [i for i in c["u"] if not mir(i, "u")] + [u1]
    H = [x for x in c["H"]]
    TT, _ = orders(M, on, single, us, H, top=6)
    print("least order of Q u masses with 'u kept'; rows Q", single, "columns u", us, TT.tolist())
    print(Counter(M.a[zero].tolist()))
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=1, default=str)
