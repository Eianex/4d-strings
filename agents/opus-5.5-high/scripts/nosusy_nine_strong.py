# ruff: noqa: E501, E741
r"""Hidden groups that become strong: multiplets they hold, and whether a bilinear condensate can keep SU(2) x U(1)_Y, or only electromagnetism and colour  (task nosusy-nine).

Test (necessary condition): the condensate gives mass to every fermion of the strong factor, <psi psi> singlet of it.  With the charges under a group G the massless fermions of the factor must then be a real representation of factor x G.
G = colour x weak x Y: the condensate can leave the Standard Model alone.   G = colour x electromagnetism only: it must break the weak force and may do it like a Higgs.   Neither: it breaks electromagnetism or colour (or leaves massless
composites).  All = also the unbroken U(1)s.  Halves are not kept: a condensate may join the two halves.
Run: python FILE SCAN9.json POINTS.npz OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from higgs_zero_list import COEF
from nosusy_confine_filter import dual_coxeter
from nosusy_e6_engine import Left
from nosusy_half_order3 import gens, solutions
from nosusy_htypes_flat import Mass
from nosusy_htypes_vacuum import null
from nosusy_nine_model import String
from nosusy_nine_table import massless
from nosusy_nine_vacuum import NINE
from nosusy_z3_class import algebra


def odd(q, n, cols):
    """Weights without conjugate when only the charges `cols` count."""
    c = Counter()
    for k, v in zip(q, n, strict=True):
        c[tuple((np.round(k[cols], 2) + 0.).tolist())] += v
    return int(sum(abs(v - c.get(tuple(-z + 0. for z in k), 0)) for k, v in c.items()) // 2)


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    scan = {tuple(o["V"]): o for o in json.loads(open(sys.argv[1]).read())}
    pts, out = np.load(sys.argv[2]), []
    for V in NINE:
        s = String(L, V, mass)
        f = pts["_".join(map(str, V))]
        on = s.W[(np.abs(f)**2).sum(1) > 1e-6]
        n = s.W.shape[1]
        B = null(np.vstack([np.kron(np.eye(n // 3), np.ones(3)), on]), n)
        left = algebra(np.array([r for r in s.roots if not len(on) or np.abs(on @ r).max() < 1e-6]))
        ml = massless(s, f, B)
        P = np.array([k for h in ml for k, v in h.items() if v[0]])
        N = np.array([v[0] for h in ml for k, v in h.items() if v[0]])
        H = np.array([a for a, h in enumerate(ml) for k, v in h.items() if v[0]])
        done = set()
        for c, w, e in solutions(scan[V]):
            cc, a, Y = gens(s.st, c, w, e)
            if len(on) and np.abs(on @ np.vstack([cc, a, Y]).T).max() > 1e-3:
                continue
            sm = np.c_[np.round(P @ (B @ np.c_[cc.T, a])), np.round(60 * (P @ (B @ Y))) / 60] + 0.
            for x, r in left:
                if np.abs(r @ cc.T).max() > .5 or np.abs(r @ a).max() > .5:
                    continue
                h = np.round(P @ (B @ r.T)).astype(int)
                feel = np.abs(h).max(1) > 0
                b = 11 / 3 * dual_coxeter(x) - 2 / 3 * float((N * h[:, 0]**2).sum()) / 4
                if b < .1:
                    continue
                q = np.c_[h, sm, sm[:, [3]] + sm[:, [2]] / 2, P][feel]
                k = h.shape[1]
                top = feel & (h >= 0).all(1) & (sm[:, 2] >= 0) & (sm[:, :2] >= 0).all(1)
                mult = Counter()
                for j in np.flatnonzero(top):
                    mult[f"{''.join(map(str, h[j]))} ({''.join(str(int(round(z))) for z in sm[j, :2])},{int(round(sm[j, 2])) + 1},{sm[j, 3]:+.3g}) half {H[j]}"] += int(N[j])
                o = {"V": list(V), "kY": e["kY"], "factor": x, "b": round(b, 2), "multiplets": dict(sorted(mult.items())),
                     "without partner: factor alone": odd(q, N[feel], list(range(k))), "with colour, weak, Y": odd(q, N[feel], list(range(k + 4))), "with colour and electromagnetism": odd(q, N[feel], [*range(k + 2), k + 4]),
                     "with everything unbroken": odd(q, N[feel], [*range(k), *range(k + 5, q.shape[1])])}
                z = json.dumps([o[t] for t in o if t not in ("V", "b")])
                if z in done:
                    continue
                done.add(z)
                out.append(o)
                print(json.dumps(o), flush=True)
    with open(sys.argv[3], "w") as g:
        json.dump(out, g)
