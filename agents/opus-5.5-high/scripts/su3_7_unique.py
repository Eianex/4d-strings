# ruff: noqa: E501
"""The vacuum of the SU(3)^7 model that is exact to every degree: all neutral components of A, B1, D2, E2 (task su3-7-vacuum, questions P2 and P4).

Every statement is a lattice test (su3_7_lattice.py): a coupling is allowed at some degree if and only if target - its charges is in L(S).  No coefficient enters.
Prints: pairs without mass to every degree (Goldstone pairs taken out), Yukawa couplings, proton operators, by blocks; lowest degree where allowed.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import su3_7_lattice as la
import su3_7_pairs as sp
import su3_7_poly as po
import su3_7_supports as ss

ON = [*range(9), *range(31, 46)]


def matching(m):
    return sp.matching(np.where(m, 1, 99), 1)


def main(out):
    s = la.Search()
    w = s.w
    assert {w.tag[i] for i in ON} == {"A", "B1", "D2", "E2"} and all((i in ON) == (w.tag[i] in ("A", "B1", "D2", "E2")) for i in range(64))
    b, bad = s.violations(np.array(ON))
    print("violations", bad)
    ok = lambda *r: la.coords(b, s.t - sum(r)) is not None  # noqa: E731
    p, md = sp.Pairs(), w.md
    gen = md.gen.reshape(-1, md.dim, md.dim)
    phi = ss.dflat(w, np.isin(np.arange(64), ON), np.random.default_rng(1), 2)[1]
    res = {"violations": bad, "pairs": {}, "couplings": {}}
    for k in sp.KEYS:
        ta, tb = (list(p.types(x)) for x in (sp.KEYS[k], sp.anti(sp.KEYS[k])))
        # a class may hold several copies
        na, nb = (list(p.types(x).values()) for x in (sp.KEYS[k], sp.anti(sp.KEYS[k])))
        ta, tb = ([t for t, n in zip(ts, ns, strict=True) for _ in range(n)] for ts, ns in ((ta, na), (tb, nb)))
        m = np.array([[ok(sp.row(*x), sp.row(*y)) for y in tb] for x in ta])
        v = po.Vars(k)
        e = po.embedding(v, md)[:, 64:]
        pt = np.array(v.part[64:])
        eaten = [int(np.linalg.matrix_rank(e[:, pt == q].conj().T @ (gen @ phi).T, 1e-8)) for q in (1, 2)]
        heavy = matching(m)
        left = [len(ta) - heavy - eaten[0], len(tb) - heavy - eaten[1]]
        res["pairs"][k] = {"copies": [len(ta), len(tb)], "eaten": eaten, "with a mass term (matching)": heavy, "massless to every degree": left,
                           "blocks with a mass term": sorted({f"{ta[i][0]} {tb[j][0]}" for i, j in np.argwhere(m)}), "copies by block": [dict(Counter(x[0] for x in t)) for t in (ta, tb)]}
        print(k, res["pairs"][k], flush=True)
    col = {"Q": [((-1, 0), 1, 1), ((1, -1), -1, 1), ((0, 1), 1, 1)], "u": ((1, 0), 0, -4), "d": ((1, 0), 0, 2), "e": ((0, 0), 0, 6), "L": ((0, 0), -1, -3), "Hu": ((0, 0), -1, 3)}
    ops = {"Q u Hu": [col["Q"][0], col["u"], col["Hu"]], "Q d Hd (and Q d L)": [col["Q"][0], col["d"], col["L"]], "L e Hd (and L L e)": [((0, 0), 1, -3), col["L"], col["e"]],
           "u d d": [((1, 0), 0, -4), ((-1, 1), 0, 2), ((0, -1), 0, 2)], "Q Q Q L": [*col["Q"], ((0, 0), -1, -3)], "u u d e": [((1, 0), 0, -4), ((-1, 1), 0, -4), ((0, -1), 0, 2), col["e"]]}
    vevs = [sp.row(w.tag[i], w.q[i]) for i in ON]
    for name, keys in ops.items():
        tab = defaultdict(lambda: None)
        n = 0
        for c in itertools.product(*[list(p.types(k)) for k in keys]):
            r = [sp.row(*x) for x in c]
            if ok(*r):
                n += 1
                bl = " ".join(sorted(x[0] for x in c))
                if tab[bl] is None or (n % 7 == 0 and n < 400):
                    z = p.lowest(vevs, r)
                    if z:
                        tab[bl] = min(tab[bl] or 99, int(z[0]))
        res["couplings"][name] = dict(tab)
        print(name, "allowed combinations", n, dict(tab), flush=True)
    with open(out, "w") as h:
        json.dump(res, h, indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
