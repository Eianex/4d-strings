# ruff: noqa: E501, E741
r"""Can the light H_u of A5^4 D4 c 45 be a pure point state?  (task asym-planes-2, part 15)

Extra linear conditions on the clean supports: one copy b of the point H_u has no mass term with 1 or 2 vevs with any H_d of the Higgs class (every monomial has a factor that is off).
Asked at the same time: the 3-vev up coupling (u in the planes, H_u in the points) with p(T) and without S(T), that is a rank-one matrix: H_u in copy 0 and its two point vevs in copies 1 and 2, the plane vev in copy 0
(no loss: the shifts of the copies are symmetries); The two point vevs with a neutral field X of the string form eps X phi phi', so term-by-term F = 0 forbids the two copies; the third option has both vevs parallel, along copies 1 and 2.  And a 3-vev down coupling with its plane vevs in copy 0, so that the heavy quark direction is the same.  Then all exponents up to 6 vevs.
Run: python FILE SCAN.json PARITIES.json OUT.json [down couplings asked per element, 0 = none [seconds [single]]]
"""
import json
import sys

import numpy as np
from asym_planes2_flat import monomials, solve
from asym_planes2_report import fterms, observables
from asym_planes2_strings import String, tensor, terms
from asym_planes2_target import couplings
from asym_planes_flat import flat


def higgs_monomials(s, X, live, chi, H, b, rows=None):
    """Monomials (sets of (kind, copy)) that give a mass to copy b of the doublet H; with rows: {(kind, copy) of H_d: monomials}."""
    on, out, by = [X[k] for k in live], set(), {}
    for q, x in enumerate(s.st["L or H_d"]):
        if (x[0] @ chi - 1) % 2:
            continue
        for a in range(3):
            by.setdefault((q, a), set())
        for n in (1, 2):
            for t in terms(on, x[1] + H[1], n):
                F = tensor([x[2], H[2], *[on[i][2] for i in t]])
                for i in np.argwhere(np.abs(F[:, b]) > .5):
                    f = frozenset((live[k], int(c)) for k, c in zip(t, i[1:], strict=True))
                    out.add(f)
                    by[q, int(i[0])].add(f)
    return by if rows else list(out)


def others(s, X, live, chi, H):
    """For every other (doublet, copy) H_u of the Higgs class: its mass monomials with 1 or 2 vevs."""
    return [higgs_monomials(s, X, live, chi, G, b) for G in s.st["H_u"] if (G[0] @ chi + 1) % 2 == 0 for b in range(3) if not (G is H and b == 0)]


if __name__ == "__main__":
    scan, pro = (json.loads(open(f).read()) for f in sys.argv[1:3])
    many, sec = int(sys.argv[4]) if len(sys.argv) > 4 else 2, float(sys.argv[5]) if len(sys.argv) > 5 else 20
    single = len(sys.argv) > 6                                         # ask also that each of the other H_u has a mass term with 1 or 2 vevs
    res = []
    if "patterns" not in pro[0]:                                       # output of asym_planes2_parity.py: all its elements
        pro = [{k: r[k] for k in ("case", "kind", "kY", "w")} | {"patterns": {"Z2": {"best": [0, None, d]}}} for r in pro for d in r["deltas without massless pair"]]
    for p in pro:
        s = String(p["case"], scan[p["case"]][p["kind"]]["x"], p["w"])
        X = s.st["N"]
        chi = np.array(next(iter(p["patterns"].values()))["best"][2])
        ok = {id(x) for x in s.N if x[0] @ chi % 2 == 0}
        live = [i for i, x in enumerate(X) if id(x) in ok]
        live = [live[i] for i in flat(np.array([X[i][1] for i in live]), s.A)[1]]
        m = monomials(X, live)
        up = [x[1] for x in couplings(s, X, live, chi, 2, 1, "u", "H_u", -1, 3) if x[0] == "UT" and len(x[1]) == 3]
        dn = [x[1] for x in couplings(s, X, live, chi, 2, 1, "d", "L or H_d", 1, 3) if x[0] in ("TU", "TT") and len(x[1]) == 3]
        for H in s.st["H_u"]:
            if H[2] < 0 or (H[0] @ chi + 1) % 2:
                continue
            extra = higgs_monomials(s, X, live, chi, H, 0)
            for u in up[:1]:
                pl, pt = [j for j in u if X[j][2] < 0], [j for j in u if X[j][2] >= 0]
                m2 = monomials(X, live, {tuple(sorted(pt))})
                for swap in ((1, 2), (2, 1), "parallel"):
                    for y in dn[::max(1, len(dn) // many)][:many] if many else [()]:
                        if swap == "parallel":                         # both vevs along (0, 1, t): eps v v = 0, S(h, v, v) = 0, p(h, v, v) = t for h in copy 0
                            need = [[(j, c)] for j in pt for c in (1, 2)] + [[(pl[0], 0)]]
                            m0 = m2 + [frozenset({(j, 0)}) for j in pt]
                        else:
                            need = [[(pl[0], 0)], [(pt[0], swap[0])], [(pt[1], swap[1])]]
                            m0 = m + [frozenset({(pt[0], 0), (pt[1], 0)})]
                        need = need + [[(j, 0)] if X[j][2] < 0 else [(j, c) for c in range(3)] for j in sorted(set(y))]
                        cover = others(s, X, live, chi, H) if single else ()
                        if not all(cover):
                            print("a doublet without any mass term", [len(c) for c in cover], flush=True)
                            continue
                        st, on = solve(X, live, m0 + extra, s.A, sec, need=need, cover=cover)
                        line = {"case": p["case"], "kind": p["kind"], "kY": p["kY"], "w": p["w"], "delta": chi.tolist(), "copies of the point vevs": swap, "asked": [u, y], "conditions": len(extra), "status": st, "on": on}
                        if on:
                            line |= {"rank": int(np.linalg.matrix_rank(np.array([X[j][1] for j, _ in on]), tol=1e-6)), "F-terms": fterms(s, X, on), **observables(s, chi, 2, 1, 0, on, X)}
                        res.append(line)
                        print(p["kind"], swap, y, st, len(on or []), line.get("masses mu"), line.get("t, c/t, u/t, b, s/b, d/b, V_cb, V_ub, V_us"), line.get("masses d"), flush=True)
                        with open(sys.argv[3], "w") as fh:
                            json.dump(res, fh)
