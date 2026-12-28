# ruff: noqa: E501, E741
r"""Clean vacua chosen for the top: for every string with a matter parity, ask for one vev that gives Q u H_u at first order with u and H_u from the points  (task asym-planes-2, part 9)

For the pairs (up coupling, down coupling) allowed by the charges, first the pair of origins that the fit allows (up: points, points with 1 vev; down: points, planes with 3 vevs): the largest clean support that contains their vevs,
then all exponents (asym_planes2_report.py).  At most MANY pairs per element, evenly spaced in the list.  Without such a pair: one support without demand.
Run: python FILE SCAN.json OUT.json MANY SECONDS PROTON.json [PROTON2.json ...]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_flat import PATS, monomials, solve
from asym_planes2_report import fterms, observables
from asym_planes2_strings import NAME, String
from asym_planes_flat import flat


def couplings(s, X, live, chi, N, h, quark, higgs, sign, top):
    """[(sector of the quark, of the Higgs, vevs)] with Q quark Higgs (vevs) neutral, the right classes, 0 to `top` vevs (3 at most)."""
    out, Q = [], s.st["Q"][0]
    q = np.array([X[k][1] for k in live])
    look = {}
    for i, v in enumerate(q):
        look.setdefault(tuple(np.round(v, 4) + 0.), []).append(live[i])
    for u, H in itertools.product(s.st[quark], s.st.get(higgs, [])):
        if (H[0] @ chi - sign * h) % N:
            continue
        r, lab = Q[1] + u[1] + H[1], NAME[u[2]][0] + NAME[H[2]][0]
        if np.abs(r).max() < 1e-6:
            out.append((lab, ()))
        out += [(lab, (k,)) for k in look.get(tuple(np.round(-r, 4) + 0.), [])]
        if top > 2:
            for i, j in itertools.combinations_with_replacement(range(len(live)), 2):
                out += [(lab, (live[i], live[j], k)) for k in look.get(tuple(np.round(-r - q[i] - q[j], 4) + 0.), []) if k >= live[j]]
    return out


if __name__ == "__main__":
    scan = json.loads(open(sys.argv[1]).read())
    many, sec = int(sys.argv[3]), float(sys.argv[4])
    pro = [p for f in sys.argv[5:] for p in json.loads(open(f).read())]
    res = []
    for p in pro:
        s = String(p["case"], scan[p["case"]][p["kind"]]["x"], p["w"])
        X = s.st["N"]
        for a, v in p["patterns"].items():
            if not v["best"] or v["best"][0]:
                continue
            chi, (N, h, l) = np.array(v["best"][2]), next(z for k, z in PATS.items() if a.startswith(k))
            ok = {id(x) for x in s.N if x[0] @ chi % N == 0}
            live = [i for i, x in enumerate(X) if id(x) in ok]
            yes, sup = flat(np.array([X[i][1] for i in live]), s.A)
            if not yes:
                continue
            live = [live[i] for i in sup]
            up = couplings(s, X, live, chi, N, h, "u", "H_u", -1, 3)
            dn = couplings(s, X, live, chi, N, h, "d", "L or H_d", 1, 3)
            tab = {"up": dict(Counter(f"{q} {len(v)}" for q, v in up)), "down": dict(Counter(f"{q} {len(v)}" for q, v in dn))}
            print(p["case"], p["kind"], p["kY"], a[:12], tab, flush=True)
            # the pair that the fit allows first: up TT with 1 vev or UT with 3, down TU or TT with 3 vevs; last down TT with 1
            pair = [(a, b) for a in (("TT", 1), ("UT", 3)) for b in (("TU", 3), ("TT", 3))] + [(("TT", 1), ("TT", 1))]
            good = [(x, y) for a2, b2 in pair for x in up if (x[0], len(x[1])) == a2 for y in dn if (y[0], len(y[1])) == b2]
            step = max(1, len(good) // many)
            m = monomials(X, live)
            for x, y in good[::step][:many] or [(None, None)]:
                k = [x, y]
                need = [] if x is None else [[(j, c) for c in range(3)] for j in sorted({*x[1], *y[1]})]
                st, on = solve(X, live, m, s.A, sec, need=need)
                line = {"case": p["case"], "kind": p["kind"], "kY": p["kY"], "w": p["w"], "pattern": a, "delta": chi.tolist(), "asked": k, "couplings by charges": tab, "status": st, "on": on}
                if on:
                    line |= {"rank": int(np.linalg.matrix_rank(np.array([X[j][1] for j, _ in on]), tol=1e-6)), "F-terms": fterms(s, X, on), **observables(s, chi, N, h, l, on, X)}
                res.append(line)
                print(p["case"], p["kind"], p["kY"], '   ', k, st, len(on or []), line.get("t, c/t, u/t, b, s/b, d/b, V_cb, V_ub, V_us"), flush=True)
                with open(sys.argv[2], "w") as fh:
                    json.dump(res, fh)
