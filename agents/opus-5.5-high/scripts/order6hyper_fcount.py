# ruff: noqa: E501, E731, E741
r"""F = 0 against unknowns, degree by degree, for the live models of order6hyper_live.py (task order6-hyper, point 5).  Counting only: no vacuum is looked for and no coefficient is drawn.
The vacuum switches on every neutral state of class 0 that D = 0 allows.  Each neutral state of class 2 gives one equation, which starts at the least degree of  phi * (switched on)^n  allowed by charges, sectors, half turn and the 120 degree turns of the planes without line (whole-number programme).
Unknowns: switched on states - broken generators + 3 plane moduli.
Run: python FILE LIVE.json OUT.json [only models with a Q pair: q]
"""

import json
import sys
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_full as f
import order6_residual as R
import order6_z3z3 as z
import order6hyper_class as solver
from order6_z33_top import spec
from order6_z36_end import prep
from scipy.optimize import Bounds, LinearConstraint, milp

SK = np.array([(0, 0), *z.SEC])


def least(A, b, mod):
    """Least sum n, n >= 0 whole, with A n = b, the last rows modulo mod."""
    k, m = A.shape[1], len(mod)
    M = np.c_[A, np.r_[np.zeros((len(A) - m, m)), -np.diag(mod)]]
    lo = np.r_[np.zeros(k), np.full(m, -400)]
    r = milp(np.r_[np.ones(k), np.zeros(m)], constraints=LinearConstraint(M, b, b), integrality=np.ones(k + m), bounds=Bounds(lo, np.r_[np.full(k, 60), np.full(m, 400)]), options={"time_limit": 20})
    return None if r.x is None else int(round(r.x[:k].sum())), r.status


def count(e):
    P, _ = spec(*e["id"])
    a, b = e["id"][2:4]
    if e["id"][4]:
        a, b = -a, -b
    w, J, c, S, _, _ = R.model(P, a, b, ["0"] * 16)
    Y = np.array([float(Fr(q)) for q in e["Y"]])
    v = w @ Y
    den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
    rows, sing, base = prep(w, J, c, S, Y * den, den)
    so, _ = solver.solve(rows, sing, base)
    G, Ks = so["G"], so["Ks"]
    while G.shape[1] < Ks.shape[1]:
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    sv, sk, si = (np.array([s[i] for s in sing]) for i in range(3))
    V = (sk + G @ Ks.T) % 4
    m = J[si, 6]
    t = (w * J[:, 6][:, None]).sum(0) / 6
    order = np.argsort(-((V == 0) * m).sum(1) + ((V == 2) * m).sum(1), kind="stable")
    for g in order:
        on = np.nonzero(V[g] == 0)[0]
        s, fi = K.support(sv[on] / 12, t)
        if fi and np.linalg.matrix_rank(sv[on[s]]) == 12:
            on = on[s]
            break
    off = np.nonzero(V[g] == 2)[0]
    lab = lambda i: np.r_[sv[i], SK[J[si[i], 0]], J[si[i], 3:5]]
    types = np.unique([lab(i) for i in on], axis=0)
    M = types.T.astype(float)
    deg = {}
    rank = int(np.linalg.matrix_rank(sv[on]))
    for i in off:
        l = tuple(lab(i).tolist())
        if l not in deg:
            deg[l] = [0, *least(M, np.r_[np.zeros(16), 0, 0, 3, 3] - np.array(l), (3, 3, 9, 9))]
        deg[l][0] += int(m[i])
    roots = f.gauge_roots(S)
    broken = rank + len(roots) - 8                                    # everything but SU(3) x SU(2) x U(1)
    N = int(m[on].sum()) - broken + 3
    h = {}
    for n, d, _ in deg.values():
        q = "never found" if d is None else d + 1
        h[q] = h.get(q, 0) + n
    cum, tot = {}, 0
    for d in sorted(q for q in h if q != "never found"):
        tot += h[d]
        cum[d] = tot
    bad = next((d for d, q in cum.items() if q > N), None)
    return {"unknowns": N, "equations up to degree": cum, "without term": h.get("never found", 0), "undecided in time": sum(n for n, d, s in deg.values() if s == 1), "first degree with more equations than unknowns": bad}


if __name__ == "__main__":
    with open(sys.argv[1]) as fh:
        L = json.load(fh)
    out = []
    for e in L:
        if len(sys.argv) > 3 and (e["pairs"]["Q"] < 1 or e["miss 3000 GeV"] > .5):
            continue
        r = {"id": e["id"], "group": e["group"], "k_Y": e["k_Y"], "Y": e["Y"], "pairs": e["pairs"], **count(e)}
        out.append(r)
        print(r["id"], r["group"], r["unknowns"], r["equations up to degree"], "no term", r["without term"], "undecided", r["undecided in time"], "| fails at", r["first degree with more equations than unknowns"], flush=True)
    with open(sys.argv[2], "w") as fh:
        fh.write(json.dumps(out, separators=(",", ":")) + "\n")
