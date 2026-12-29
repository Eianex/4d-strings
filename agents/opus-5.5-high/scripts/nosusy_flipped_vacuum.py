# ruff: noqa: E501, E741, E701, E702
r"""Where the SU(5) strings of the corrected list roll at one loop, with the flipped hypercharge  (task nosusy-flipped, step 3).

V = m.t + quartic, t = |field|^2.  A direction is flat to quartic order when sum t w = 0 and no two fields that are on have a common F term.  Least slope = least m.t with sum t = 1 over all of them:
an exact mixed-integer programme (one yes/no variable for each field, F pairs exclude each other, covered by cliques), solved to a proven bound.
Sets: all; singlets of SU(5); neutral under the Standard Model; colour and electric charge kept; with a 10 or 10bar that breaks SU(5) x U(1)_X to the Standard Model.
Run: python FILE EVEN.json CENSUS.json MASSES.json [X.json]      MASSES: output of nosusy_sixth_masses; X.json: flipped_x.json written by nosusy_flipped, else the shortest X in the centre
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_flipped import NAMES, SU5, charges, k_y
from nosusy_sixth_content import fields
from nosusy_sixth_masses import least
from origin22_half import factors
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix, csr_matrix
from turn_theorem_sixh import Six


def slope(w, m2, F, keep=None, must=None, limit=100):
    """(least slope, proven bound, fields, t, status)."""
    ix = np.arange(len(w)) if keep is None else np.flatnonzero(keep); w, m, F = w[ix], m2[ix], F[np.ix_(ix, ix)]; n = len(ix)
    Q = np.linalg.svd(w, full_matrices=False)[2][:np.linalg.matrix_rank(w, tol=1e-6)]; b = np.r_[np.zeros(len(Q)), 1]
    C = [LinearConstraint(np.c_[np.vstack([Q @ w.T, np.ones(n)]), np.zeros((len(Q) + 1, n))], b, b), LinearConstraint(csr_matrix(np.c_[np.eye(n), -np.eye(n)]), -np.inf, 0)]
    bad = F > 1e-3; left, r, c, k = np.triu(bad, 1), [], [], 0
    while left.any():
        i, j = np.unravel_index(np.argmax(left), left.shape); q, cand = [i, j], bad[i] & bad[j]
        while cand.any(): x = int(np.flatnonzero(cand)[0]); q.append(x); cand = cand & bad[x]
        r += [k] * len(q); c += [n + x for x in q]; k += 1; left[np.ix_(q, q)] = False
    if k: C.append(LinearConstraint(coo_matrix((np.ones(len(r)), (r, c)), shape=(k, 2 * n)).tocsr(), -np.inf, 1))
    if must is not None: C.append(LinearConstraint(np.r_[np.isin(ix, must).astype(float), np.zeros(n)][None], .01, np.inf))
    s = milp(np.r_[m, np.zeros(n)], constraints=C, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1), options={"time_limit": limit})
    if s.x is None: return None, None, [], [], s.message
    t = s.x[:n]; o = np.flatnonzero(t > 1e-6)
    return float(s.fun), float(s.mip_dual_bound), ix[o], t[o], s.message


def generators(c, X):
    """(colour coroots, weak coroot, Y, electric charge) of flipped SU(5): Y = (X - Z) / 5."""
    Y = (X - np.linalg.lstsq(c, np.array([0, 0, -5 / 6, 0]), rcond=None)[0]) / 5
    return c[:2], c[3], Y, Y + c[3] / 2


def study(s, masses, X=None):
    M = Six([np.array(x) for x in s.r["v"]], [np.array(x) for x in s.r["u"]]); w, K, a, m2, F = fields([None, None, None, masses], s.r, M, s.R); d5 = np.abs(w @ s.c.T).max(1) > .5; res = {"string": s.name, "i": s.i}
    n = Counter((int(a[q]), tuple((np.round(K[q, 9:], 2) + 0.).tolist()), s.label(w[q]), None if X is None else round(float(X @ w[q]), 1) + 0., round(float(m2[q]), 2)) for q in range(len(w)) if s.top(w[q]))
    res["masses"] = [[*k, v] for k, v in sorted(n.items(), key=lambda z: z[0][-1])]; res["slopes"] = {}

    def go(name, keep, must=None):
        f, b, o, t, msg = slope(w, m2, F, keep, must); rt = s.R[np.abs(s.R @ w[o].T).max(1) < 1e-6] if len(o) else []
        res["slopes"][name] = {"fields": int(keep.sum()), "slope": f, "bound": b, "on": [[s.label(w[q]), int(a[q]), round(float(m2[q]), 2), None if X is None else round(float(X @ w[q]), 1), round(float(x), 4)] for q, x in zip(o, t, strict=True)], "roots left": "+".join(z for z, _ in factors(rt)) if len(rt) else ""}
        print(s.name, name, json.dumps(res["slopes"][name]), "" if f is not None else msg, flush=True)
    go("all", np.ones(len(w), bool)); go("singlets of SU(5)", ~d5)
    z = np.abs(np.round(w @ s.c.T)[:, [0, 1, 3]]).max(1) == 0; go("SU(3) x SU(2) kept, 10 or 10bar on", z, np.flatnonzero(z & d5))
    if X is not None:
        col, wk, Y, q = generators(s.c, X); c0 = np.abs(w @ col.T).max(1) < 1e-6; em = c0 & (np.abs(w @ q) < 1e-4); sm = em & (np.abs(w @ wk) < 1e-6); nu = sm & d5; res["k_Y"], res["X"] = k_y(X), X.tolist()
        res["scalars that break to the SM"] = [[s.label(w[k]), round(float(X @ w[k])), round(float(m2[k]), 2)] for k in np.flatnonzero(nu)]
        go("neutral under the SM", sm); go("colour and charge kept", em); go("neutral under the SM, a 10 on", sm, np.flatnonzero(nu))
        ix = np.flatnonzero(sm); f, t = least(w[ix], -(nu[ix] & (w[ix] @ X > 0)).astype(float)); o = ix[t > 1e-8]                    # without the F condition
        res["largest share of 10(1), F ignored"] = {"share": -f, "slope": float(m2[o] @ t[t > 1e-8]), "largest F": float(F[np.ix_(o, o)].max())}; print(res["largest share of 10(1), F ignored"])
        hd = c0 & (np.abs(np.abs(w @ wk) - 1) < 1e-6) & (np.abs(np.abs(w @ Y) - .5) < 1e-4); res["doublets"] = [[*k, v] for k, v in Counter((int(a[k]), round(float(m2[k]), 1)) for k in np.flatnonzero(hd)).items()]
        res["F with a neutral 10: 5 of charge -2"] = [[bool(~c0[k]), round(abs(float(q @ w[k])), 2), round(float(F[n, k]), 2)] for n in np.flatnonzero(nu & (w @ X > 0))[:1] for k in np.flatnonzero((np.round(w @ X) == -2) & d5) if F[n, k] > 1e-3]
        P, H = s.P, s.half; x, e = P @ col.T, P @ q
        res["quarks minus antiquarks by half"] = {f"{t} half {b}": int(((np.abs(x - [1, 0]).max(1) < 1e-6) & (np.abs(e - v) < 1e-3) & (H == b)).sum()) - int(((np.abs(x + [1, 0]).max(1) < 1e-6) & (np.abs(e + v) < 1e-3) & (H == b)).sum()) for t, v in (("up", 2 / 3), ("down", -1 / 3)) for b in (0, 1)}
        print({k: res[k] for k in ("k_Y", "scalars that break to the SM", "doublets", "F with a neutral 10: 5 of charge -2", "quarks minus antiquarks by half")})
    return res


if __name__ == "__main__":
    i = json.load(open(sys.argv[3]))["i"]; s = SU5(next(x for x in json.load(open(sys.argv[1]))["rows"] if x["i"] == i)); assert tuple(i) in NAMES
    X = json.load(open(sys.argv[4])).get(s.name) if len(sys.argv) > 4 else min([x for x, _ in charges(s)[0]], key=lambda x: x @ x, default=None); X = None if X is None else np.array(X)
    json.dump(study(s, sys.argv[3], X), open(sys.argv[3] + ".slopes", "w"))
