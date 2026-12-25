# ruff: noqa: E501
"""Can F = 0 and D = 0 hold together inside a symmetry? Integer programme on the supports of the vevs (a2cubed-alist-walk).

Unknown: which invariant fields are on and their |v|^2. D = 0 with the Fayet-Iliopoulos term for the Cartan charges. An F equation with exactly one term on cannot
vanish, so every term that is on needs a second one in the same equation, among all terms of W up to degree K. Several components of one multiplet may be on
if every off-diagonal hidden D term has no pair or at least two pairs on, so `infeasible` is a proof for W cut at any degree up to K ... with that cut; `feasible` is only a start.
`strict`: no equation has any term on (F = 0 term by term) up to degree K, one component per multiplet.
`masses`: the pairs left without a mass term of at most that many vevs are minimised, with the H_u of the top left out; the lower bound is a proof for these conditions.
`late`: {pair: k}, no mass from terms with at most k vevs; `nu`: every N with a coupling L H_u N of at most nu vevs, H_u of the top, has a mass or the coupling is off.
Supports with random weights serve as starts of the walk. Every U(1) must be broken. Table: a2cubed_alist_walk.py table. Run: python FILE TABLE.pkl [SECONDS]
"""

import pickle
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def equations(d, k):
    """{field: set of supports of the other legs} for W up to degree k."""
    dg = (d["pos"] < d["n"]).sum(1)
    out = {}
    for r in d["pos"][(d["ten"] == d["names"].index("W")) & (dg <= k)].tolist():
        r = [a for a in r if a < d["n"]]
        for i in range(len(r)):
            out.setdefault(r[i], {}).setdefault(tuple(sorted(r[:i] + r[i + 1:])), frozenset(r[:i] + r[i + 1:]))
    return out


def solve(d, k, strict=False, seconds=60, rng=None, big=4.0, low=1e-4, terms=0.0, single=True, cuts=(), masses=0, weights=None, late=None, nu=0):
    """(status, fields on, |v|^2). big: largest |v|^2; status 2 = infeasible."""
    n, s = d["n"], np.abs(d["xi"]).max()
    r, c, v, lo, hi = [], [], [], [], []

    def add(t, a, b):
        for j, x in t:
            r.append(len(lo))
            c.append(j)
            v.append(x)
        lo.append(a)
        hi.append(b)
    for q, x in zip(d["Q"].T, d["xi"], strict=True):
        add([(n + i, float(z)) for i, z in enumerate(q) if abs(z) > 1e-12], x / s, x / s)
    for i in range(n):
        add([(n + i, 1), (i, -big / s)], -np.inf, 0)
        add([(n + i, 1), (i, -low / s)], 0, np.inf)
        add([(n + i, 1), (2 * n, -1)], -np.inf, 0)
    m, nv = {}, 2 * n + 1
    if single:
        for i, key in enumerate(d["keys"]):
            m.setdefault(key[0], []).append(i)
        for z in m.values():
            if len(z) > 1:
                add([(i, 1) for i in z], 0, 1)
    eq = equations(d, k)
    if strict:
        for b in {b for e in eq.values() for b in e.values()}:
            add([(i, 1) for i in b], 0, len(b) - 1)
    else:
        z = {}
        for e in eq.values():
            for b in e.values():
                if b not in z:
                    z[b] = nv
                    nv += 1
                    add([(i, 1) for i in b] + [(z[b], -1)], -np.inf, len(b) - 1)                     # all legs on: the term is on
                    for i in b:
                        add([(z[b], 1), (i, -1)], -np.inf, 0)
        for e in eq.values():
            t = list(e.values())
            for b in t:
                add([(z[b], 1)] + [(z[o], -1) for o in t if o is not b], -np.inf, sum(o == b for o in t) - 1.0)
    dg = (d["pos"] < n).sum(1)
    for t, o in (late or {}).items():                                    # this pair gets no mass from terms with at most o vevs
        for q in {frozenset(a for a in b if a < n) for b in d["pos"][(d["ten"] == d["names"].index("M" + t)) & (dg <= o)].tolist()}:
            add([(i, 1) for i in q], 0, len(q) - 1)
    for b in cuts:
        add([(i, 1) for i in b], 1, np.inf)
    if not single:                                                       # an off-diagonal hidden D term with one pair on cannot vanish either
        for o, _ in d["ops"]:
            y = []
            for j, i in zip(*np.nonzero(o), strict=True):
                y.append(nv)
                add([(int(i), 1), (int(j), 1), (nv, -1)], -np.inf, 1)
                add([(nv, 1), (int(i), -1)], -np.inf, 0)
                add([(nv, 1), (int(j), -1)], -np.inf, 0)
                nv += 1
            for x in y:
                add([(x, 1)] + [(q, -1) for q in y if q != x], -np.inf, 0)
    nw, slack = nv, {}
    if masses:                                                           # a matching of the pairs whose entries have a term on with at most `masses` vevs
        zz, want = {}, {}
        if nu:                                                           # N with L H_u N at most nu vevs, for the H_u of the top
            for q in np.flatnonzero((d["ten"] == d["names"].index("yn")) & (dg <= nu)):
                _, h, j = np.unravel_index(int(d["ent"][q]), d["shape"]["yn"])
                if h == d["cubic"][0]:
                    want.setdefault(int(j), set()).add(frozenset(a for a in d["pos"][q].tolist() if a < n))
        for t in [*d["kinds"], *(["N"] if want else [])]:
            nr, nc = d["shape"]["M" + t]
            sup = {}
            for q in np.flatnonzero((d["ten"] == d["names"].index("M" + t)) & (dg <= masses)):
                e = divmod(int(d["ent"][q]), nc)
                if t == "N" and e[1] not in want:
                    continue
                sup.setdefault(e, set()).add(frozenset(a for a in d["pos"][q].tolist() if a < n))
            if t == "L":                                                 # the H_u of the top stays light
                rows = np.flatnonzero(np.array(d["rows"]["L"]) == d["phase"]["Hu"])
                sup = {e: b for e, b in sup.items() if e[0] != rows[d["cubic"][0]]}
            need = min(nr, nc) - (t == "L") - (len(d["vec"]) if t == "e" else 0)
            line, xs = {}, []
            for e, b in sup.items():
                b = [o for o in b if not any(q < o for q in b)]
                x = nv
                nv += 1
                xs.append(x)
                ch = []
                for o in b:
                    if len(o) == 1:
                        ch.append(next(iter(o)))
                        continue
                    if o not in zz:
                        zz[o] = nv
                        nv += 1
                        for i in o:
                            add([(zz[o], 1), (i, -1)], -np.inf, 0)
                    ch.append(zz[o])
                add([(x, -1)] + [(y, 1) for y in ch], 0, np.inf)
                line.setdefault(("r", e[0]), []).append(x)
                line.setdefault(("c", e[1]), []).append(x)
            for q in line.values():
                add([(x, 1) for x in q], 0, 1)
            slack[t] = nv
            nv += 1
            if t == "N":                                                 # each of these N has a mass or its coupling is off
                for j, z in want.items():
                    for o in z:
                        add([(i, 1) for i in o] + [(x, -1) for x in line.get(("c", j), [])] + [(slack[t], -1)], -np.inf, len(o) - 1)
                continue
            add([(slack[t], 1)] + [(x, 1) for x in xs], need, np.inf)
    a = coo_matrix((v, (r, c)), shape=(len(lo), nv)).tocsr()
    w = np.zeros(nv)
    w[2 * n] = 1 if rng is None else rng.choice([0.1, 0.3, 1])
    if rng is not None:
        w[:n] = (rng.random(n) - rng.random()) * rng.choice([0.1, 0.3, 1])
        w[2 * n + 1:nw] = terms
    for t, x in slack.items():
        w[x] = (weights or {}).get(t, 10)
    up = np.r_[np.ones(n), np.full(n + 1, big / s), np.ones(nv - 2 * n - 1)]
    up[list(slack.values())] = 20
    o = milp(w, integrality=np.r_[np.ones(n), np.zeros(nv - n)], bounds=Bounds(np.zeros(nv), up), constraints=LinearConstraint(a, lo, hi), options={"time_limit": seconds, "mip_rel_gap": 0.02})
    if o.x is None:
        return o.status, None, None
    if slack:
        d["last"] = {t: round(float(o.x[x]), 2) for t, x in slack.items()}, round(float(o.mip_dual_bound), 2), round(float(o.fun), 2)
    return o.status, [i for i in range(n) if o.x[i] > 0.5], np.maximum(o.x[n: 2 * n], 0) * s


def whole(d, k, strict=False, seconds=60, tries=40, cuts=None, **more):
    """The same with every U(1) broken: a set that leaves one is cut (some field with that charge must be on). (status, on, |v|^2, cuts)."""
    cuts = [] if cuts is None else cuts
    r = d["Q"].shape[1]
    s, on, y = 0, None, None
    for _ in range(tries):
        s, on, y = solve(d, k, strict, seconds, cuts=cuts, **more)
        if on is None:
            break
        u, z, _ = np.linalg.svd(d["Q"][on].T)
        left = r - int((z > 1e-7).sum())
        if not left:
            break
        cuts.append([i for i in range(d["n"]) if np.abs(d["Q"][i] @ u[:, -left:]).max() > 1e-7])
    else:
        return 1, None, None, cuts
    return s, on, y, cuts


def report(d, seconds=60, ks=(3, 5, 6, 8)):
    out = {}
    for strict in (True, False):
        for k in ks:
            t0 = time.time()
            s, on, y, _ = whole(d, k, strict, seconds)
            out[f"{'term by term' if strict else 'two terms or none'}, degree {k}"] = {"status": s, "fields": on and len(on), "largest vev": None if y is None else round(float(np.sqrt(y.max())), 3), "rank": None if on is None else int(np.linalg.matrix_rank(d["Q"][on], 1e-7)), "s": round(time.time() - t0, 1)}
    return out


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as h:
        for name, q in report(pickle.load(h), float(sys.argv[2]) if len(sys.argv) > 2 else 60).items():
            print(name, q, flush=True)
