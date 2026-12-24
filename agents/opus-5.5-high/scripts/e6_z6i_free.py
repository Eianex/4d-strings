"""Neutral flat directions of the 198 spectra of data/e6_z6i_yukawa_orders.json, by charges only
(task z6i-stability).

Scalars of the sectors with k = 0 are those of the N = 1 parent, with its tree-level quartics:
|D|^2 / 2 + |F|^2.  A cubic term of the superpotential needs sum of q, a (mod 6), P and
sum of r = -+(1, 1, 1); it is a necessary condition, the coefficient is not computed.
Free direction: |phi|^2 = w >= 0 on neutral weights with
    * sum w q = 0 in the 14 charges (the anomalous one included), at most one weight for each
      multiplet of the gauge group, so the off-diagonal D-terms vanish too;
    * no cubic term with two of the fields that are on (or one of them twice).
Along it the potential is flat at tree level up to |phi|^4 and the slope is sum w mu.
With no cubic among neutrals, no such slope is negative if and only if some X has
mu_j + q_j.X >= 0 for every j.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT [row ...]
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import e6_z6i_rank as rk
import e6_z6i_scan as sc
import e6_z6i_states as st
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DATA = Path(__file__).parents[1] / "data/e6_z6i_yukawa_orders.json"


def chiral(m, k=0):
    """Scalars with one state of each conjugate pair, k = 0: the chiral ones, r1 + r2 + r3 = -1 or
    1 for all (sum = -1 after conjugation); k = 1: a = 0, 3 with the first r negative, a = 1, 2."""
    s = m.s
    on = (np.round(2 * s["r"][:, 0]) == 0) & (s["k"] == k)
    if k == 0:
        t = s["r"][:, 1:].sum(1)
        assert np.abs(np.abs(t[on]) - 1).max() < 1e-6
        on &= t < 0
    else:
        first = np.array([x[np.flatnonzero(np.abs(x) > 1e-6)[0]] if on[i] else 0
                          for i, x in enumerate(s["r"])])
        on &= np.isin(s["a"], (1, 2)) | (np.isin(s["a"], (0, 3)) & (first < 0))
    return {x: v[on] for x, v in s.items()}


def multiplets(q, roots):
    """Label of the orbit under the reflections of the gauge group."""
    if not len(roots):
        return np.arange(len(q))
    rng = np.random.default_rng(3).normal(size=q.shape[1])
    pos = roots[roots @ rng > 0]
    top = q.copy()
    for _ in range(60):
        for a in pos:
            c = 2 * top @ a / (a @ a)
            top = top - np.where(c < -1e-6, c, 0)[:, None] * a
    return np.unique(np.round(top, 4), axis=0, return_inverse=True)[1].ravel()


def cubics(s, sel):
    """{(i, j, l)}, i <= j <= l in sel: allowed cubic terms of the superpotential."""
    q, r, p, a = s["q"][sel], s["r"][sel][:, 1:], s["P"][sel], s["a"][sel]
    lab = np.round(np.hstack([q, p, r]) * 7200).astype(np.int64)
    w = np.random.default_rng(5).integers(1, 2**30, lab.shape[1])
    h = (np.hstack([q, p, r]) @ w)
    want = -(np.r_[np.zeros(q.shape[1] + 6), 1., 1, 1] @ w)
    o = np.argsort(h)
    out = set()
    for i, j in itertools.combinations_with_replacement(range(len(sel)), 2):
        t = want - h[i] - h[j]
        x, y = np.searchsorted(h[o], [t - 2e3, t + 2e3])
        for n in o[x:y]:
            if n < j or (a[i] + a[j] + a[n]) % 6:
                continue
            e = np.hstack([q, p, r])[[i, j, n]].sum(0)
            if np.abs(e[:-3]).max() < 1e-4 and np.abs(e[-3:] + 1).max() < 1e-4:
                out.add((i, j, int(n)))
    return out


def ray(q, mult, cub, cost=None, least=False):
    """A free direction: w with sum 1, minimal cost, or with the least number of fields."""
    n = len(q)
    ids = np.unique(mult)
    a = [np.hstack([q.T, 0 * q.T])]
    lo, hi = [np.full(q.shape[1], -1e-6)], [np.full(q.shape[1], 1e-6)]
    a.append(np.r_[np.ones(n), np.zeros(n)][None])
    lo.append([1.])
    hi.append([1.])
    a.append(np.hstack([np.eye(n), -np.eye(n)]))
    lo.append(np.full(n, -np.inf))
    hi.append(np.zeros(n))
    one = np.array([mult == i for i in ids], float)
    a.append(np.hstack([0 * one, one]))
    lo.append(np.full(len(ids), -np.inf))
    hi.append(np.ones(len(ids)))
    pairs = {t for c in cub for t in itertools.combinations(c, 2)}
    for i, j in pairs:
        x = np.zeros(2 * n)
        x[n + i] += 1
        x[n + j] += 1
        a.append(x[None])
        lo.append([-np.inf])
        hi.append([1.])
    c = np.r_[np.zeros(n), np.ones(n)] if least else np.r_[np.zeros(n) if cost is None else cost,
                                                          np.zeros(n)]
    r = milp(c, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1),
             constraints=[LinearConstraint(np.vstack(a), np.concatenate(lo), np.concatenate(hi))],
             options={"time_limit": 20})
    if r.x is None:
        return None, r.status
    return np.where(r.x[:n] > 1e-6, r.x[:n], 0), r.status


def triple(q, same, used):
    """Three fields with the same r, opposite total charge and no cubic term between them."""
    n = len(q)
    ok = np.array([(i, i) not in used for i in range(n)])        # phi_i^2 chi gives F = phi_i^2
    for i, j in itertools.combinations(np.flatnonzero(ok).tolist(), 2):
        if same[i, j] and (i, j) not in used:
            on = np.flatnonzero((np.abs(q[i] + q[j] + q).max(1) < 1e-4) & same[i] & ok)
            for k in on[on > j]:
                if (i, k) not in used and (j, k) not in used:
                    x = np.zeros(n)
                    x[[i, j, k]] = 1 / 3
                    return x
    return None


def flat_fields(q):
    """Fields that take part in some direction with sum w q = 0, w >= 0."""
    n, d = q.shape
    c = np.r_[np.zeros(n), -np.ones(n)]                          # w >= t, 0 <= t <= 1, max sum t
    z = np.zeros((d, n))
    for method in ("highs-ds", "highs-ipm"):
        r = linprog(c, A_ub=np.vstack([np.hstack([q.T, z]), np.hstack([-q.T, z]),
                                       np.hstack([-np.eye(n), np.eye(n)])]),
                    b_ub=np.r_[np.full(2 * d, 1e-5), np.zeros(n)],
                    bounds=[(0, 1e4)] * n + [(0, 1)] * n, method=method,
                    options={"time_limit": 20})
        if r.status == 0:
            return r.x[n:] > .5
    raise RuntimeError(r.message)


def study(row):
    m = st.Model(row)
    roots = rk.roots_of(m)
    s = chiral(m)
    mult = multiplets(s["q"], roots)
    out, known = [], set()
    for (a, b, w, f), _ in rk.frames(m, roots):
        y = f - (4 * a + 2 * b) / 3 - w
        q = s["q"]
        sel = np.flatnonzero(np.abs(q @ np.stack([a, b, w, y], 1)).max(1) < 1e-4)
        key = tuple(sel)
        if key in known:
            continue
        known.add(key)
        qs = q[sel]
        cub = cubics(s, sel)
        flat = flat_fields(qs)
        used = {t for e in cub for t in itertools.combinations(e, 2)}
        same = np.abs(s["r"][sel][:, None] - s["r"][sel][None]).max(2) < 1e-6
        opp = [(i, j) for i, j in np.argwhere(np.triu(np.abs(qs[:, None] + qs[None]).max(2) < 1e-4))
               if not {(i, j), (i, i), (j, j)} & used]
        if opp:
            i, j = min(opp, key=lambda t: not same[t])
            x, status = np.zeros(len(sel)), 0
            x[[i, j]] = .5
        else:
            x, status = triple(qs, same, used), 0
            if x is None:
                x, status = ray(qs, mult[sel], cub, least=True)
        c = Counter(int(s["a"][i]) for i in sel)
        d = {"neutral": len(sel), "by sector": dict(sorted(c.items())), "cubics": len(cub),
             "in flat directions": int(flat.sum()), "status": status, "free": x is not None}
        if x is not None:
            on = np.flatnonzero(x)
            d["smallest free"] = [(int(s["a"][sel[i]]), round(float(x[i]), 4)) for i in on]
            d["same r"] = bool(np.abs(s["r"][sel[on]] - s["r"][sel[on[0]]]).max() < 1e-6)
        d["free pairs"] = dict(Counter(f"{s['a'][sel[i]]}{s['a'][sel[j]]}"
                                       + ("" if same[i, j] else " different r") for i, j in opp))
        out.append(d)
    return out


def main(out, rows):
    models = json.loads(DATA.read_text())["models"]
    res, t = {}, time.time()
    for i in rows or range(len(models)):
        good = any(x["pass"] for x in models[i]["readings"])
        res[i] = study({**models[i], "216 h": [round(x) for x in models[i]["216 h"]]})
        print(i, "PASS" if good else "", models[i]["group"], round(time.time() - t), "s",
              flush=True)
        for d in res[i]:
            print("    ", d, flush=True)
        Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    assert sc is not None
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
