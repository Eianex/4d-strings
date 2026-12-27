# ruff: noqa: E501
r"""D-flat sets of a Z2 x Z6-II content that keep the top's H_u massless at every order (z6ii-check).

For H, one of the H_u states with an allowed cubic Q u^c H, a covector y with y.q >= 0 on every vev and
y.(H + L) > 0 for every lepton doublet L forbids all terms H L phi^k. A small integer program picks y and as many
vevs as possible (random weights), then `point` looks for an exact D-flat point on them, the unbroken algebra is
counted and the orders of all pair masses are computed. Light up matrix: random coefficients times EPSV^k.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [CONTENT] [TRIES] [KMAX] [PUSH] [MINIMAL]
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.linalg as sl
import z6ii_check_engine as ze
import z6ii_check_flat as fl
import z6ii_check_top as top
from scipy.optimize import Bounds, LinearConstraint, milp

OUT = Path(__file__).resolve().parents[1] / "data/z6ii_check_higgs.json"
EPSV = .2


def choose(pool, clash, h, ls, t, rng, must, never, push=None):
    """Vevs (indices, clash-free, D-flat on the Cartan) and y protecting h, or None. Variables: y, z in
    {0, 1} (field allowed), x = |phi|^2. `must` are on, `never` off (one Weyl image for the hidden SU(4))."""
    n, e = len(pool), np.eye(len(pool))
    q, g = np.array([s["q"] for s in pool]) / 36, np.array([(h["q"] + x["q"]) / 36 for x in ls])
    big, cap, o = 60., 40., np.zeros
    i, j = np.nonzero(np.triu(clash))
    c = o((len(i), n))
    c[np.arange(len(i)), i] = c[np.arange(len(i)), j] = 1
    a = [np.c_[q, -big * e, o((n, n))], np.c_[g, o((len(g), 2 * n))],
         np.c_[o((14, 14 + n)), q.T], np.c_[o((n, 14)), -cap * e, e], np.c_[o((len(i), 14)), c, 0 * c]]
    lo = [np.full(n, -big), np.full(len(g), .25 if push is None else push), -t / 36, np.full(n, -np.inf), o(len(i))]
    hi = [np.full(n, np.inf), np.full(len(g), np.inf), -t / 36, o(n), np.ones(len(i))]
    if push is not None:                         # y.T <= -push: y itself is broken by the vevs
        a, lo, hi = [*a, np.r_[t / 36, o(2 * n)][None]], [*lo, [-np.inf]], [*hi, [-push]]
    zl, zu, xl = o(n), np.ones(n), o(n)
    zl[must], zu[never], xl[must] = 1, 0, .02
    r = milp(np.r_[o(14), -rng.random(n) - .3, o(n)], integrality=np.r_[o(14), np.ones(n), o(n)],
             bounds=Bounds(np.r_[np.full(14, -8), zl, xl], np.r_[np.full(14, 8), zu, np.full(n, cap)]),
             constraints=LinearConstraint(np.vstack(a), np.concatenate(lo), np.concatenate(hi)),
             options={"time_limit": 25, "mip_rel_gap": .05})
    choose.status = r.status                     # 2: proved infeasible
    if r.x is None:
        return None
    return [k for k in range(n) if r.x[14 + k] > .5], r.x[:14]


def pattern(m, pool, hid):
    """(must, never): the SU(4) fields as in a point of z6ii_check_flat.json that breaks it to SU(2)."""
    from z6ii_check_flat import OUT as FLAT
    big = max((a[3] for a in ze.algebra(m) if set(a[3]) <= hid), key=len)
    good = next(r for r in json.loads(FLAT.read_text())["sets"] if "orders" in r)
    on = {(tuple(v["q"]), v["a"], v["b"], tuple(v["r"])) for v in good["point"]}
    ch = [i for i, s in enumerate(pool)
          if np.abs(np.array(big, float) @ m.gfi @ s["q"]).max() > ze.EPS]
    key = [(tuple(s["q"].tolist()), s["a"], s["b"], tuple(s["r"].tolist())) for s in pool]
    return [i for i in ch if key[i] in on], [i for i in ch if key[i] not in on]


def small(pool, clash, t, rng, must, never):
    """A D-flat clash-free set with few vevs (random costs, exact support from the solver)."""
    n, e, o = len(pool), np.eye(len(pool)), np.zeros
    q = np.array([s["q"] for s in pool]) / 36
    i, j = np.nonzero(np.triu(clash))
    c = o((len(i), n))
    c[np.arange(len(i)), i] = c[np.arange(len(i)), j] = 1
    zl, zu, xl = o(n), np.ones(n), o(n)
    zl[must], zu[never], xl[must] = 1, 0, .02
    force = rng.choice([k for k in range(n) if k not in must and k not in never], 5, replace=False)
    zl[force], xl[force] = 1, .02
    r = milp(np.r_[rng.random(n) + .2, o(n)], integrality=np.r_[np.ones(n), o(n)],
             bounds=Bounds(np.r_[zl, xl], np.r_[zu, np.full(n, 40.)]),
             constraints=LinearConstraint(
                 np.vstack([np.c_[o((14, n)), q.T], np.c_[-40 * e, e], np.c_[c, 0 * c]]),
                 np.concatenate([-t / 36, np.full(n, -np.inf), o(len(i))]),
                 np.concatenate([-t / 36, o(n), np.ones(len(i))])),
             options={"time_limit": 10, "mip_rel_gap": .1})
    return None if r.x is None else [k for k in range(n) if r.x[k] > .5]


def up_matrix(by, mats, cub, rng, kcut):
    """Mass terms up to order kcut, random coefficients x EPSV^k: numbers of massless Q, u, H_u and, for the
    H_u, singular values of the light up matrix from the cubic terms (coefficients of order one)."""
    def mass(n):
        z = np.array(mats[n])
        return np.where(z <= kcut, rng.normal(size=z.shape) * EPSV**np.minimum(z, 50.), 0)
    q, u, h = (sl.null_space(x, rcond=1e-10) for x in (mass("Q").T, mass("u").T, mass("L")))
    c, qs, us, hs = cub
    lam = np.zeros((len(qs), len(us), len(hs)))
    for i, j, k in c:
        lam[i, j, k] = 1.
    return {"light Q, u, H_u": [q.shape[1], u.shape[1], h.shape[1]], "up matrices": [
        np.linalg.svd(q.T @ (lam @ h[:, k]) @ u, compute_uv=False)[:3].round(6).tolist()
        for k in range(h.shape[1])]}


def main(i=3, tries=12, kmax=5, push=.01, minimal=0):
    m = top.load(int(i))
    st = top.states(m)
    cub = top.couplings(m)[:4]
    by = defaultdict(list)
    for s in st:
        by[s["w"]].append(s)
    sing, hid = fl.singlets(m, st)
    pool = [s for q in sorted(sing) for s in sing[q]]
    lab, t = [fl.label(s) for s in pool], np.sum([s["q"] for s in st], axis=0)
    clash = np.array([[lab[a] == lab[b] and tuple((x["q"] - y["q"]).tolist()) in hid
                       for a, x in enumerate(pool)] for b, y in enumerate(pool)])
    must, never = pattern(m, pool, hid)
    print("SU(4) fields on", len(must), "off", len(never))
    ls, hs = by[0, 0, 1, -3], sorted({k for _, _, k in cub[0]})
    print("H_u with a cubic top:", hs, "| singlets", len(pool))
    res = []
    for trial in range(int(minimal)):
        rng = np.random.default_rng(1000 + trial)
        use = small(pool, clash, t, rng, must, never)
        x = use and fl.point([pool[a]["q"] for a in use], t, trial)
        if not x:
            continue
        vevs = [pool[use[a]] for a in x]
        rank = int(np.linalg.matrix_rank(np.array([s["q"] for s in vevs]) / 36, tol=1e-6))
        left = (14 - rank, len(hid) - fl.broken_roots(m, vevs, hid))
        if left != (5, 2):
            print("few vevs", trial, len(vevs), left)
            continue
        od = fl.Orders(m, vevs, int(kmax))
        mats = {n: od.matrix(by[a], by[b]).tolist() for n, (a, b) in fl.PAIRS.items()}
        rec = {"vevs": len(vevs), "algebra left": left,
               "rank by order": {n: fl.ranks(np.array(z), rng) for n, z in mats.items()}}
        lk = [k for k, r in rec["rank by order"]["L"] if r == 9]
        if lk:
            rec["one light H_u up to order"] = max(lk)
            rec |= up_matrix(by, mats, cub, rng, max(lk))
        rec["at order kmax"] = up_matrix(by, mats, cub, rng, int(kmax))
        print("few vevs", trial, rec, flush=True)
        res.append(rec | {"matrices": mats, "point": [
            {"q": s["q"].tolist(), "a": s["a"], "b": s["b"], "r": s["r"].tolist(), "|phi|^2": str(v)}
            for s, v in zip(vevs, x.values(), strict=True)]})
    for trial in range(int(tries)):
        rng = np.random.default_rng(trial)
        k = hs[trial % len(hs)]
        got = choose(pool, clash, cub[3][k], ls, t, rng, must, never,
                     float(push))
        if got is None:
            print(trial, "H", k, "no covector, infeasible proved:", choose.status == 2)
            continue
        use, y = got
        x = fl.point([pool[a]["q"] for a in use], t, trial)
        if x is None:
            print(trial, "H", k, "vevs chosen", len(use), "not D-flat")
            continue
        vevs = [pool[use[a]] for a in x]
        rank = int(np.linalg.matrix_rank(np.array([s["q"] for s in vevs]) / 36, tol=1e-6))
        left = (14 - rank, len(hid) - fl.broken_roots(m, vevs, hid))
        rec = {"H": k, "vevs": len(vevs), "algebra left": left}
        if left[0] <= 5:
            od = fl.Orders(m, vevs, int(kmax))
            mats = {n: od.matrix(by[a], by[b]).tolist() for n, (a, b) in fl.PAIRS.items()}
            rec["rank by order"] = {n: fl.ranks(np.array(z), rng) for n, z in mats.items()}
            rec |= up_matrix(by, mats, cub, rng, int(kmax))
            print(trial, rec, flush=True)
            rec |= {"covector": y.round(9).tolist(), "matrices": mats, "point": [
                {"q": s["q"].tolist(), "a": s["a"], "b": s["b"], "r": s["r"].tolist(),
                 "|phi|^2": str(v)} for s, v in zip(vevs, x.values(), strict=True)]}
            res.append(rec)
        else:
            print(trial, rec, flush=True)
    OUT.write_text(json.dumps({"content": int(i), "sets": res}), encoding="utf8")


if __name__ == "__main__":
    ze.np.set_printoptions(linewidth=140)
    main(*sys.argv[1:])
