# ruff: noqa: E501
r"""How far up in degree the Z4^R of M6 (E16B8B00F3E2) has F = 0 on a D-flat support with every pair and the three Yukawa matrices allowed (task relations-2).

search   the complete tree of z4r_e16b_all.py with W cut at K vevs (real terms, exact zeros of degree 3 and 4, zeros of the picture rule to ten vevs; terms above K up to TOP by integer programs), masses at any order (KM = 0) or with at most KM vevs
look     for the surviving sets: first real term of every other equation of phase 2, orders of masses and Yukawas
Run: python FILE search PHASES.pkl GAMMAS.pkl INDEX COUPLINGS.json ZEROS.json ENUM K OUT.pkl [SECONDS] [EXCESS] [KM] [TOP]
     python FILE look PHASES.pkl GAMMAS.pkl INDEX OUT.pkl KM
"""

import json
import pickle
import sys

import e16b_couplings_count as ec
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
import z4r_e16b_all as za
import z4r_e16b_count as zc
import z4r_e16b_sets as zs
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from z4r_e16b_gamma import load

zc.CAP = 2500
BOUND = 200.0


def search(phases, gam, index, coup, zeros, exe, K, out, seconds="600", limit="0", KM="0", top=None):
    if coup != "-":                                                        # "-" for content 10: no coefficient is known, every term by the rules
        ec.Exact.c3, ec.Exact.lam = ec.couplings(coup)
        ec.Exact.zeros = frozenset((x, tuple(sorted(m))) for g in json.load(open(zeros))["gammas"] for x, m in g["zeros"])
        za.Terms = ec.Exact
    za.AllOrders = ec.patched_allorders(int(K) + 1)
    za.main(phases, gam, "clean", index, K, KM, top or K, exe, out, seconds, limit)


def lowest(st, tensor, ids, idx, top):
    """Real monomial of lowest degree in the vevs IDX that multiplies the fields IDS in W (charges, sectors, H-momentum, right momentum, half turn, N rule): (degree, {field: power}) or None."""
    full, n = st.full, len(idx)
    t = np.array(pf.W) - sum(full.lab[i] for i in ids)
    if not (pf.inside(full.group(idx), t) and pf.lp(full.cone(idx), t)):
        return None
    c = np.array([*(full.lab[i] for i in idx), *(-p for p in full.pic), *full.rel], float).T
    nc = c.shape[1]
    free = len(full.rel)
    rows, lo, hi = [c, np.array([[1.0] * n + [0.0] * (nc - n)])], [*t, max(0, 3 - len(ids))], [*t, top]
    tw = sum(st.fl.f[i].n[0] % 2 for i in ids)
    if tw < 2:                                                             # two twist fields: then the N rule is empty
        rows.append(np.array([[float(k < n and st.fl.f[idx[k]].n[0] % 2) for k in range(nc)]]))
        lo, hi = [*lo, 2 - tw], [*hi, np.inf]
    for x in ids:
        if x in tensor and len(ids) == 1:
            rows.append(np.array([[float(k < n and idx[k] in tensor[x]) for k in range(nc)]]))
            lo, hi = [*lo, 2], [*hi, np.inf]
    r = milp(np.array([1.0] * n + [0.0] * (nc - n)), constraints=LinearConstraint(np.vstack(rows), lo, hi), integrality=np.ones(nc),
             bounds=Bounds(np.array([0.0] * (nc - free) + [-BOUND] * free), np.full(nc, BOUND)), options={"time_limit": 60})
    if r.x is None:
        return ("undecided", {}) if r.status == 1 else None
    k = np.round(r.x).astype(int)
    assert np.array_equal(c.astype(int) @ k, t)
    return int(k[:n].sum()), {idx[i]: int(k[i]) for i in range(n) if k[i]}


def look(phases, gam, index, res, KM, top="60"):
    d, fl, act = load(phases)
    st = pf.Study(act, pv.Labels(act))
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"][int(index)]
    T, M, rec = zc.Terms(d, fl), zc.Mass(st, g["y"]), []
    for r in pickle.load(open(res, "rb"))["good"]:
        S = r["on"]
        first = {x: lowest(st, T.tensor, [x], S, float(top)) for x in g["X"] if x not in r["active"]}
        od = zs.Orders(T, M, S, int(KM))
        t = od.table(range(len(S)))
        memo, full = {}, st.full
        for name, ent, want in [*M.blocks, *((n, e, 3) for n, h in M.yuk.items() for e in h)]:
            if t[name][0] < want:                                          # entries above KM: lowest degree one by one (same labels, same answer)
                c = np.full((len(ent), len(ent[0])), 100.0)
                for i, row in enumerate(ent):
                    for j, e in enumerate(row):
                        o = od.order(e, (1 << len(S)) - 1)
                        if o is None:
                            key = tuple((np.array(pf.W) - sum(full.lab[z] for z in e)).tolist()), sum(st.fl.f[z].n[0] % 2 for z in e)
                            if key not in memo:
                                memo[key] = lowest(st, T.tensor, list(e), S, float(top))
                            o = memo[key][0] if memo[key] else None
                        c[i, j] = 100 if o is None else 99 if o == "undecided" else o
                a, b = linear_sum_assignment(c)
                x = sorted(int(v) for v in c[a, b] if v < 100)[:want]
                if (len(x), -sum(x)) > (t[name][0], -sum(t[name][2])):
                    t[name] = len(x), want, x
        print(len(S), S, "active", len(r["active"]), "excess", r["excess"], "| lowest degree of the other equations", {x: v and v[0] for x, v in first.items()}, "| masses", t, flush=True)
        rec.append({"on": S, "active": r["active"], "others": first, "masses": t})
    pickle.dump(rec, open(res + ".look", "wb"))


if __name__ == "__main__":
    {"search": search, "look": look}[sys.argv[1]](*sys.argv[2:])
