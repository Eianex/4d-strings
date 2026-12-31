# ruff: noqa: E501
"""core-pair62: can the pair of doublets of M62 (8F71D8187AE6) without mass product to eight fields get one beyond?  (report core-pair62.md, R15820 to R15839)

Point: the repaired one of core_pairtest.json (34 values, 23.0 off, eight stored solutions).  Nothing is solved, moved or drawn.
charges : exact question "is there an integer non-negative solution" for each H x L of the block, shortest one with charges alone and with the linear part of all rules
list K  : every product of the block with up to K values by the full rules (e62f_set_rules.Content), with the mass it gives to the pair on its own at the eight points (coefficient 1);
          the same values with the light Higgs block, with Q Q Q L and u u d e, and alone; -> WORK/pair62.pkl
groups  : which of those products have a partner of equal size, so that they may cancel
rule S  : exact zero rule (generic_count_zeros.Rule) on the products with at most two twist fields, S seconds each, "| clock" = no zero found in that time; a second argument starts from the longest; needs WORK/M62.f.pkl
WORK = scratch folder with 8F71D8187AE6.pkl (allorders_labels.py 8F71D8187AE6 OUT, full checkout) and M62.f.pkl (real_w.py fields 8F71D8187AE6 OUT);  DATA = folder with core_pairtest.json
Run: WORK=... DATA=... PYTHONPATH=../../../src:. python core_pair62.py <command>     (seconds)
"""
import copy
import itertools
import json
import os
import pickle
import sys
from pathlib import Path

import core_m62 as C
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

Z = json.loads((Path(os.environ.get("DATA", Path(__file__).resolve().parents[1] / "data")) / "core_pairtest.json").read_text())["repaired"]
F, MS = 1.12 * 2.235260532105804, 1.12 * 1.217e18            # g_st Lambda per further field, mass unit of the line in GeV
ROW, COL = ["22.0", "64.0"], ["67.0", "81.0", "86.0", "87.0", "96.0"]
SHORT = {(0, 2): ("1.1", "117.0", "120.0"), (1, 2): ("28.1", "120.0")}
L = C.Lister("8F71D8187AE6")
c = L.c
AT = {n: i for i, n in enumerate(c.name)}
ON = sorted(AT[n] for n in Z["on"])
X = [{a: np.exp(float(p["log values, phases"][i]) + 1j * float(p["log values, phases"][len(Z["on"]) + i])) for i, a in enumerate(Z["on"])} for p in Z["points"]]


def shortest(f, full):
    """fewest values n_a >= 0 with sum n_a q_a = -q(f); FULL adds sectors, the three planes and the right-moving roots (linear part of the rules)"""
    n, ur = len(ON), int(c.d["UR"])
    N, rows, lo, hi = n + 12, [], [], []

    def add(low, high, on=None, **k):
        r = np.zeros(N)
        b = 0
        if on is not None:
            r[:n], b = on[ON], -float(on[f].sum())
        for i, v in k.items():
            r[n + int(i[1:])] = v
        rows.append(r), lo.append(low + b), hi.append(high + b)

    for i in range(c.p.shape[1]):
        add(0, 0, c.p[:, i])
    if full:                                   # v0 v1 v2 = m, v3 v4 sectors, v5 v6 = n1 - n3, n2 - n3, v7 = n3 / 3, v8 v9 and v10 v11 the first two planes
        for i in range(3):
            add(-6, -6, c.r[:, i], **{f"v{i}": 6})
        add(0, 0, c.g[:, 0], v3=-6), add(0, 0, c.g[:, 1], v4=-3)
        add(0, 0, c.pr[:, 4], v5=ur), add(0, 0, c.pr[:, 5], v6=ur)
        add(0, 0, v2=1, v5=-1, v6=-1, v7=-3), add(0, np.inf, v5=1, v7=1), add(0, np.inf, v6=1, v7=1)
        for i in (0, 1):
            add(0, 0, c.pr[:, 2 * i] + c.pr[:, 2 * i + 1], **{f"v{8 + i}": -ur})
            add(0, 0, **{f"v{i}": 1, f"v{8 + i}": -1, f"v{10 + i}": -3}), add(0, np.inf, **{f"v{i}": 1, f"v{10 + i}": -1})
    low, up = np.zeros(N), np.full(N, np.inf)
    low[[n + i for i in (3, 4, 5, 6, 8, 9)]] = -np.inf
    if not full:
        low[n:] = up[n:] = 0
    o = milp(np.r_[np.ones(n), np.zeros(12)], constraints=LinearConstraint(np.array(rows), lo, hi), bounds=Bounds(low, up), integrality=np.ones(N), options={"time_limit": 60})
    if o.x is None:
        return o.message[:60]
    x = np.rint(o.x[:n]).astype(int)
    assert not (c.p[f].sum(0) + x @ c.p[ON]).any()             # whole numbers
    return int(x.sum()), " ".join(c.name[j] + (f"^{k}" if k > 1 else "") for j, k in zip(ON, x, strict=True) if k)


def charges():
    print("rank of the charges of the 34 values", np.linalg.matrix_rank(c.p[ON].astype(float)), "| of all neutral fields", np.linalg.matrix_rank(c.p[L.neu].astype(float)))
    for h, d in itertools.product(ROW, COL):
        f = [AT[h], AT[d]]
        o = linprog(np.ones(len(ON)), A_eq=c.p[ON].T.astype(float), b_eq=-c.p[f].sum(0).astype(float), bounds=(0, None))
        print(h, d, "| real solution", "yes" if o.status == 0 else "NO", "| shortest, charges:", shortest(f, False), "| shortest, linear part of all rules:", shortest(f, True), flush=True)


def size(w, x):
    return np.prod([x[a] for a in w]) * F**(len(w) - 1) * MS


def alone(i, j, w):
    """mass of the light pair at the eight points if W is the only new product of the 2 x 5 block"""
    out = []
    for x in X:
        M = np.zeros((2, 5), complex)
        for k, v in SHORT.items():
            M[k] = size(v, x)
        M[i, j] += size(w, x)
        out.append(float(np.linalg.svd(M, compute_uv=False)[-1]))
    return out


def products(K):
    e = copy.copy(L)
    e.neu, e.h, e.tab, e.memo = np.array(ON), c.h[ON], {}, {}
    ph = c.d["chars"][72]["field"]
    even = list(itertools.product([j for j in L.T["H"] if ph[j] == 0], [j for j in L.T["L"] if ph[j] == 0]))
    out = []
    for k in range(int(K) + 1):
        for (i, h), (j, d) in itertools.product(enumerate(ROW), enumerate(COL)):
            for r in e.rows([AT[h], AT[d]], k):
                w = tuple(c.name[ON[a]] for a in r)
                y = [ON[a] for a in r]
                if d == "86.0":                                # raises no rank: the column that already has products
                    out.append((k, h, d, w, None))
                    if k < 4:
                        print(k, h, d, " ".join(w), "GeV", " ".join(f"{abs(size(w, x)):.0e}" for x in X))
                    continue
                q = c.p[y].sum(0)
                quark = [f for f in itertools.product(itertools.combinations_with_replacement(L.T["Q"], 3), L.T["L"]) if not (c.p[[*f[0], f[1]]].sum(0) + q).any()]
                quark += [f for f in itertools.product(itertools.combinations_with_replacement(L.T["u"], 2), L.T["d"], L.T["e"]) if not (c.p[[*f[0], *f[1:]]].sum(0) + q).any()]
                tw = int((c.g[[AT[h], AT[d], *y], 0] % 2).sum())
                m = alone(i, j, w)
                out.append((k, h, d, w, m))
                print(k, h, d, " ".join(w), "| twist fields", tw, "| GeV", " ".join(f"{v:.0e}" for v in m), "| same values with the light Higgs block", sum(L.ok([*f, *y]) for f in even), "with QQQL or uude", len(quark), "alone in W", int(L.ok(y)), flush=True)
    pickle.dump(out, open(C.WORK / "pair62.pkl", "wb"))
    for k in range(9, int(K) + 1):
        m = np.array([v[4] for v in out if v[0] <= k and v[4]])
        print("largest single product to", k, "values, GeV at the eight points:", " ".join(f"{v:.0e}" for v in m.max(0)) if len(m) else None)


def groups():
    """products that are equal, up to a sign or a 2, once the short F equations hold: they add up or cancel, and the signs of their coefficients are not known"""
    g = {}
    for k, h, d, w, m in pickle.loads((C.WORK / "pair62.pkl").read_bytes()):
        if m:
            v = np.array([np.prod([x[a] for a in w]) for x in X])
            for q in g:
                u = v / g[q][0][1]
                if q[:3] == (k, h, d) and np.allclose(abs(u), abs(u[0]), rtol=.1):
                    g[q].append((w, v, m))
                    break
            else:
                g[k, h, d, w] = [(w, v, m)]
    for q, v in g.items():
        u = np.array([x[1] / v[0][1] for x in v])
        print(*q[:3], "|", " + ".join(" ".join(x[0]) for x in v), "| ratios", [float(np.round(t, 1)) for t in u.real.mean(1)], "spread over the points", f"{abs(u - u.mean(1)[:, None]).max():.0e}")
    print("products without partner, GeV at the eight points:", " ".join(f"{t:.0e}" for t in np.max([v[0][2] for v in g.values() if len(v) == 1], 0)))


def rule(secs, back=""):
    from generic_count_zeros import Rule
    R = Rule(str(C.WORK / "M62.f.pkl"), str(C.WORK / "pair62.zc.json"))
    f0 = R.symmetric
    R.symmetric = lambda ids, _=0: f0(ids, float(secs))
    for k, h, d, w, m in pickle.loads((C.WORK / "pair62.pkl").read_bytes())[::-1 if back else 1]:
        if m is None:
            continue
        rest = [tuple(c.q[AT[a]].tolist()) for a in w]
        goal = tuple((-np.sum(rest, 0)).tolist())
        legs = [(a, b) for a in c.legs[AT[h]] for b in c.legs[AT[d]] if tuple(np.add(a, b).tolist()) == goal]
        cut = R.cut
        got = [R([*leg, *rest]) for leg in legs[:1]]
        print(k, h, d, " ".join(w), "|", got, "| clock" if R.cut > cut else "", flush=True)
        R.save()


if __name__ == "__main__":
    {"charges": charges, "list": products, "groups": groups, "rule": rule}[sys.argv[1]](*sys.argv[2:])
