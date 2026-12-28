# ruff: noqa: E501, E741
r"""Filters for the strings with fractional charges bound to a hidden group H  (task nosusy-confine).

Order fixed before the run: families (H-neutral states) and vector-like matter under SM x H; H confines above 1 TeV; three families in one half; forces.
Forces: one loop, 1/a3 = 1/a2 = 1/a_H = x, 1/aY = k_Y x at M_s = 5.27e17 g GeV; pairs neutral under H free between 1 TeV and M_s, pairs charged under H between Lambda_H and M_s,
Lambda_H above 1 TeV and fixed by its own running with the same masses (a linear programme for each x).
Run: python FILE LATTICE SCAN.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_forces import MZ, SM, A, beta
from nosusy_e6_parity import light, nets
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from scipy.optimize import linprog

FAMC = {(3, 2, .1667): 3, (-3, 1, -.6667): 3, (-3, 1, .3333): 3, (1, 2, -.5): 3, (1, 1, 1.): 3}


def dual_coxeter(n):
    k = int(n[1:])
    return {"A": k + 1, "D": 2 * k - 2}.get(n[0]) or {6: 12, 7: 18, 8: 30}[k]


def unpaired(p, blocks, Y):
    """Weights without mirror inside one half (mask): they have no mass term before H condenses."""
    lab = np.round(np.hstack([p @ np.vstack(blocks).T, (p @ Y)[:, None]]), 3) + 0.
    n, used, out = Counter(map(tuple, lab.tolist())), Counter(), np.zeros(len(p), bool)
    for i, k in enumerate(map(tuple, lab.tolist())):
        used[k] += 1
        out[i] = used[k] > n.get(tuple(-z + 0. for z in k), 0)
    return out


def bound(p, c, a, Y, H):
    """Matter charged under H: {(SM species, factors of H it feels): [Dirac pairs, index under each factor]}; H = [simple roots]."""
    tri, wk, y = np.round(p @ (c[0] + 2 * c[1])).astype(int) % 3, np.abs(np.round(p @ a[0])).astype(int), p @ Y
    y = np.where(tri == 2, -y, np.where(tri == 0, np.abs(y), y))
    feel = np.stack([np.abs(p @ s.T).max(1) > .5 for s in H], 1)
    T = np.stack([(p @ s[0])**2 / 4 for s in H], 1)                          # J3^2: index 1/2 for a doublet
    out = {}
    for t, w, h, f, i in zip(tri, wk, np.round(y, 4) + 0., feel, T, strict=True):
        k = (3 if t else 1, int(w) + 1, float(h)), tuple(bool(z) for z in f)
        e = out.setdefault(k, [0, np.zeros(len(H))])
        e[0] += 1 / (2 * k[0][0] * k[0][1])
        e[1] = e[1] + i
    return out


def content(p, c, a, Y):
    x, y, q = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int), np.round(p @ Y, 4)
    n = Counter()
    for u, z, h in zip(x.tolist(), y.tolist(), q.tolist(), strict=True):
        k = {(1, 0): 3, (0, 1): -3, (0, 0): 1}.get(tuple(u))
        if k and z >= 0:
            n[k, z + 1, h + 0.] += 1
    assert sum(abs(k[0]) * k[1] * m for k, m in n.items()) == len(p)
    return n


def pairs(n, fam):
    r = Counter(n)
    r.subtract(fam)
    out = Counter()
    for (c, w, y), m in r.items():
        o = r.get((-c if c != 1 else 1, w, -y + 0.), 0)
        assert m >= 0 and m == o, (c, w, y, m, o)
        if c == 3 or (c == 1 and y > 0):
            out[c, w, y] += m
        elif c == 1 and y == 0 and w == 2:
            out[c, w, y] += m / 2
    return {k: v for k, v in out.items() if v}


def forces(neu, chg, h, kY, xs=None, tev=1e3, held=None):
    """Smallest gap of the three forces.  Unknowns: ln(M_s / m) of each species, and t_f = ln(M_s / Lambda_f) of each factor of H (dual Coxeter number h_f), with
    2 pi x = 11/3 h_f t_f - 2/3 sum_i T_f,i l_i, l_i <= t_f if i feels f, everything above 1 TeV.
    held: the same table for matter that only H can make massive: l_i = t_f of the first of its factors to confine (every choice of that factor is tried).  Returns (gap, x, [Lambda_f])."""
    held = held or {}
    n, m, F = len(neu), len(chg) + len(held), len(h)
    kc = list(chg.items()) + list(held.items())
    opts = [[]]
    for i, (k, _) in enumerate(held.items()):
        opts = [[*o, (n + len(chg) + i, n + m + f)] for o in opts for f in range(F) if k[1][f]]
    B = np.array([v * beta(k) for k, v in neu.items()] + [e[0] * beta(k[0]) for k, e in kc]).reshape(-1, 3) / (2 * np.pi)
    M = np.hstack([B.T, np.zeros((3, F)), np.ones((3, 1))])                # columns: l neutral, l charged, t, gap
    G = np.zeros((F, n + m + F + 1))
    for f in range(F):
        G[f, n:n + m] = [-2 / 3 * e[1][f] for _, e in kc]
        G[f, n + m + f] = 11 / 3 * h[f]
    R = []
    for i, (k, _) in enumerate(kc):
        for f in range(F):
            if k[1][f]:
                r = np.zeros(n + m + F + 1)
                r[n + i], r[n + m + f] = 1, -1
                R.append(r)
    R = np.array(R).reshape(-1, n + m + F + 1)
    best = (99., 0., [])
    for x in np.arange(2., 50, .5) if xs is None else xs:
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        need = A - SM / (2 * np.pi) * np.log(Ms / MZ) - np.array([1, 1, kY]) * x
        lo = M.copy()
        lo[:, -1] = -1
        hi = -M
        hi[:, -1] = -1
        for o in opts:
            E = np.zeros((len(o), n + m + F + 1))
            for q, (i, f) in enumerate(o):
                E[q, i], E[q, f] = 1, -1
            r = linprog(np.r_[np.zeros(n + m + F), 1], A_ub=np.vstack([lo, hi, R]), b_ub=np.r_[need, -need, np.zeros(len(R))], A_eq=np.vstack([G, E]) if F else None, b_eq=np.r_[np.full(F, 2 * np.pi * x), np.zeros(len(o))] if F else None,
                        bounds=[(0, np.log(Ms / tev))] * (n + m + F) + [(0, None)], method="highs")
            if r.status:
                continue
            best = min(best, (round(float(r.fun), 3), float(x), [float(f"{z:.3g}") for z in Ms * np.exp(-r.x[n + m:n + m + F])]))
    return best


if __name__ == "__main__":
    L = Left(sys.argv[1])
    data = json.loads(open(sys.argv[2]).read())
    st = {}

    def add(k, o):
        st.setdefault(k, set()).add(tuple(o["V"]))
    kY, kall, out = {}, Counter(), []
    for o in data:
        sols = [(r, e) for r in o["sm"] for e in r["sol"] if e["H"]]
        if any(r["nQ"] == 3 for r in o["sm"]):
            add("0 index three", o)
        for r in o["sm"]:
            for k, H, v in r["frac"] or []:
                kall[k, "+".join(H)] += v
        for _, e in sols:
            if e["H"] and e["fractional"]:
                add("1 families, H charged states included", o)
                if not e["chiral SMxH"]:
                    add("2 vector-like under SM x H", o)
        sols = [(r, e) for r, e in sols if e["fractional"] and not e["chiral SMxH"]]
        if not sols or o["tachyons"]:
            continue
        add("3 no tachyon", o)
        s = states(L, o["V"], ("gauge", "fermion"))
        al, p, h = algebra(s["gauge"]), s["fermion"][1], s["fermion"][0][:, 1]
        for r, e in sols:
            c, a, Y = al[r["c"]][1], al[r["w"]][1], np.array(e["Y"])
            c, _ = orient(p, c, a)
            neu = np.ones(len(p), bool)
            for f in e["H"]:
                neu &= np.abs(p @ al[f][1].T).max(1) < .5
            sH = [al[f][1] for f in e["H"]]
            un = np.zeros(len(p), bool)
            for t in (0, 1):
                k = ~neu & (h == t)
                un[k] = unpaired(p[k], [c, a, *sH], Y)
            N, C, U = pairs(content(p[neu], c, a, Y), FAMC), bound(p[~neu & ~un], c, a, Y, sH), bound(p[un], c, a, Y, sH)
            n0, n1 = nets(p[neu & (h == 0)], c, a, Y), nets(p[neu & (h == 1)], c, a, Y)
            half = tuple("".join(sorted({(3, 2, .167): "Q", (3, 1, .667): "u", (3, 1, -.333): "d", (1, 2, .5): "L", (1, 1, 1.): "e"}.get(k, "*") for k in n)) for n in (n0, n1))
            out.append({"V": o["V"], "algebra": o["algebra"], "c": r["c"], "w": r["w"], "HN": "+".join(o["algebra"][f] for f in e["H"]), **{k: e[k] for k in ("H", "node", "kY", "kY2", "z2", "Y", "charged", "fractional")},
                        "b (gauge; with matter held massless)": [[round(11 / 3 * dual_coxeter(o["algebra"][f]), 1), round(11 / 3 * dual_coxeter(o["algebra"][f]) - 2 / 3 * sum(v[1][i] for v in U.values()), 1)] for i, f in enumerate(e["H"])], "halves": half, "extra": light(n0, n1), "neutral pairs": [[*k, v] for k, v in N.items()], "charged pairs": [[*k[0], k[1], round(v[0], 3), v[1].round(3).tolist()] for k, v in C.items()], "held pairs": [[*k[0], k[1], round(v[0], 3), v[1].round(3).tolist()] for k, v in U.items()]})
    seen = {}
    for x in out:
        x["single"] = len(x["H"]) == 1
        x["masses"] = "Qdu" in {"".join(c for c in h if c in "Qdu") for h in x["halves"]} and "Le" in {"".join(c for c in h if c in "Le") for h in x["halves"]}
        h = [dual_coxeter(x["algebra"][f]) for f in x["H"]]
        k = json.dumps([x["neutral pairs"], sorted(x["charged pairs"]), sorted(x["held pairs"]), x["kY"], h])
        if not x["masses"]:
            x["gap"] = None
            continue
        if k not in seen:
            z = {tuple(t[:3]): t[3] for t in x["neutral pairs"]}, {(tuple(t[:3]), t[3]): (t[4], t[5]) for t in x["charged pairs"]}, h, x["kY"]
            held = {(tuple(t[:3]), tuple(t[3])): (t[4], np.array(t[5])) for t in x["held pairs"]}
            seen[k] = forces(*z, xs=range(2, 48, 3), held=held)
            if 0 < seen[k][0] < 5:                                      # finer steps near a meeting
                seen[k] = forces(*z, held=held)
        x["gap"] = seen[k]
        ok = x["gap"][0] < 99
        for n, t in (("one", x["single"]), ("any", True)):
            for m, u in (("4 masses allowed (families in one half)", True), ("5 and H confines above 1 TeV", ok), ("6 and no protected extra matter", ok and x["extra"] == 0), ("7a forces, protected matter ignored", x["gap"][0] < .4), ("7b forces, no protected matter", x["gap"][0] < .4 and x["extra"] == 0)):
                if t and u:
                    add(f"{m}; {n} factor in H", x)
                    kY.setdefault(f"{m}; {n} factor in H", Counter())[x["kY"], x["HN"]] += 1
    for k in sorted(st):
        print(k, len(st[k]), kY.get(k, Counter()).most_common(12))
    print("k_Y at the first filter (any family content):", sorted(Counter({k: sum(v for (a, _), v in kall.items() if a == k) for k in {a for a, _ in kall}}).items()))
    print("H at k_Y = 5/3:", Counter({h: v for (a, h), v in kall.items() if abs(a - 5 / 3) < 1e-3}).most_common(20))
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
