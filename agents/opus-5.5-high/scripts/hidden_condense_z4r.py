# ruff: noqa: E501
"""Can a vacuum with the exact Z4^R of plane-exchange keep a hidden group that condenses? (task hidden-condense, point 6)

Conditional on the phases of plane_exchange_action.py (branch local-plane-exchange @ 8a4b0bb4; another agent checks them). gamma: phases in Z/4 with W = 2.
For every kept gamma without dimension-4 operators and every regular simple H of the hidden group:
 commute  gamma acts on H as an element of H (divided out; phases then in 1/24); massive: matter of H vector-like under SM x H with phases adding up to that of W;
 D = 0    singlets of H, neutral, of phase 0: Cartan part with the Fayet-Iliopoulos term, one linear programme, everything broken but SM x H; root D-terms: none if no two vevs differ by a root;
 ranks    plane_exchange_flat.Study.masses with those vevs.
Run: PYTHONPATH=LIB:scripts python FILE KEY OUT.json [MAX]     (78:10 or E16B8B00F3E2; working directory agents/opus-5.5-high)
"""

import json
import sys
from collections import Counter

import a2cubed_couplings as co
import a2cubed_dilaton_hidden as hd
import numpy as np
import plane_exchange_all as pa
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from plane_exchange_action import Action
from scipy.optimize import linprog

BAD = {"udd", "QLd", "LLe", "L H_u", "mu"}


def main(key, out, top="99999"):
    m = next(z for z in pa.models("78" if key.startswith("78") else "wide") if z[0] == key)
    fl = pa.build(*m[1:])
    act = Action(fl)
    lb = pv.Labels(act)
    st = pf.Study(act, lb)
    found, _ = pv.sweep(lb, *pv.scan(lb))
    lat = fl.lat
    f22 = np.array([f.charge for f in fl.f], float)
    y = fl.fr[3] - (4 * fl.fr[0] + 2 * fl.fr[1]) / 3 - fl.fr[2]
    r = np.array(st.roots)
    r = r[np.abs(lat.ip(r / 432, y)) < 1e-6]
    comp = hd.simple_system(lat, r)
    lev = [round(2 * 432**2 / float(lat.ip(s[0].astype(float), s[0].astype(float)))) for _, s in comp]
    print(key, "hidden", [(k, n) for (k, _), n in zip(comp, lev, strict=True)], "gamma", len(found), flush=True)
    chol = np.linalg.cholesky(lat.gram)
    a = f22 / 432 @ chol
    t = a.sum(0)
    u, s, _ = np.linalg.svd(a.T, full_matrices=False)
    u = u[:, s > 1e-8 * s[0]]
    a, t = a @ u, t @ u
    allr = np.array(list(co.vectors(fl)), float) / 432 @ chol @ u
    one = lb.at[pf.ONE]
    top_ = [i for i in range(len(fl.f)) if min(fl.f[i].lab[:3]) >= 0]
    hs = []
    for (k, simp), n in zip(comp, lev, strict=True):
        hs.append((k, n, simp))
        if k == "A2":
            hs.append(("A1", n, simp[:1]))
    lab = [hd.labels(lat, f22, s) for _, _, s in hs]
    same = {}
    for i, f in enumerate(fl.f):
        same.setdefault((f.n, tuple(f.r), tuple(f.pr), f.lab), []).append(i)
    tab, res = [Counter() for _ in hs], []
    rows = []
    for g in found[:int(top)]:
        z = st.phases(g)
        if not set(z["allowed by phase"]) & BAD:
            rows.append((-z["up rank by phase"], len(z["allowed by phase"]), len(rows), g, z))
    rows.sort(key=lambda x: x[:3])
    print("without dimension 4", len(rows), Counter((-x[0], tuple(x[4]["allowed by phase"])) for x in rows), flush=True)
    for _, _, _, g, z in rows:
        for h, (k, n, simp) in enumerate(hs):
            x = []
            for s in simp:                                             # phase of the root generator from any pair of fields
                d = set()
                at = {(fl.f[i].charge, fl.f[i].n, tuple(fl.f[i].r), tuple(fl.f[i].pr)): i for i in range(len(fl.f))}
                for (q, *w), i in at.items():
                    j = at.get((tuple(int(a) + int(b) for a, b in zip(q, s, strict=True)), *w))
                    if j is not None and i not in act.pair and j not in act.pair:
                        d.add(int(g[j] - g[i]) % 4)
                x.append(d)
            if any(len(d) != 1 for d in x):
                tab[h]["phase of the root not unique"] += 1
                continue
            x = [d.pop() for d in x]
            inv = np.linalg.inv(np.array(hd.CARTAN[k], float))
            v = (6 * g.astype(int) - np.round(6 * lab[h] @ inv.T @ np.array(x)).astype(int)) % 24
            hi = [i for i in top_ if lab[h][i].any() and lab[h][i].min() >= 0]
            c = Counter((tuple(lab[h][i].tolist()), fl.f[i].lab, int(v[i])) for i in hi)
            ok = True
            for (w, lb_, p), num in c.items():
                b = (w[::-1], pf.bar(lb_), (12 - p) % 24)
                if c.get(b, 0) != num or (b == (w, lb_, p) and k == "A1" and (w[0] + lb_[2]) % 2 and num % 2):
                    ok = False
            if not ok:
                tab[h]["matter left by phases"] += 1
                continue
            on = [i for i in one if g[i] == 0 and not lab[h][i].any()]
            need = a.shape[1] - 4 - len(simp)
            if not on:
                tab[h]["no D = 0"] += 1
                continue
            q, m_ = a[on].T, len(on)
            sol = linprog(np.r_[-np.ones(m_), np.zeros(m_ + 1)], A_eq=np.c_[q, q, t[:, None]], b_eq=np.zeros(len(q)), bounds=[(0, 1)] * m_ + [(0, None)] * m_ + [(1, None)], method="highs")
            if sol.status:
                tab[h]["no D = 0"] += 1
                continue
            p = [i for i, e in zip(on, sol.x[:m_], strict=True) if e > 1e-6]
            left = need - int(np.linalg.matrix_rank(a[p], 1e-8))
            dead = int((np.abs(allr @ a[p].T).max(1) < 1e-6).sum()) - 8 - {"A1": 2, "A2": 6}[k]
            if left or dead:
                tab[h][f"D = 0, {left} U(1) and {dead} roots left"] += 1
                continue
            tab[h]["D = 0, only SM x H"] += 1
            if sum(e["H"] == h for e in res) < 12:
                e = {"H": h, "group": f"{k}_{n}", "allowed operators": z["allowed by phase"], "up rank by phase": z["up rank by phase"], "vevs": len(p), **st.masses(g, p), "gamma": g.tolist()}
                res.append(e)
                print({k_: v_ for k_, v_ in e.items() if k_ != "gamma"}, flush=True)
    r = {"key": key, "hidden": [f"{k}_{n}" for k, n, _ in hs], "table": [dict(c) for c in tab], "examples": res}
    print(r["hidden"], r["table"])
    json.dump(r, open(out, "w", encoding="utf8"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
