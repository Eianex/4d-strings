# ruff: noqa: E501, E741
r"""Hypercharges with fractional charges bound to a confining hidden group  (task nosusy-confine).

Q mod 1 of every massless state may be a function of its class under a hidden group H (then every state neutral under H has an integer charge).  This holds exactly when
w' = w + z has integer products with all massless states: w the charge vector (norm^2 7/6 + k_Y/2, orthogonal to H), z a minuscule coweight of each factor of H.
Search: all w' in the dual of the root lattice with colour (0, 1), weak 1, and on every other simple factor 0 or one minuscule coweight, w^2 <= cap.  z = 0 is the search of nosusy-e6 (control).
Families: three families among the H-neutral states; fermions charged under H must be vector-like under SM x H.
Run: python FILE LATTICE LIST.json OUT.json [k_Y maximum]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_integer import DUAL, dual, families, massless_classes
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra


def patterns(L, al, roots):
    """For each component: (columns of simple roots inside it, [(factor index, minuscule nodes)])."""
    out = []
    for f, (_, s) in enumerate(al):
        c = next(i for i in range(len(L.types)) if np.abs(s[0, L.off[i]:L.off[i + 1]]).max() > 1e-6)
        r = roots[np.abs(roots @ s.T).max(1) > .5]
        w = np.linalg.pinv(s)
        co = np.round(r @ w).astype(int)                                 # coefficients of the roots
        co = co[np.abs(co @ s - r).max(1) < 1e-4]
        out.append((c, [k for k in range(len(s)) if co[:, k].max() == 1]))
    return out


def candidates(L, al, pat, c, a, cap):
    """[(w', class tuple)] with |w|^2 <= cap; class tuple: node + 1 of each factor (0 = neutral)."""
    x0, n0, k0 = np.zeros((1, 0)), np.zeros(1), np.zeros((1, 0), int)
    order = []
    for i, t in enumerate(L.types):
        if t not in DUAL:
            DUAL[t] = dual(t)
        x, n = DUAL[t], (DUAL[t]**2).sum(1)
        ks = np.zeros((len(x), 0), int)
        for f, (_, s) in enumerate(al):
            if pat[f][0] != i:
                continue
            d = np.round(x @ s[:, L.off[i]:L.off[i + 1]].T).astype(int)
            if f == c:
                ok, k = (d == (0, 1)).all(1), np.zeros(len(x), int)
            elif f == a:
                ok, k = d[:, 0] == 1, np.zeros(len(x), int)
            else:
                ok, k = (d == 0).all(1), np.zeros(len(x), int)
                iv = np.linalg.inv(s @ s.T)
                n = n.copy()
                for m in pat[f][1]:
                    g = (d == np.eye(len(s), dtype=int)[m]).all(1)
                    k[g], ok = m + 1, ok | g
                    n[g] -= iv[m, m]
            x, n, ks = x[ok], n[ok], np.c_[ks, k][ok]
            order.append(f)
        i1, j1 = np.nonzero(n0[:, None] + n[None] < cap + 1e-6)
        x0, n0, k0 = np.hstack([x0[i1], x[j1]]), n0[i1] + n[j1], np.hstack([k0[i1], ks[j1]])
    return x0, n0, k0[:, np.argsort(order)]


def chiral(p, blocks, Y):
    """Weights without mirror under the given groups and Y: 0 = vector-like."""
    lab = np.round(np.hstack([p @ np.vstack(blocks).T, (p @ Y)[:, None]]), 3) + 0.
    n = Counter(map(tuple, lab.tolist()))
    return sum(max(v - n.get(tuple(-z + 0. for z in k), 0), 0) for k, v in n.items())


def study(L, V, kmax, need=3):
    s = states(L, V)
    al = algebra(s["gauge"])
    p, h, sc = s["fermion"][1], s["fermion"][0][:, 1], s["scalar"][1]
    pat = patterns(L, al, s["gauge"])
    cl = massless_classes(L, V, s)
    out = {"V": [int(i) for i in V], "algebra": [n for n, _ in al], "tachyons": s["tachyon"], "fermions": len(p), "scalars": len(sc) // 2, "sm": []}
    for i, (n1, c) in enumerate(al):
        for j, (n2, a) in enumerate(al):
            if n1 != "A2" or n2 != "A1":
                continue
            cc, nq = orient(p, c, a)
            r = {"c": i, "w": j, "nQ": nq, "frac": {}, "sol": []}
            out["sm"].append(r)
            if nq != need:
                continue
            al2 = [(n, cc if f == i else t) for f, (n, t) in enumerate(al)]
            x, n, k = candidates(L, al2, pat, i, j, (kmax + 7 / 3) / 2)
            if len(cl):
                ok = np.ones(len(x), bool)
                for u in range(0, len(cl), 4):                          # few classes at a time
                    d = x[ok] @ cl[u:u + 4].T
                    ok[ok] = (np.abs(d - np.round(d)) < 1e-4).all(1)
                x, n, k = x[ok], n[ok], k[ok]
            kc, cow, part = Counter(), [np.linalg.pinv(t).T for _, t in al], {}
            for w, m, t in zip(x, n, k, strict=True):
                H = [f for f in range(len(al)) if t[f]]
                z = sum((cow[f][t[f] - 1] for f in H), np.zeros(len(w)))
                Y = w - z - (cc[0] + 2 * cc[1]) / 3 - a[0] / 2
                kY = round(float(2 * Y @ Y), 4)
                kc[kY, tuple(sorted(al[f][0] for f in H))] += 1
                if tuple(H) not in part:
                    neu = np.ones(len(p), bool)
                    for f in H:
                        neu &= np.abs(p @ al[f][1].T).max(1) < .5
                    part[tuple(H)] = neu, orient(p[neu], cc, a)[1] == need, p[neu & (np.abs(p @ np.vstack([cc, a]).T).max(1) < .5)]
                neu, good, one = part[tuple(H)]
                y = one @ Y
                if not good or (np.abs(y - 1) < 1e-3).sum() - (np.abs(y + 1) < 1e-3).sum() != need:
                    continue
                miss = families(p[neu], cc, a, Y)
                if miss:
                    continue
                q = p[~neu]
                e = {"kY": kY, "kY2": round(kY + 2 * float(z @ z), 4), "H": [int(f) for f in H], "node": [int(t[f]) for f in H], "z2": round(float(z @ z), 4), "Y": Y.round(5).tolist(),
                     "chiral SMxH": chiral(q, [cc, a, *[al[f][1] for f in H]], Y) if H else 0, "chiral SM": chiral(q, [cc, a], Y) if H else 0,
                     "charged": len(q), "fractional": int((np.abs(p @ (w - z) - np.round(p @ (w - z))) > 1e-3).sum())}
                e["half"] = [families(p[neu & (h == b)], cc, a, Y) == {} for b in (0, 1)]
                r["sol"].append(e)
            r["frac"] = [[*u, v] for u, v in kc.items()]
    return out


if __name__ == "__main__":
    L = Left(sys.argv[1])
    todo = json.loads(open(sys.argv[2]).read())["sm"]
    kmax = float(sys.argv[4]) if len(sys.argv) > 4 else 17 / 3
    out, t0 = [], time.time()
    for i, v in enumerate(todo):
        out.append(study(L, v, kmax))
        if i % 500 == 0 or i == len(todo) - 1:
            z = [(o, r, e) for o in out for r in o["sm"] for e in r["sol"]]
            print(i, round(time.time() - t0), "s; strings with nQ = 3", sum(any(r["nQ"] == 3 for r in o["sm"]) for o in out), "strings with families, H = 0:", len({tuple(o["V"]) for o, r, e in z if not e["H"]}), "H:", len({tuple(o["V"]) for o, r, e in z if e["H"]}),
                  "vector-like", len({tuple(o["V"]) for o, r, e in z if e["H"] and not e["chiral SMxH"]}), "k_Y", Counter(e["kY"] for o, r, e in z if e["H"] and not e["chiral SMxH"]).most_common(8), flush=True)
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
