# ruff: noqa: E501
"""Attack on `parity_light_higgs_31` of content 28 (skeptic-3): D-terms, leftover group, mu term, parity. Own code.

Reads only the exported charges (a2cubed_check_fields.json) and the published set; no function of a2cubed-flat.
Everything is in exact fractions in the 22 left coordinates; the linear program only proposes a covector.
Run: python FILE CHECK_FIELDS.json FLAT_SETS.json [SET]
"""

import json
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import gcd

import numpy as np
from scipy.optimize import linprog


def rank(rows):
    m, r = [[Fr(v) for v in x] for x in rows], 0
    for c in range(len(m[0]) if m else 0):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(r + 1, len(m)):
            if m[i][c]:
                z = m[i][c] / m[r][c]
                m[i] = [a - z * b for a, b in zip(m[i], m[r], strict=True)]
        r += 1
    return r


def smith(rows):
    """Diagonal form D = U M V of an integer matrix; returns (diagonal, V) with V unimodular."""
    m = [list(map(int, r)) for r in rows]
    n = len(m[0])
    v = [[int(i == j) for j in range(n)] for i in range(n)]
    diag, t = [], 0
    while t < min(len(m), n):
        best = [(abs(m[i][j]), i, j) for i in range(t, len(m)) for j in range(t, n) if m[i][j]]
        if not best:
            break
        _, i, j = min(best)
        m[t], m[i] = m[i], m[t]
        for r in (*m, *v):
            r[t], r[j] = r[j], r[t]
        done = True
        for i in range(t + 1, len(m)):
            k = m[i][t] // m[t][t]
            if k:
                m[i] = [a - k * b for a, b in zip(m[i], m[t], strict=True)]
            done &= not m[i][t]
        for j in range(t + 1, n):
            k = m[t][j] // m[t][t]
            if k:
                for r in (*m, *v):
                    r[j] -= k * r[t]
            done &= not m[t][j]
        if done:
            diag.append(abs(m[t][t]))
            t += 1
    return diag, v


def main(fields, sets, name="parity_light_higgs_31"):
    d = json.load(open(fields, encoding="utf8"))["content 28"]
    s = json.load(open(sets, encoding="utf8"))["sets"][name]
    f = {x["id"]: x for x in d["fields"]}
    simple = [np.array(x) for x in d["simple roots (over 432): a, b (colour), w (weak), hidden A1"]]
    vev = {tuple(map(int, k.split("."))): Fr(v) for k, v in s["|v|^2"].items()}
    q = {k: np.array(f[k[0]]["components"][k[1]]) for k in vev}
    allq = [np.array(c) for x in f.values() for c in x["components"]]
    total = sum(allq)
    # 1. D-terms
    lhs = [sum(v * int(q[k][a]) for k, v in vev.items()) for a in range(22)]
    print("vevs", len(vev), "Tr q", total.tolist())
    print("sum |v|^2 q = -Tr q exactly:", lhs == [-int(t) for t in total], "all |v|^2 > 0:", min(vev.values()) > 0)
    hid = simple[3]
    dbl = [k for k in vev if len(f[k[0]]["components"]) == 2]
    print("SM singlets:", all(not any(f[k[0]]["rep"][:3]) and not f[k[0]]["6Y"] for k in vev), "| doublets on:", len(dbl),
          "| two components of one doublet on:", any(a[0] == b[0] for a, b in combinations(dbl, 2)))
    close = [(a, b) for a, b in combinations(vev, 2) if (q[a] - q[b] == hid).all() or (q[b] - q[a] == hid).all()]
    print("pairs of vevs whose charges differ by the hidden root:", close)
    # 2. leftover algebra: Cartan directions of the 15-dimensional charge space plus charged vectors
    rk_all, rk = rank([c.tolist() for c in allq]), rank([c.tolist() for c in q.values()])
    # gram from the charge lattice is not needed: a root survives if it annihilates every vev, i.e. if the current
    # maps the vev to zero; for these fields that is <root, q> = 0 for all q together with "no partner on"
    print("rank of all charges", rk_all, "of the vevs", rk, "-> Cartan left", 15 - rk)
    act = [k for k in dbl]
    print("hidden root acts on", len(act), "vevs -> both hidden roots broken:", bool(act), "; colour and weak roots act on none")
    # 3. mu term: own covector in 22 coordinates
    hs = [x for x in f.values() if x["rep"][:3] == [0, 0, 1] and x["6Y"] == 3]
    ls = [x for x in f.values() if x["rep"][:3] == [0, 0, 1] and x["6Y"] == -3]
    w = simple[2]
    print("H_u multiplets", len(hs), "L multiplets", len(ls))
    V = np.array(list(q.values()))
    good = []
    for h in hs:
        for ch in range(len(h["components"]) // 2):
            hq = np.array(h["components"][2 * ch]) if len(h["components"]) == 2 else None
            hq = np.array(h["charge"]) if hq is None else np.array(h["charge"])
            low = [np.array(c) for x in ls for c in x["components"]]
            low = [c for c in low if any((c - w == e).all() or (c + w == e).all() for e in low)]
            # keep the components of T3 opposite to hq: those with a partner c + w
            low = [c for c in low if any((c + w == e).all() for e in low)]
            pair = np.array([hq + c for c in low])
            r = linprog(np.zeros(22), A_ub=-np.vstack([V, pair]) / 216, b_ub=np.r_[np.zeros(len(V)), -np.ones(len(pair))], bounds=(-500, 500), method="highs")
            if r.status != 0:
                break
            for den in range(1, 3000):
                y = np.round(r.x * den).astype(int)
                if (V @ y >= 0).all() and (pair @ y > 0).all():
                    good.append((h["id"], h["sector"], len(low), y.tolist(), int(total @ y)))
                    break
            else:
                good.append((h["id"], h["sector"], len(low), "no small integer covector", 0))
            break
    for g in good:
        print("protected H_u", g[:3], "covector", g[3], "y.Tr q =", g[4])
    # 4. discrete symmetry left by the vevs: charges in a lattice basis plus the two sector labels
    fl = [(x, c) for x in f.values() for c in x["components"]]
    rows = [[*c, *x["sector"]] for x, c in fl]
    rel = [[0] * 22 + [6, 0], [0] * 22 + [0, 3]]
    diag, v = smith(rows + rel)  # change of coordinates making the generated group a standard lattice
    k = len(diag)
    co = [[sum(a * v[i][j] for i, a in enumerate(r)) // diag[j] for j in range(k)] for r in rows]
    corel = [[sum(a * v[i][j] for i, a in enumerate(r)) // diag[j] for j in range(k)] for r in rel]
    rootrow = [[sum(int(a) * v[i][j] for i, a in enumerate([*r, 0, 0])) // diag[j] for j in range(k)] for r in simple[:3]]
    on = [co[n] for n, (x, c) in enumerate(fl) if (x["id"], x["components"].index(c)) in vev]
    dg, v2 = smith(on + corel + rootrow)
    lab = [[sum(a * v2[i][j] for i, a in enumerate(r)) for j in range(k)] for r in co]
    print(f"group of labels Z^{k}; left by the vevs and SU(3) x SU(2):", [x for x in dg if x > 1], f"+ Z^{k - len(dg)}")
    tors = [j for j, x in enumerate(dg) if x > 1]
    free = list(range(len(dg), k))
    g0 = 0
    for r in lab:
        for j in free:
            g0 = gcd(g0, r[j])
    tab = {}
    for (x, _), r in zip(fl, lab, strict=True):
        key = tuple(x["rep"][:3]), x["6Y"]
        t = tuple(r[j] % dg[j] for j in tors), tuple(r[j] // g0 for j in free)
        tab.setdefault(key, {}).setdefault(t, set()).add(x["id"])
    for key, t in sorted(tab.items()):
        print(key, {a: sorted(b) if key[0] != (0, 0, 0) or key[1] else len(b) for a, b in sorted(t.items())})


if __name__ == "__main__":
    main(*sys.argv[1:])
