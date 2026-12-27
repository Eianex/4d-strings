# ruff: noqa: E501
r"""The two charge identities of one universal axion on whole A2^3 spectra, their completeness, and what they say about the proton operators set by set (task relations).

For a field f with row of charges x_f (generic_count_lib.Model) and t the row of W, one universal axion at levels (2, 2, 10/3) gives in the group of charges
    E1  sum c_f x_f = C t      c = (electric) - 8/3 (colour)      Q -1  u 0  d -1  L 1  e 1  H 1   octet -8  weak triplet +2
    E2  sum a_f x_f = A t      a = (weak - colour)                Q  1  u -1 d -1  L 1  e 0  H 1   octet -6  weak triplet +4   (twice the difference of the indices)
(theta, gauginos and eaten pairs in C, A).  In the quotient by the vevs, with m = H_u + H_d, dU, dD, dE = (sum over the three families of the fields of the matrix) + 3 H - 3 t, l = L1 + L2 + L3 - 3 H_d,
and for every heavy kind e_p = sum over its pairs of (class of the pair - t), zero when it has a mass from W, P = eQ - eu - ed + eL - 3 e8 + 2 eW:
    E1   m               = 4 t + dD - dE + eQ + ed + 4 e8 - eL - ee - eW
    E2   3 sum Q + sum L = 8 t - 4 m + dU + dD - P       three Q Q Q L that use every family equally
         2 sum u + sum d + sum e = 4 t - 2 m + dU + dE + P           three u u d e
         sum u + 2 sum d         = t + m + dD + P + l                three u d d
         sum Q + sum d + sum L = 3 t + dD + l,   2 sum L + sum e = 3 t + dE + l,   sum L + 3 H_u = l + 3 m    three Q d L, L L e, L H_u
Run: python FILE LABELS.pkl ... [--sets LABELS.pkl LIST.pkl OUT.json]
"""

import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, hnf, inside, reduce

KIND = {"T1,1,0,0": "8", "T0,0,2,0": "W"}
C = {"Q": -1, "Qb": -1, "u": 0, "ub": 0, "d": -1, "db": -1, "L": 1, "H": 1, "e": 1, "eb": 1, "8": -8, "W": 2}
A = {"Q": 1, "Qb": 1, "u": -1, "ub": -1, "d": -1, "db": -1, "L": 1, "H": 1, "e": 0, "eb": 0, "8": -6, "W": 4}


def sums(m):
    ty = [KIND.get(k, k) for k in m.type]
    if any(k != "1" and k not in C for k in ty):
        return None
    s = {k: sum(m.x[j] for j, z in enumerate(ty) if z == k) for k in C if k in ty}
    ne = sum(1 for r in m.roots if not any(r["sm"]) and r["y"]) // 2
    nl = sum(1 for r in m.roots if any(r["sm"]) and r["y"] and not any(r["sm"][:2])) // 4
    return s, Counter(ty), ne, nl


def identities(m):
    z = sums(m)
    if z is None:
        return None
    s, n, ne, nl = z
    b, out = hnf(m.mods), {}
    for name, c, g in (("E1", C, 6 - 2 * ne - 2 * nl), ("E2", A, 2 - 2 * nl)):
        v = 2 * sum(c[k] * s[k] for k in s) - (sum(c[k] * n[k] for k in s) + g) * m.t
        out[name] = inside(b, v // 2) if not (v % 2).any() else inside(b, v)
    return out


def every(models):
    """All rational relations sum w_k (2 S_k - n_k t) = g t with the same numbers w, g in every model, gauge part only: a basis of the common solutions."""
    ks = list(C)
    rows = []
    for m in models:
        z = sums(m)
        if z is None or z[2] or z[3]:                                        # no charged roots: the gaugino number is the same in all
            continue
        s = z[0]
        rows.append(np.array([s.get(k, 0 * m.t)[:22] for k in ks]).T)
    a = np.vstack(rows).astype(float)
    _, d, w = np.linalg.svd(a)
    r = int((d > 1e-9 * d[0]).sum())
    return len(rows), ks, r, w[r:]


def one(ct, on, m):
    """The two identities and the six products of three operators on the set ON, for each choice of the light Higgs pair with three families left; None if they do not apply."""
    b = m.lattice(ct.neu[list(on)])
    lost, light = ct.massless(b)
    red = lambda v: reduce(b, v)  # noqa: E731
    t = m.t
    for k, g in ct.gold.items():
        have, need = Counter(red(m.x[j]) for j, z in enumerate(m.type) if z == k), Counter(red(r) for r in g)
        if any(need[v] > have[v] for v in need):
            return []
    if any(v for k, v in lost.items() if k != "L") or lost["L"] > 1:
        return []
    flat = lambda k: [np.array(c) for c, n in light[k].items() for _ in range(n)]  # noqa: E731
    pairs = [(h, d, 0) for h in light["H"] for d in light["L"]]
    if not light["H"]:
        a, c = ct.blocks["L"]
        hs, ls = ({red(m.x[j]) for j in side} for side in (a, c))
        pairs = [(h, red(t - np.array(h)), 1) for h in hs if red(t - np.array(h)) in ls]
    out = []
    Q, u, d, e = (flat(k) for k in "Qude")
    for hu, hd, tuned in pairs:
        L = flat("L")
        if not tuned:
            L.pop(next(i for i, z in enumerate(L) if tuple(z) == tuple(hd)))
        if [len(z) for z in (Q, u, d, L, e)] != [3] * 5:
            continue
        hu, hd = np.array(hu), np.array(hd)
        q, uu, dd, ll, ee = sum(Q), sum(u), sum(d), sum(L), sum(e)
        mu, du, dn, de, la = hu + hd, q + uu + 3 * hu - 3 * t, q + dd + 3 * hd - 3 * t, ll + ee + 3 * hd - 3 * t, ll - 3 * hd
        zero = red(0 * t)
        test = [red(mu - 4 * t - dn + de), red(3 * q + ll - 8 * t + 4 * mu - du - dn), red(2 * uu + dd + ee - 4 * t + 2 * mu - du - de), red(uu + 2 * dd - t - mu - dn - la)]
        op = {"QQQL": [red(a + b1 + c + z) for i, a in enumerate(Q) for j, b1 in enumerate(Q[i:], i) for k, c in enumerate(Q[j:], j) if not i == j == k for z in L],
              "uude": [red(a + b1 + c + z) for i, a in enumerate(u) for b1 in u[i + 1 :] for c in d for z in e],
              "udd": [red(a + b1 + c) for a in u for i, b1 in enumerate(d) for c in d[i + 1 :]],
              "QdL": [red(a + b1 + c) for a in Q for b1 in d for c in L], "LLe": [red(a + b1 + c) for i, a in enumerate(L) for b1 in L[i + 1 :] for c in e], "LHu": [red(a + hu) for a in L]}
        w = red(t)
        name = {zero: "0", w: "t", red(2 * t): "2t"}
        out.append({"hold": [z == zero for z in test], "tuned": tuned, "order of t": 1 if w == zero else 3, "mu": name.get(red(mu), "other"), "d": [name.get(red(z), "other") for z in (du, dn, de)], "l": name.get(red(la), "other"), "classes of L": len({red(z) for z in L}), "LLHuHu": sum(red(a + b1 + 2 * hu) == w for i, a in enumerate(L) for b1 in L[i:]),
                    "allowed": {k: [sum(x == w for x in v), len(v)] for k, v in op.items()}})
    return out


def lists(labels, sets, out):
    from generic_count_sets import Count

    ct, t0 = Count(Model(labels)), time.time()
    with open(sets, "rb") as h:
        d = pickle.load(h)
    d = d[0] if isinstance(d, tuple) or (isinstance(d, list) and d and isinstance(d[0], list)) else d
    tab, hold, n = Counter(), Counter(), 0
    for z in d:
        for r in one(ct, z["on"] if isinstance(z, dict) else z[0], ct.m):
            n += 1
            for i, h in enumerate(r["hold"]):
                hold[i, h] += 1
            tab[r["order of t"], r["mu"], r["tuned"], tuple(r["d"]), r["l"], tuple(k for k, v in r["allowed"].items() if v[0])] += 1
    res = {"labels": ct.m.d["key"], "sets": len(d), "choices": n, "E1, QQQL, uude, udd: true": [hold[i, True] for i in range(4)], "false": [hold[i, False] for i in range(4)],
           "table [order of t in the quotient, class of mu, tuned, classes of dU dD dE, class of l, operators allowed for some light fields, number]": [[*k, v] for k, v in tab.most_common()]}
    json.dump(res, open(out, "w"))
    print(ct.m.d["key"], {k: v for k, v in res.items() if not k.startswith("table")}, f"{time.time() - t0:.0f} s")
    for k, v in tab.most_common(12):
        print("  ", v, k)


if __name__ == "__main__":
    if sys.argv[1] == "--sets":
        lists(*sys.argv[2:])
    else:
        ms = []
        for p in sys.argv[1:]:
            m = Model(p)
            r = identities(m)
            print(m.d["key"], r, flush=True)
            if r:
                ms.append(m)
        n, ks, r, w = every(ms)
        w = np.linalg.qr(w.T)[0].T if len(w) else w
        print("models without charged roots", n, "| kinds", ks, "| rank", r, "| common relations", len(w))
        v = np.array([[C[k] for k in ks], [A[k] for k in ks]], float)
        print("E1 and E2 inside:", np.abs(v - v @ w.T @ w).max(), "| dimension", len(w))
