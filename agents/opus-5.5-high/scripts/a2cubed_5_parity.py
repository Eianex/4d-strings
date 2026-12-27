# ruff: noqa: E501, E741, UP031
"""Discrete symmetries of order n of content 5: every character of the charge lattice (a2cubed-5).

For each character: neutral fields left invariant (usable at D = 0, rank 8), light classes after all allowed masses
(net counts; a negative one leaves a massless pair), and which operators of the light fields are allowed.
Run: python FILE FIELDS ORDER [OUT]
"""

import itertools
import json
import sys
from collections import Counter

import a2cubed_5_lib as lib
import numpy as np


def basis(rows):
    """Row echelon basis (integers) of the lattice spanned by the rows, and the coordinates of the rows."""
    a = [list(map(int, r)) for r in rows]
    out = []
    n = len(a[0])
    for c in range(n):
        while True:
            nz = [r for r in a if r[c]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not p:
                    k = r[c] // p[c]
                    for i in range(n):
                        r[i] -= k * p[i]
            a = [r for r in a if any(r)]
        if nz:
            out.append(nz[0])
            a = [r for r in a if r is not nz[0]]
    piv = [next(i for i, v in enumerate(b) if v) for b in out]
    coo = []
    for r in rows:
        r, z = list(map(int, r)), []
        for b, p in zip(out, piv, strict=True):
            k = r[p] // b[p]
            r = [x - k * y for x, y in zip(r, b, strict=True)]
            z.append(k)
        assert not any(r)
        coo.append(z)
    return np.array(coo)


def group(d):
    """Coordinates of fields, neutral vectors, W and a charged extra root in one lattice.

    Label of a field: charges, sectors, 6 r_B, right momentum. Neutral: sector (6, 0), (0, 3) and one right root with
    its H-momentum. A term is allowed (mod these) iff its labels add up to w = (0; 0; -6, -6, -6; 0)."""
    n = len(d.id)
    lab = np.hstack([d.full, d.g, d.r, d.p[:, :1] + d.p[:, 1:2], d.p[:, 2:3] + d.p[:, 3:4], d.p[:, 4:6]])
    k = d.full.shape[1]
    neutral = np.zeros((11, lab.shape[1]), np.int64)
    neutral[0, k], neutral[1, k + 1] = 6, 3
    neutral[2:, k + 2 :] = d.root[:, d.nc :]
    neutral[2:, k + 2 : k + 5] *= -1
    w = np.zeros((1, lab.shape[1]), np.int64)
    w[0, k + 2 : k + 5] = -6
    e = [d.full[i] for i in d.of["e"]]
    roots = [r for r in d.roots if any(not (r - x).any() for x in e) or d.charged(r)]
    ro = np.zeros((len(roots), lab.shape[1]), np.int64)
    ro[:, :k] = roots
    z = basis(np.vstack([lab, neutral, w, ro]))
    return z[:n], z[n : n + 11], z[n + 11], z[n + 12 :]


def characters(m, n):
    """All c mod n (n prime) with m c = 0."""
    m = m.copy() % n
    piv, r = [], 0
    for c in range(m.shape[1]):
        p = next((i for i in range(r, len(m)) if m[i, c]), None)
        if p is None:
            continue
        m[[r, p]] = m[[p, r]]
        m[r] = m[r] * pow(int(m[r, c]), -1, n) % n
        for i in range(len(m)):
            if i != r:
                m[i] = (m[i] - m[i, c] * m[r]) % n
        piv.append(c)
        r += 1
    free = [c for c in range(m.shape[1]) if c not in piv]
    ker = np.zeros((len(free), m.shape[1]), np.int64)
    for k, c in enumerate(free):
        ker[k, c] = 1
        for i, q in enumerate(piv):
            ker[k, q] = -m[i, c] % n
    return ker


def scan(d, n):
    z, neutral, w, root = group(d)
    ker = characters(neutral, n)
    zk, wk, rk = z @ ker.T % n, w @ ker.T % n, root @ ker.T % n
    print("order", n, "independent characters", len(ker), "W charges", wk.tolist(), "charged roots", len(rk))
    tops = sorted({u[0] for u in d.up})
    res, stat = [], Counter()
    for c in itertools.product(range(n), repeat=len(ker)):
        if n == 3 and next((v for v in c if v), 1) != 1:
            continue  # c and -c
        x = zk @ np.array(c) % n
        W = int(wk @ np.array(c) % n)
        v0 = [v for v in d.vev if not x[v]]
        stat["all"] += 1
        if len(v0) < 8:
            continue
        cl = {t: Counter(int(x[i]) for i in d.of[t]) for t in d.of}
        net = {}
        for t, b in (("Q", "Qb"), ("d", "db"), ("u", None)):
            net[t] = {k: cl[t][k] - (cl[b][(W - k) % n] if b else 0) for k in range(n)}
        if min(v for t in ("Q", "d") for v in net[t].values()) < 0:
            continue
        a = int(rk[0] @ np.array(c) % n)  # the eaten pair: e like the root, its partner opposite
        ce, cb = Counter(cl["e"]), Counter(cl["eb"])
        i = next((s for s in (a, -a % n) if ce[s] and cb[-s % n]), None)
        if i is None:
            continue
        ce[i] -= 1
        cb[-i % n] -= 1
        net["e"] = {k: ce[k] - cb[(W - k) % n] for k in range(n)}
        if min(net["e"].values()) < 0:
            continue
        stat["coloured pairs and e massive"] += 1
        u = None
        for hx in sorted({int(x[h]) for h in tops}):
            L = {k: cl["L"][k] - cl["H"][(W - k) % n] for k in range(n)}
            L[(W - hx) % n] += 1  # the light H_u has no partner
            if min(L.values()) < 0:
                continue
            if u is None:
                u = d.usable(v0) if d.rank(v0) == 8 else []
            if not u or d.rank(u) < 8:
                break
            for hd in range(n):
                if L[hd] < 1:
                    continue
                fam = {t: list(Counter({k: v for k, v in net[t].items() if v > 0}).elements()) for t in "Qude"}
                fam["L"] = list((Counter({k: v for k, v in L.items() if v > 0}) - Counter([hd])).elements())
                res.append({"c": [int(v) for v in np.array(c) @ ker % n], "W": W, "vevs": [d.id[v] for v in u],
                            "h": hx, "hd": hd, "fam": fam, "ops": ops(fam, hx, hd, n, W),
                            "tops": [d.nm(h) for h in tops if x[h] == hx]})
    print(dict(stat))
    return res


def hits(n, w, *s):
    return sum(1 for t in itertools.product(*s) if (sum(t) - w) % n == 0)


def rank(n, w, a, b, h):
    ca, cb = Counter(a), Counter((w - x - h) % n for x in b)
    return sum((ca & cb).values())


def ops(f, h, hd, n, w):
    q, u, d, l, e = (f[t] for t in ("Q", "u", "d", "L", "e"))
    return {
        "ranks u d e": [rank(n, w, q, u, h), rank(n, w, q, d, hd), rank(n, w, l, e, hd)],
        "mu": (h + hd - w) % n == 0,
        "udd": hits(n, w, u, d, d),
        "QLd": hits(n, w, q, l, d),
        "LLe": hits(n, w, l, l, e),
        "LHu": hits(n, w, l, [h]),
        "QQQL": hits(n, w, q, q, q, l),
        "uude": hits(n, w, u, u, d, e),
        "LLHH": hits(n, w, l, l, [h], [h]),
    }


def main(fields, n, out=None):
    d = lib.Data(fields)
    res = scan(d, int(n))
    print(len(res), "cases; by Yukawa ranks (u, d, e) and forbidden sets:")
    stat = Counter()
    for r in res:
        o = r["ops"]
        r["safe"] = {"udd": not o["udd"], "lepton": not (o["QLd"] or o["LLe"] or o["LHu"]),
                     "dim 5": not (o["QQQL"] or o["uude"]), "mu": not o["mu"]}
        stat[tuple(o["ranks u d e"]), *(k for k, v in r["safe"].items() if v)] += 1
    for k, v in sorted(stat.items(), key=lambda t: (-sum(t[0][0]), str(t))):
        if len(k) > 1 and min(k[0]) > 0:
            print("  ", k, v)
    if out:
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo)


if __name__ == "__main__":
    main(*sys.argv[1:])
