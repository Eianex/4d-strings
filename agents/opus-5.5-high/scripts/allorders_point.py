# ruff: noqa: E501
"""One set of vevs of any content: F = D = 0 with W to a given degree, many digits, and the matter recounted at the same total degree (task allorders-scan, addendum).

W: every term of the lists (to degree 8, all invariant fields) and, above, the terms made of fields of the set and those linear in one field outside it: the only ones that
enter F = 0 at a point where only the set is on. One random number for each hidden invariant (e62f_set_full.Full); no exact coefficient is used.
Recount at total degree N: mass entries with up to N - 2 vevs, Yukawa entries with up to N - 3. The combinations eaten by broken vectors are projected out (their direction is
taken as the vevs of the partner fields, as in e62f_set_full.report); with random coefficients W does not know the broken group, so this projection is a convention.
Light Yukawas: Y.h between the null spaces of the heavy mass blocks of the row and the column fields.
Run, in agents/opus-5.5-high:  python scripts/FILE augment LABELS TERMS CHAR SET.json DEG OUT.pkl [EXTRA_FIELD]
                               python scripts/FILE solve LABELS AUG.pkl CHAR SET.json DEG STARTS OUT.jsonl
                               python scripts/FILE count LABELS TERMS CHAR SET.json DEG OUT.jsonl      (F count with each outside field added)
"""

import copy
import json
import pickle
import sys
import time

import goldstone as gs
import numpy as np
from e62f_set_rules import Content, guard, memory


def small(c, fields):
    """The same content with only FIELDS (positions) as vevs."""
    z = copy.copy(c)
    z.v, z.tab = list(fields), {}
    z.of = {j: k for k, j in enumerate(z.v)}
    return z


def augment(labels, terms, char, names, deg, out, extra=None):
    guard()
    c = Content(labels, int(char))
    with open(terms, "rb") as h:
        t = pickle.load(h)
    names = json.load(open(names, encoding="utf8")) + ([extra] if extra else [])
    on = [c.name.index(n) for n in names]
    z, t0 = small(c, on), time.time()
    glob = np.array([c.of[j] for j in on], np.int8)
    off = [j for j in c.v if j not in on]
    assert len(t["W"]) == 7, "lists to degree 8"
    for k in range(9, int(deg) + 1):
        rows = [glob[z.terms((), k)].reshape(-1, k)]
        full = len(rows[0])
        for j in off:
            r = z.terms((j,), k - 1)
            if len(r):
                rows.append(np.c_[glob[r].reshape(-1, k - 1), np.full(len(r), c.of[j], np.int8)])
        t["W"].append(np.concatenate(rows))
        print("degree", k, "terms with every field in the set", full, "linear in one field outside", len(t["W"][-1]) - full, f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    t["set"] = names
    with open(out, "wb") as h:
        pickle.dump(t, h)


def unit(g):
    """Orthonormal rows spanning the rows of g."""
    g = g[np.abs(g).max(1) > 0] if len(g) else g
    return np.linalg.qr(g.T)[0].T if len(g) else g


def recount(p, full, x, kmass, kyuk):
    """Singular values of every block, the light Higgs pair, the light Yukawas; entries with up to kmass / kyuk vevs."""
    c = p.c
    on = [c.v[i] for i in np.flatnonzero(np.abs(x) > 0)]
    z = small(c, on)
    xs = np.array([x[c.of[j]] for j in on])
    m = {}
    for k, fields in {**p.blocks, **p.yuk}.items():
        a = np.zeros(tuple(map(len, fields)), complex)
        for i in np.ndindex(a.shape):
            f = tuple(b[j] for b, j in zip(fields, i, strict=True))
            for n in range((kyuk if len(f) == 3 else kmass) + 1):
                for y in z.terms(f, n):
                    a[i] += full.coef([*f, *(on[q] for q in y)]) * np.prod(xs[y])
        m[k] = a

    def eaten(cl):
        f = p.fields(cl)
        g = np.zeros((len(p.eat.get(cl, {})), len(f)), complex)
        for k, pairs in enumerate(p.eat.get(cl, {}).values()):
            for i, j in pairs:
                g[k, f.index(i)] += x[j]
        return unit(g)

    def left(cl, a):  # rows of class cl without the eaten combinations
        g = eaten(cl)
        return gs.clear(a, g) if len(g) else a

    sv = lambda a: [float(f"{s:.3g}") for s in np.linalg.svd(a, compute_uv=False)] if a.size else []  # noqa: E731
    n, out = c.mod, {"vevs in a mass entry, in a Yukawa entry": [kmass, kyuk], "blocks": {}}
    cls = {}
    for a, b in __import__("e62f_set_rules").pairs(p.t["st"]):
        for ph in range(n):
            name = "HL" if (a, b) == ("H", "L") and ph == c.char["phases"]["Hd"] % n else f"{b}{ph}"
            if name in p.blocks:
                cls[name] = (a, -ph % n), (b, ph)
    for k, (ra, cb) in cls.items():
        a = left(ra, left(cb, m[k].T).T)
        s = sv(a)
        want = p.hwant if k == "HL" else p.want.get(k, min(a.shape) - max(len(p.eat.get(ra, {})), len(p.eat.get(cb, {}))))
        out["blocks"][k] = {"shape": list(a.shape), "eaten": [len(p.eat.get(ra, {})), len(p.eat.get(cb, {}))], "wanted rank": want, "rank": sum(v > 1e-10 * s[0] for v in s) if s and s[0] else 0, "singular values": s}
    u, s, vt = np.linalg.svd(m["HL"])
    hu, hd = u[:, -1].conj(), vt[-1].conj()
    out["light Higgs pair"] = {"mu over the next mass": float(s[-1] / s[-2]) if len(s) > 1 and s[-2] else None, "H_u": np.abs(hu).round(4).tolist(), "H_d": np.abs(hd).round(4).tolist(), "weight of the cubic H_u": float(sum(abs(hu[i]) ** 2 for i in p.cubic))}
    for k, h in (("up", hu), ("down", hd), ("lep", hd)):
        st = p.stk[k]
        ra, cb = st["classes"]
        y = left(ra, left(cb, np.einsum("ijk,k->ij", m[k], h).T).T)
        rows, cols = np.eye(len(y)), np.eye(y.shape[1])
        if st["A"]:  # light rows: outside the range of the mass block of the row fields
            a = left(ra, m[st["A"]].T)
            uu, ss, _ = np.linalg.svd(a)
            rows = uu[:, int((ss > 1e-10 * ss[0]).sum()) if len(ss) and ss[0] else 0 :].conj().T
        if st["B"]:
            b = left(cb, m[st["B"]].T).T
            _, ss, vv = np.linalg.svd(b)
            cols = vv[int((ss > 1e-10 * ss[0]).sum()) if len(ss) and ss[0] else 0 :].conj().T
        ge, gc = eaten(ra), eaten(cb)
        s = sv(rows @ y @ cols)
        out[k] = {"light rows, light columns": [int(len(rows) - len(ge)), int(cols.shape[1] - len(gc))], "Yukawas of the light fields": s, "rank": sum(v > 1e-10 * s[0] for v in s) if s and s[0] else 0}
    return out


def solve(labels, aug, char, names, deg, starts, out):
    import mpmath as mp
    from e62f_set_full import Full
    from e62f_set_point import Many, refine
    from e62f_set_search import Problem

    guard()
    deg, t0 = int(deg), time.time()
    p = Problem(labels, aug, int(char), deg)
    c = p.c
    names = pickle.load(open(aug, "rb"))["set"]
    on = np.isin(np.arange(p.n), [c.of[c.name.index(n)] for n in names])
    s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(on)))
    res = {"key": c.d["key"], "char": int(char), "degree of W": deg, "set": names, "terms of W by degree": {int(k): int(v) for k, v in zip(*np.unique(p.ex.sum(1).astype(int), return_counts=True), strict=True)},
           "terms with every field on": int(((p.wm & ~s) == 0).sum()), "F count (terms on with a common weight, lone equations, equations too many, rank of the terms on, equations of fields off)": [int(v) for v in p.fterm(s, on)]}  # fmt: skip
    print(json.dumps(res), flush=True)
    full = Full(p, 1.0)
    rng, best = np.random.default_rng(4), None
    for k in range(int(starts)):
        try:
            x, t, ne, rank = full.start(on, rng)
        except AssertionError as e:
            res["no start"] = str(e)
            break
        if x is None:
            print("start", k, "homotopy stops at", round(t, 4), "equations", ne, "rank", rank, flush=True)
            continue
        y = full.flat(x)
        f, d = full.grad(y), full.moment(y)
        v, top = float((np.abs(f) ** 2).sum() + (d**2).sum()), float(np.abs(y).max())
        print("start", k, "equations", ne, "rank", rank, f"max |x| {top:.3g} min of the set {np.abs(y[on]).min():.2g} max |F| {np.abs(f).max():.1e} max |D| {np.abs(d).max():.1e} V {v:.1e} {time.time() - t0:.0f} s", flush=True)
        if v < 1e-20 and (best is None or top < best[0]):
            best = top, y, ne, rank
    if best:
        top, y, ne, rank = best
        m = Many(full)
        z, v, hist = refine(m, y)
        g, d = m.f(z), m.d(z)
        # every equation against the sum of the moduli of its terms
        tot = [mp.mpf(0)] * p.n
        bydeg = {}
        for co, e in zip(m.co, full.ex, strict=True):
            k = np.flatnonzero(e)
            offs = [i for i in k if z[i] == 0]
            if len(offs) > 1 or offs and e[offs[0]] > 1 or not co:
                continue
            for a in offs or k:
                w = abs(co * int(e[a]) * mp.fprod(z[b] ** int(e[b] - (a == b)) for b in k))
                tot[a] += w
                bydeg[int(e.sum())] = bydeg.get(int(e.sum()), mp.mpf(0)) + w
        rel = max((abs(a) / b for a, b in zip(g, tot, strict=True) if b), default=mp.mpf(0))
        xc = np.array([complex(a) for a in z])
        res |= {"V": mp.nstr(v, 3), "log10 V by step": hist[:12], "largest F over the sum of the moduli of its terms": mp.nstr(rel, 3), "largest |D|": mp.nstr(max(abs(a) for a in d), 3), "equations": ne, "rank": rank,
                "largest |x|": float(np.abs(xc).max()), "smallest |x| of the set": float(np.abs(xc[on]).min()), "|x| sorted": sorted(np.abs(xc[on]).round(4).tolist(), reverse=True),
                "sum of the moduli of the F terms by degree of W (normalisation of the invariants arbitrary)": {k: mp.nstr(w, 4) for k, w in sorted(bydeg.items())},
                "x": {c.name[c.v[i]]: [mp.nstr(mp.re(z[i]), 40), mp.nstr(mp.im(z[i]), 40)] for i in range(p.n) if z[i] != 0}}  # fmt: skip
        res["recount at the degree of W"] = recount(p, full, xc, deg - 2, deg - 3)
        for km, ky in ((8, 7), (7, 6), (6, 5)):
            if (km, ky) != (deg - 2, deg - 3):
                res[f"recount with {km} and {ky} vevs"] = recount(p, full, xc, km, ky)
    res["seconds"] = round(time.time() - t0)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "x"}, default=float), f"{memory():.0f} MB", flush=True)


def count(labels, terms, char, names, deg, out):
    """The F count at degree DEG for the set and for the set with one more field."""
    import os
    import tempfile

    from e62f_set_search import Problem

    guard()
    c = Content(labels, int(char))
    base = json.load(open(names, encoding="utf8"))
    for extra in [None, *(c.name[j] for j in c.v if c.name[j] not in base)]:
        with tempfile.TemporaryDirectory() as d:
            a = os.path.join(d, "a.pkl")
            augment(labels, terms, char, names, deg, a, extra)
            p = Problem(labels, a, int(char), int(deg))
        on = np.isin(np.arange(p.n), [p.c.of[p.c.name.index(n)] for n in [*base, *([extra] if extra else [])]])
        s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(on)))
        f = p.fterm(s, on)
        full = (p.wm & ~s) == 0
        r = {"key": c.d["key"], "char": int(char), "degree": int(deg), "added": extra, "terms with every field on, by degree": {int(k): int(v) for k, v in zip(*np.unique(p.ex[full].sum(1).astype(int), return_counts=True), strict=True)},
             "terms on with a common weight": int(f[0]), "lone equations": int(f[1]), "equations too many": int(f[2]), "D = 0 residual, charges not broken": [float(v) for v in p.flat(on)], "matter missing": p.matter(s, on)}  # fmt: skip
        r["passes the count"] = not (f[0] or f[1] or f[2]) and r["D = 0 residual, charges not broken"][0] < 1e-7
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(r, default=int) + "\n")
        print(json.dumps(r, default=int), flush=True)


if __name__ == "__main__":
    {"augment": augment, "solve": solve, "count": count}[sys.argv[1]](*sys.argv[2:])
