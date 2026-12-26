# ruff: noqa: E501
"""Generic masses, light Higgs and top on a stored support: ranks that hold for an open dense set of coefficients (task generic-count).

The stored vevs only fix which hidden multiplets are aligned; their sizes are compressed (|v| -> |v|^p, which keeps parallel multiplets parallel) and the coefficients are a
random solution of F = 0 at that point, so every rank is the generic one.  Classes: what the discrete charges left on the set forbid at every degree.
Run: python FILE LABELS.pkl POINTS.json KEY DEGREE
"""

import json
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_rank import Terms, gauge, system, test
from generic_count_sets import Count


def solve(t, mons, sizes, top, x, rng):
    """{ids: coefficients of the invariants} with F = 0 at x."""
    ms = [m for m in mons if m[0] <= top]
    if not ms:
        return {}
    ids = sorted({m[3] for m in ms})
    at = dict(zip(ids, np.cumsum([0, *(sizes[i] for i in ids)]), strict=False))
    na = sum(sizes[i] for i in ids)
    rows, size = {}, {}
    for _, f, e, i, v in ms:
        w = np.prod(x**e)
        for z, k in ([(f, 1)] if f is not None else [(("on", int(q)), int(e[q])) for q in np.flatnonzero(e)]):
            rows.setdefault(z, np.zeros(na, complex))[at[i] : at[i] + len(v)] += k * w * v
            size[z] = max(size.get(z, 0), abs(k * w) * np.abs(v).max())
    m = np.array([rows[z] / size[z] for z in rows])
    a = rng.normal(size=na) + 1j * rng.normal(size=na)
    _, s, vt = np.linalg.svd(m, full_matrices=False)
    vt = vt[: int((s > 1e-9 * s[0]).sum())]
    for _ in range(3):
        a = a - vt.conj().T @ (vt @ a)
    return {i: a[at[i] : at[i] + sizes[i]] for i in ids}


class Matter:
    def __init__(self, labels, x, names, top, seed=1):
        self.t = t = Terms(labels, 0, names)
        self.x, self.top = x, top
        self.rng = np.random.default_rng(seed)
        mons, sizes = system(t, top)
        self.check = test(t, mons, sizes, top, np.random.default_rng(seed), x)
        self.a = solve(t, mons, sizes, top, x, self.rng)
        self.cache = {}

    def coef(self, f):
        v = self.t.c.vector(f)
        if v is None:
            return 0
        ids = tuple(sorted(self.t.c.comp[j][0] for j in f))
        if ids not in self.a:
            self.a[ids] = self.rng.normal(size=len(v)) + 1j * self.rng.normal(size=len(v))
        return self.a[ids] @ v

    def entry(self, f, most):
        """(value, lowest degree) of the coupling of the fields f, with at most MOST vevs."""
        tot, low = 0, None
        for k in range(most + 1):
            for r in self.t.rows(f, k):
                z = self.coef([*f, *(self.t.on[i] for i in r)]) * np.prod(self.x[r.astype(int)])
                tot += z
                low = k if low is None and z else low
        return tot, low

    def tensor(self, blocks, most):
        out, low = np.zeros(tuple(map(len, blocks)), complex), np.full(tuple(map(len, blocks)), 99)
        for i in np.ndindex(out.shape):
            z, k = self.entry([b[j] for b, j in zip(blocks, i, strict=True)], most)
            out[i], low[i] = z, 99 if k is None else k
        return out, low


def rank(a, size=None):
    """size: the largest entry before a projection on light fields; what is 1e-11 of it or less is rounding (the scaling below would turn it into rank)."""
    if a.size:
        a = np.where(np.abs(a) > 1e-11 * (np.abs(a).max() if size is None else size), a, 0)
    if not a.size or not a.any():
        return 0
    r, c = np.abs(a).max(1), np.abs(a).max(0)
    a = a[r > 0][:, c > 0]
    for _ in range(6):  # sizes out: rows and columns scaled to one
        a = a / np.abs(a).max(1, keepdims=True) if a.size else a
        a = a / np.abs(a).max(0, keepdims=True) if a.size else a
    return int((np.linalg.svd(a, compute_uv=False) > 1e-7).sum()) if a.size else 0


def main(labels, points, key, top):
    t0, top = time.time(), int(top)
    pt = json.load(open(points))[key]
    x = np.array([complex(float(a), float(b)) for a, b in pt.values()])
    z = np.log(np.abs(x))
    p = min(1, 2.5 / (z.max() - z.min()))
    y = np.exp(p * (z - z.mean())) * x / np.abs(x)
    mt = Matter(labels, y, list(pt), top)
    c = mt.t.c
    g0, g1 = (gauge(mt.t, np.random.default_rng(1), v)[0] for v in (x, y))
    print(key, "degree", top, "| vevs", len(y), "| gauge orbit at the stored and at the compressed point", g0, g1, "| (independent, rank dF, with dF/da, equations, on the set)", mt.check, flush=True)
    m = Model(labels)
    ct = Count(m)
    b = m.lattice([c.name.index(n) for n in pt])
    lost, light = ct.massless(b)
    print("  W may be on at some degree:", ct.count([list(ct.neu).index(c.name.index(n)) for n in pt], b), "| massless to every degree by classes", lost, flush=True)
    res = {"key": key, "degree": top, "classes": lost, "blocks": {}}
    for k, (rows, cols) in ct.blocks.items():
        a, low = mt.tensor((rows, cols), top - 2)
        gr = len(ct.gold.get(c.type[rows[0]], []))
        r = rank(a)
        ord_ = {}
        for n in range(top - 1):
            q = rank(np.where(low <= n, a, 0))
            if q > ord_.get("last", 0):
                ord_[n] = q
                ord_["last"] = q
        ord_.pop("last", None)
        res["blocks"][k] = {"shape": a.shape, "eaten": gr, "rank": r, "rank by number of vevs": ord_}
        want = len(rows) - gr if k not in ("8", "W") else len(rows)
        print("  ", k, a.shape, "eaten", gr, "generic rank", r, "| pairs without mass to this degree", want - r, "| rank using terms with up to n vevs", ord_, f"{time.time() - t0:.0f} s", flush=True)
    st = {}
    for j, ty in enumerate(c.type):
        st.setdefault(ty, []).append(j)
    # top: couplings among all Q, u, H with their generic values; light Q and u = null vectors of the mass matrices
    q, u, h = st["Q"], st["u"], st["H"]
    mq, mu, ml = (mt.tensor(ct.blocks[k], top - 2)[0] if k in ct.blocks else np.zeros((1, len(st[k]))) for k in "QuL")
    lq = np.linalg.svd(mq)[2][rank(mq) :].conj()  # rows = light combinations of the columns (Q)
    lu = np.linalg.svd(mu)[2][rank(mu) :].conj()
    lh = np.linalg.svd(ml.T)[2][rank(ml) :].conj()
    y3, low = mt.tensor((q, u, h), min(4, top - 3))
    y2 = np.einsum("abc,ia,jb->ijc", y3, lq, lu)
    print("   light Q, u, H_u without tuning:", len(lq), len(lu), len(lh), "| top couplings by number of vevs", dict(sorted(Counter(low[low < 99].tolist()).items())))
    for i, w in enumerate(lh):
        print("   light H_u", i, "generic rank of its up matrix", rank(np.einsum("ijc,c->ij", y2, w), np.abs(y3).max()))
    red = lambda v: reduce(b, v)  # noqa: E731
    cl = Counter(red(m.x[j]) for j in h)
    lcl = Counter(red(m.x[j]) for j in ct.blocks["L"][1])
    for v, n in cl.items():
        ix = [i for i, j in enumerate(h) if red(m.x[j]) == v]
        part = lcl[red(m.t - np.array(v))]
        lo = [int(low[:, :, i].min()) for i in ix]
        print("   H_u class", [c.name[h[i]] for i in ix], "against", part, "L | conditions for a light one", max(0, part - n + 1), "| first top coupling (vevs)", lo, "| generic rank of the up matrix", rank(y2[:, :, ix] @ mt.rng.normal(size=len(ix)), np.abs(y3).max()))
        res.setdefault("higgs", []).append({"H": n, "L": part, "conditions": max(0, part - n + 1), "first top": lo, "up rank": rank(y2[:, :, ix] @ mt.rng.normal(size=len(ix)), np.abs(y3).max())})
    print("  ", f"{time.time() - t0:.0f} s", flush=True)
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
