"""Tests 2 (non-abelian part), 3 and 4 of local-larger-groups.

The programs of z3xz6-check and z3xz6-siblings, with three changes for a gauge group larger than the
Standard Model times a hidden group:
* only the gluon and W roots are Standard Model roots (a zero weight of a hidden adjoint is a vev);
* every other root with Standard Model charge has to be broken;
* a broken gauge boson with Standard Model charge eats one pair of chiral multiplets of its type:
  the rank needed from the superpotential, and the extras, are lowered by that number.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE TABLE FLAT OUT [KMAX] [ROW ...]
"""

import json
import sys
import time
from ast import literal_eval
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_sib_deep as dp
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr


def sm_mask(charges, fr):
    """Which of the charged vectors are gluons or W."""
    v = ct.embed(charges)
    a, b, w = fr[:3]
    s = np.array([a, b, a + b, w])
    s = np.vstack([s, -s])
    return np.abs(v[:, None] - s[None]).max(2).min(1) < 1e-4


def vectors(fields):
    return [c for n in fields.ch for (c, r) in fields.ch[n] if r[0] == 1]


def true_singlets(fields):
    v = np.array(vectors(fields))
    sm = v[sm_mask(v, ct.frame(fields.name))]
    have = {f.charge for f in fields.f}
    return [
        i
        for i in fields.singlets()
        if not any(tuple((np.array(fields.f[i].charge) + a).tolist()) in have for a in sm)
    ]


def partner(fields):
    """T3 = -1/2 component -> T3 = +1/2 component of the same field, by the W root."""
    if hasattr(fields, "weak"):
        return fields.weak
    v = np.array(vectors(fields))
    k = int(np.argmin(np.abs(ct.embed(v) - ct.frame(fields.name)[2]).max(1)))
    key, out = {}, {}
    for i, f in enumerate(fields.f):
        key.setdefault((f.charge, f.n[0] % 3, f.n[1], tuple(f.r), tuple(f.pr)), []).append(i)
    for i, f in enumerate(fields.f):
        c = tuple((np.array(f.charge) + v[k]).tolist())
        j = key.get((c, f.n[0] % 3, f.n[1], tuple(f.r), tuple(f.pr)), [])
        if j:
            assert len(j) == 1
            out[i] = j[0]
    fields.weak = out
    return out


def disjoint(edges, n):
    """Largest number of disjoint pairs (general graph), by the rank of a random skew matrix
    modulo a prime: equals 2 x the maximum matching with probability 1 - n / p."""
    p, rng = 2_147_483_629, np.random.default_rng(1)
    m = np.zeros((n, n), dtype=object)
    for i, j in edges:
        x = int(rng.integers(1, p))
        m[i, j], m[j, i] = x, p - x
    r = 0
    for c in range(n):
        k = next((i for i in range(r, n) if m[i, c]), None)
        if k is None:
            continue
        m[[r, k]] = m[[k, r]]
        inv = pow(int(m[r, c]), -1, p)
        for i in range(r + 1, n):
            if m[i, c]:
                m[i] = (m[i] - m[r] * (int(m[i, c]) * inv % p)) % p
        r += 1
    return r // 2


def pairs_by_k(order, n, fields, a, b, kmax):
    up = partner(fields)
    col = [a.index(up[j]) for j in b]
    out, last = {}, 0
    for k in range(kmax + 1):
        e = {tuple(sorted((i, col[j]))) for (i, j), o in order.items() if o <= k and i != col[j]}
        m = disjoint(e, n)
        if m > last:
            out[k], last = m, m
    return out


def step(fields, a, i):
    """<up| e_a |i> = sqrt(j (j + 1) - m (m + 1)) from the length of the a-string of the field i:
    exact for multiplets without repeated weights (1 for all minuscule ones, sqrt 2 in spin 1)."""
    t = zo.lowering(fields)[a]
    if not hasattr(fields, "down"):
        fields.down = [{j: i for i, j in u.items()} for u in fields.up]
    p, q, k = 0, 0, i
    while k in t:
        k, p = t[k], p + 1
    k = i
    while k in fields.down[a]:
        k, q = fields.down[a][k], q + 1
    return np.sqrt(p * (q + 1))


BIG = Counter()


def invariant(fields, mono, limit=20000):
    """zo.invariant with sparse matrices: the monomial appears in a singlet if and only if it is
    not a combination of the conditions "raising operators = 0" (least squares residual). A weight
    space over the limit counts as allowed, and is reported."""
    up = zo.lowering(fields)
    down = [{j: i for i, j in t.items()} for t in up]
    if not any(i in t or i in d for i in mono for t, d in zip(up, down, strict=True)):
        return True
    first = tuple(sorted(mono))
    space, todo = {first: 0}, [first]

    def swap(x, i, j):
        y = list(x)
        y.remove(i)
        y.append(j)
        return tuple(sorted(y))

    while todo:
        x = todo.pop()
        for t, d in zip(up, down, strict=True):
            for i in set(x):
                if i in t:
                    y = swap(x, i, t[i])
                    for j in set(y):
                        if j in d:
                            w = swap(y, j, d[j])
                            if w not in space:
                                space[w] = len(space)
                                todo.append(w)
        if len(space) > limit:
            BIG[fields.name] += 1
            return True
    image, r, c, v = {}, [], [], []
    for x, k in space.items():
        for a, t in enumerate(up):
            for i, m in Counter(x).items():
                if i in t:
                    r.append(image.setdefault((a, swap(x, i, t[i])), len(image)))
                    c.append(k)
                    v.append(m * step(fields, a, i))
    if not r:
        return True
    m = csr_matrix((v, (c, r)), shape=(len(space), len(image)))
    e = np.zeros(len(space))
    e[0] = 1
    return bool(lsqr(m, e, atol=1e-13, btol=1e-13, iter_lim=20 * len(space))[3] > 1e-5)


def adapt():
    dp.adapt()
    zo.invariant = invariant
    zo.sign = step
    zo.true_singlets, zo.pairs_by_k = true_singlets, pairs_by_k


def left_over(x, idx):
    """(Cartan directions left outside the hidden roots left, hidden roots left, roots with
    Standard Model charge left; the last must be the 8 gluons and W)."""
    m = x.q[idx].astype(float) @ np.kron(np.eye(4), ct.z.C)
    keep = (np.abs(x.v @ m.T) < 1e-6).all(1)
    val = {tuple(q) for q in x.q[idx].tolist()}
    have = {f.charge for f in x.f.f}
    for k in np.flatnonzero(keep):
        # zero weight of an adjoint: broken when q + root is a state (of the same multiplet)
        r = x.v[k]
        if any(tuple((np.array(q) + s * r).tolist()) in have for q in val for s in (1, -1)):
            keep[k] = False
    v = ct.embed(x.v)
    lab = np.abs(ct.labels(v, ct.frame(x.name))).max(1) > 0
    rk = 14 - np.linalg.matrix_rank(m, tol=1e-6 * np.abs(m).max())
    h = v[keep & ~lab]
    rr = np.linalg.matrix_rank(h, tol=1e-6) if len(h) else 0
    return int(rk - rr), int(len(h)), int((keep & lab).sum())


def eaten(x):
    """{type (>= its conjugate): pairs of chiral multiplets eaten by broken gauge bosons}."""
    fr = ct.frame(x.name)
    lab = ct.labels(ct.embed(x.v), fr)
    m = ~sm_mask(x.v, fr) & (np.abs(lab).max(1) > 0)
    c = ct.multiplets(lab[m].tolist(), [1] * int(m.sum())) if m.any() else {}
    out = {}
    for w, k in c.items():
        assert c.get(ct.bar(w), 0) == k, c
        if w == ct.bar(w):
            out[w] = k // 2 if w[2] % 2 else k
        elif w > ct.bar(w):
            out[w] = k
    return out


def study(r, kmax):
    name, unit = dp.register(r), r["charge unit"]
    x = fl.Flat(name)
    c = ct.total(ct.table(name, x.f.ch, -0.5))
    s = unit // 6
    o = -1 if c.get((1, 0, 1, s), 0) - c.get((0, 1, 1, -s), 0) == 3 else 1
    keep = ("row", "model", "group", "levels", "kY", "charge unit", "Y", "a, b, w", "hidden")
    out = {k: r[k] for k in keep}
    eat = eaten(x)
    pairs = {}
    for w, k in c.items():
        if w < ct.bar(w) or w == (0, 0, 0, 0):
            continue
        p = min(k, c.get(ct.bar(w), 0))
        if w == ct.bar(w):
            p = k // 2 if w[2] % 2 else k
        if p:
            pairs[w] = p
    out["pairs before breaking"] = {str(w): p for w, p in sorted(pairs.items(), reverse=True)}
    out["eaten"] = {str(w): k for w, k in eat.items()}
    if any(pairs.get(w, 0) < k for w, k in eat.items()):
        # fewer chiral pairs than broken bosons: some combination of the roots stays unbroken
        out["D-flat"] = "a larger group stays (too few Goldstone pairs)"
        out["ranks"], out["fractional without full rank"], out["extras"] = {}, [], None
        return out, x, None
    pairs = {w: p - eat.get(w, 0) for w, p in pairs.items() if p - eat.get(w, 0)}
    out["pairs"] = {str(w): p for w, p in sorted(pairs.items(), reverse=True)}
    out["fractional"] = [str(w) for w in pairs if dp.is_fractional(w, unit, o)]
    out["extras"] = sum(pairs.values()) - 1
    out["singlets"] = len(x.s)
    v = ct.embed(x.v)
    e, big = ct.embed(x.q), {}
    for nm, lev, a in ct.factors(v):  # largest label of a matter field under each simple factor
        big[f"{nm}({lev}) {len(big)}"] = int(round(np.abs(2 * e @ a.T / (a**2).sum(1)).max()))
    out["largest label by factor"] = big
    idx, msg = x.largest()
    if idx is None:
        out["D-flat"] = f"no set without root-related vevs ({msg})"
        return out, x, None
    idx, y = dp.exact(x, idx)
    out["fields in the set"] = len(idx)
    out["left (Cartan, hidden roots, SM roots)"] = left = left_over(x, idx)
    out["D-flat"] = "yes" if left[0] == 4 and left[2] == 8 else "set leaves too much"
    out["set"] = [int(i) for i in idx]
    out["|v|^2"] = [str(a) for a in y]
    ranks(out, x, idx, kmax, o)
    return out, x, idx


def ranks(out, x, idx, kmax, o):
    unit = out["charge unit"]
    rk = x.ranks(idx, kmax)
    eat = {literal_eval(w): k for w, k in out["eaten"].items()}
    res = {}
    for w, (a, b) in rk.items():
        t = literal_eval(w)
        two = 2 if t == ct.bar(t) and t[2] % 2 else 1
        res[w] = {"needed": a - two * eat.get(t, 0), "by k": b}
    out["ranks"] = res
    out["fractional without full rank"] = [
        w for w in out["fractional"] if max(res[w]["by k"].values(), default=0) < res[w]["needed"]
    ]
    out["top"] = dp.top(x, idx, unit, o)
    out["o"] = o
    out["monomials assumed invariant (weight space too large)"] = BIG[x.name]


def todo(table, flat, only=()):
    good = {}
    for t in open(flat, encoding="utf8"):
        r = json.loads(t)
        good[r["row"], *r["model"][1:]] = r["result"]
    seen = Counter()
    for t in open(table, encoding="utf8"):
        r = json.loads(t)
        k = r["row"], *r["model"][1:]
        if good.get(k) != "yes" or (only and r["row"] not in only) or seen[k]:
            continue
        seen[k] += 1
        r["co"] = [(2 * np.array(a) / (np.array(a) @ np.array(a))).tolist() for a in r["a, b, w"]]
        r["index"], r["frame"] = r["row"], "table"
        yield r


def main(table, flat, out, kmax=4, *only):
    adapt()
    for r in todo(table, flat, only):
        t0 = time.time()
        try:
            res, _, _ = study(r, int(kmax))
        except (AssertionError, RuntimeError) as e:
            res = {**{k: r[k] for k in ("row", "model", "kY")}, "error": repr(e)[:300]}
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(res) + "\n")
        hide = ("group", "Y", "a, b, w", "set", "|v|^2", "pairs before breaking", "levels", "o")
        show = {k: v for k, v in res.items() if k not in hide}
        print(json.dumps(show), round(time.time() - t0), "s",
              flush=True)  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:])
