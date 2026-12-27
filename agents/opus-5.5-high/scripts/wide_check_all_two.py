# ruff: noqa: E501
# isort: skip_file
r"""wide-check-all, step 4 (ADDED after the criteria, only for the contents that steps 1 to 3 leave as `not found`): several components in one hidden multiplet.

Components of one multiplet are switched on together only if no two of them differ by a root. Then every root part of D vanishes term by term, whatever the
sizes and phases, and the Cartan part is solved in fractions: D = 0 is exact. What is left unbroken now needs the matrices: weights could combine.
Matrices: simple raising operators with all entries 1 on a multiplet whose weights have simple labels -1, 0, 1 (minuscule; checked through the commutators),
the rest by commutators. Other multiplets are kept off. Unbroken algebra = kernel of X -> X v on all fields (floating point; the smallest kept and the
largest dropped singular values are stored).
Run: python FILE WIDE.json|WIDE2.json KEY FIELDS.json OUT.jsonl [draws]
"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import wide_check_all as wa
import wide_check as wc
import wide_check_flat as wf


class Algebra:
    def __init__(self, c):
        self.c = c
        v = np.random.default_rng(1).integers(-(10**6), 10**6, 22)
        pos = [tuple(r.tolist()) for r in c.roots if int(c.ip(r, v)) > 0]
        keys = set(pos)
        self.simple = [r for r in pos if not any(tuple(x - y for x, y in zip(r, s, strict=True)) in keys for s in pos)]
        self.how, todo = {s: None for s in self.simple}, list(self.simple)  # root = (simple, smaller root)
        for r in todo:
            for s in self.simple:
                z = tuple(x + y for x, y in zip(r, s, strict=True))
                if z in keys and z not in self.how:
                    self.how[z] = (s, r)
                    todo.append(z)
        assert set(self.how) == keys
        self.pos = pos

    def matrices(self, ws):
        """{root: matrix} on the weights ws (row = from, column = to), or None if not minuscule."""
        at, n, c = {w: i for i, w in enumerate(ws)}, len(ws), self.c
        for s in self.simple:
            for w in ws:
                if abs(2 * int(c.ip(np.array(w), np.array(s)))) > int(c.ip(np.array(s), np.array(s))):
                    return None
        e = {}
        for s in self.simple:
            m = np.zeros((n, n))
            for w, i in at.items():
                j = at.get(tuple(x + y for x, y in zip(w, s, strict=True)))
                if j is not None:
                    m[i, j] = 1
            e[s] = m
        for a in self.simple:
            for b in self.simple:
                k = e[a] @ e[b].T - e[b].T @ e[a]
                want = np.diag([-2 * int(c.ip(np.array(w), np.array(a))) / int(c.ip(np.array(a), np.array(a))) for w in ws]) if a == b else 0 * k
                assert np.abs(k - want).max() < 1e-9
        for r in self.pos:
            self.build(r, e)
        return e | {tuple(-x for x in r): e[r].T for r in self.pos}

    def build(self, r, e):
        if r not in e:
            s, t = self.how[r]
            self.build(t, e)
            e[r] = e[s] @ e[t] - e[t] @ e[s]
        return e[r]


def study(c, tries=300, seed=2):
    p, alg = wa.Search(c, []), Algebra(c)
    rng, fields = np.random.default_rng(seed), []
    roots = {tuple(r.tolist()) for r in c.roots}
    for z, ok, n in p.multiplets():
        whole = next(m for m in p.connected(p.by[z]) if ok[0] in m)
        m = alg.matrices(sorted(whole))
        if m is not None:
            fields += [(z, sorted(whole), ok, m)] * n
    t = c.q.astype(object).sum(0)
    base, g = np.array(wc.le.hnf(c.q.tolist()), dtype=object), c.g.astype(object)
    best = (99,)
    for k in range(tries):
        w = []
        for f, (_, _, ok, _) in enumerate(fields):
            s = []
            for i in rng.permutation(len(ok)):
                if all(tuple(x - y for x, y in zip(ok[i], q, strict=True)) not in roots for q in s):
                    s.append(ok[i])
            w += [(f, q) for q in s]
        a = np.array([q for _, q in w], dtype=object) @ g @ base.T
        on = wa.largest(a, -(t @ g @ base.T))
        if on is None or c.rank - wa.rank([w[i][1] for i in on[0]]) != 4:
            continue
        x = wf.exact(a[on[0]], -(t @ g @ base.T), on[1])
        if x is None:
            continue
        w = [w[i] for i in on[0]]
        s = sum((y * np.array(q, dtype=object) for y, (_, q) in zip(x, w, strict=True)), np.zeros(22, dtype=object))
        assert not any(s + t) and min(x) > 0
        # X = Cartan (dual basis) + sum of roots; one row per generator
        rows = [[] for _ in range(c.rank + len(c.roots))]
        for f in sorted({f for f, _ in w}):
            _, whole, _, m = fields[f]
            v = np.zeros(len(whole))
            for y, (h, q) in zip(x, w, strict=True):
                if h == f:
                    v[whole.index(q)] = float(y) ** 0.5
            lab = np.array(whole, dtype=float) @ c.g.astype(float) @ base.astype(float).T / wc.D**2
            for i in range(c.rank):
                rows[i].append(lab[:, i] * v)
            for i, r in enumerate(c.roots):
                rows[c.rank + i].append(v @ m[tuple(r.tolist())])
        sv = np.linalg.svd(np.array([np.concatenate(r) for r in rows]), compute_uv=False)
        left = int((sv < 1e-7 * sv[0]).sum()) + max(0, c.rank + len(c.roots) - len(sv))
        best = min(best, (left, k))
        if left == 12:
            return {"result": "found, step 4", "draw": k, "vevs": len(w), "generators left": left, "singular values, smallest kept and largest dropped, over the largest": [float(sv[-13] / sv[0]), float(sv[-12] / sv[0])],
                    "point": [{"charge": [y // 2 for y in q], "|v|^2": str(y2), "sector": wa.sector(fields[f][0]), "field": f} for (f, q), y2 in zip(w, x, strict=True)]}
    return {"result": "not found", "draws": tries, "fewest generators left": best[0]}


def full(c, starts=40, seed=3):
    """Step 5, numerical: every singlet component of every minuscule multiplet free and complex, all D terms at once (Gauss-Newton)."""
    p, alg, fields = wa.Search(c, []), Algebra(c), []
    for z, ok, n in p.multiplets():
        whole = sorted(next(m for m in p.connected(p.by[z]) if ok[0] in m))
        m = alg.matrices(whole)
        if m is not None:
            fields += [(whole, [whole.index(q) for q in ok], m)] * n
    size = sum(len(w) for w, _, _ in fields)
    t = c.q.sum(0).astype(float) / wc.D
    base = np.array(wc.le.hnf(c.q.tolist()), dtype=float) / wc.D
    g = c.g.astype(float)
    lab = np.vstack([np.array(w, float) / wc.D for w, _, _ in fields]) @ g @ base.T
    xi = t @ g @ base.T / 100  # |v|^2 in units of Tr q / 100
    on, at = [], 0
    em = np.zeros((len(alg.pos), size, size))
    for w, ok, m in fields:
        on += [at + i for i in ok]
        for i, r in enumerate(alg.pos):
            em[i, at : at + len(w), at : at + len(w)] = m[r]
        at += len(w)
    em = em[:, on][:, :, on]
    lab = lab[on]
    n, rng, best = len(on), np.random.default_rng(seed), None
    ev, od = em + em.transpose(0, 2, 1), em - em.transpose(0, 2, 1)

    def fun(v):
        x, y = v[:n], v[n:]
        f = np.concatenate([(x * x + y * y) @ lab + xi, ((x @ ev) * x).sum(1) / 2 + ((y @ ev) * y).sum(1) / 2, (x @ od) @ y])
        j = np.vstack([np.hstack([2 * x * lab.T, 2 * y * lab.T]), np.hstack([x @ ev, y @ ev]), np.hstack([od @ y, x @ od])])
        return f, j

    v = rng.normal(size=2 * n)  # derivative tested once
    f, j = fun(v)
    d = rng.normal(size=2 * n)
    num = (fun(v + 1e-6 * d)[0] - fun(v - 1e-6 * d)[0]) / 2e-6
    assert np.abs(num - j @ d).max() < 1e-5 * np.abs(num).max(), "derivative"
    for k in range(starts):
        v = rng.normal(size=2 * n) * 0.3
        for _ in range(300):
            f, j = fun(v)
            if np.abs(f).max() < 1e-13:
                break
            step = np.linalg.lstsq(j, -f, rcond=1e-10)[0]
            a = 1.0
            while a > 1e-6 and (fun(v + a * step)[0] ** 2).sum() >= (f**2).sum():
                a /= 2
            v = v + a * step
            if a <= 1e-6:
                break
        f, j = fun(v)
        z = v[:n] + 1j * v[n:]
        # generators on the singlet components; a generator that leads out of them (Standard Model charge) is counted by weights: SM roots only survive
        x = np.vstack([z * lab.T, np.einsum("a,rab->rb", z, em), np.einsum("a,rba->rb", z, em)])
        hid = [i for i, r in enumerate(alg.pos) if not c.labels(np.array(r)).any()]
        m = len(lab.T)
        x = x[[*range(m), *(m + i for i in hid), *(m + len(alg.pos) + i for i in hid)]]
        sv = np.linalg.svd(x, compute_uv=False)
        left = len(x) - int((sv > 1e-6 * sv[0]).sum())
        js = np.linalg.svd(j, compute_uv=False)
        r = (float(np.abs(f).max()), left, k, int((js > 1e-8 * js[0]).sum()))
        if best is None or (r[0] > 1e-10, r[1], r[0]) < (best[0] > 1e-10, best[1], best[0]):
            best = r
    return {"starts": starts, "components": n, "largest |D| (Tr q / 100)": best[0], "hidden and Cartan generators left (4 = only the Standard Model)": best[1], "start": best[2], "rank of dD, equations not identically zero": [best[3], m + 2 * len(hid)]}


def main(path, key, fields, out, tries="300"):
    wc.definition = lambda k: wa.definition(path, k)
    pub = wc.published(key, fields)
    for t in range(3):
        c = wc.Content(key, 0, t)
        if min(wc.compare(c, pub)) == 0:
            break
    else:
        sys.exit("no match")
    t = c.q.astype(object).sum(0)
    rec = {"key": key, "Tr q . Tr q": str(Fr(int(t @ c.g.astype(object) @ t), wc.D**2)), **study(c, int(tries))}
    if rec["result"] == "not found":
        rec["step 5, numerical"] = full(c)
    with Path(out).open("a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(rec) + "\n")
    print({k: v for k, v in rec.items() if k != "point"}, round(wc.memory()), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
