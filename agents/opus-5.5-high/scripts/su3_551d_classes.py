# ruff: noqa: E501
"""Matter parities of a content that keep a hidden SU(3), with everything SU(3)-neutral and even switched on (task 551d-su3, steps 0 and 1).

Parities: a2cubed_filters_all.characters of order 2, cubic top with light phases, trivial on the SU(3) roots. Vevs: even neutral fields of label 0 under SU(3).
D = 0 by linear programme with one component per hidden multiplet, every U(1) of rank - 4 - 2 broken, so that no off-diagonal hidden D term is left and only SU(3) stays.
Classes: orbits of the reflections by the other neutral hidden roots; then equal numbers. Ceiling: b565_ceiling.Ceiling up to K vevs plus the pairs of SU(3) triplets.
Anomalies: the Fayet-Iliopoulos vector is compared with the mixed anomalies (one axion), with the eight states of the octet.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY OUT.json [K]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_alist_walk as aw
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import b565_ceiling as bc
import numpy as np
from scipy.optimize import linprog


def su3(r):
    """The two simple roots of the hidden SU(3) and the other positive neutral hidden roots (rows of r.hroots without hypercharge)."""
    rt = [np.array(z) for z, y, _ in aw.roots(r)[0] if not y]
    link = lambda a, b: bool(a @ r.g @ b)  # noqa: E731
    out = []
    left = list(range(len(rt)))
    while left:
        comp, todo = set(), [left[0]]
        while todo:
            i = todo.pop()
            if i in comp:
                continue
            comp.add(i)
            todo += [j for j in left if link(rt[i], rt[j])]
        left = [i for i in left if i not in comp]
        out.append([rt[i] for i in sorted(comp)])
    three = [z for z in out if len(z) == 3]
    assert len(three) == 1, [len(z) for z in out]
    z = three[0]
    known = {tuple(a) for a in z}
    simple = [a for a in z if not any(tuple(a - b) in known for b in z)]
    assert len(simple) == 2
    return simple, [a for y in out if y is not z for a in y]


def labels(r, s):
    """Dynkin labels of every state under the simple roots s."""
    return np.stack([r.dynkin(a) for a in s], 1)


def trace(v):
    """Tr q over all left-handed states, with the eight states of each octet; also what the file gives."""
    r = v.ru
    q = r.q.astype(np.int64)
    t = q.sum(0)
    add = np.zeros_like(t)
    for k in r.by["octet"]:
        n = len(r.mult[k])
        assert n in (7, 8), n
        if n == 7:
            z = next(i for i in r.mult[k] if not r.sm[i, :3].any())
            add = add + q[z]
    return t + add, t


def anomalies(v, s):
    """Mixed anomalies sum 2T q for SU(3)_c, SU(2)_w, hidden SU(3) and the other hidden roots: each over level, relative to Tr q."""
    r = v.ru
    t, _ = trace(v)
    out = {}
    for name, a in (("SU(3)c", r.a), ("SU(2)w", r.wk), *((f"hidden {i}", x) for i, x in enumerate(s))):
        w = r.dynkin(a)
        x = (w**2 @ r.q.astype(np.int64)).astype(float)                      # sum over states of weight^2 q = 2 * 2T q / ... same factor for every group
        level = 2 * 432**2 / float(a @ r.g @ a)
        i = np.abs(t).argmax()
        out[name] = {"level": level, "ratio to Tr q": float(x[i] / t[i]), "not parallel": float(np.abs(x - t * x[i] / t[i]).max())}
    return out


class Flat:
    def __init__(self, v, s):
        self.v, self.s, r = v, s, v.ru
        t, _ = trace(v)
        ch = np.linalg.cholesky(r.g.astype(float))
        lab = labels(r, s)
        self.keys = [k for k, i in r.neutral.items() if not lab[i].any()]
        a = r.q[[r.neutral[k] for k in self.keys]] / 432 @ ch
        b = np.linalg.svd(a, full_matrices=False)
        w = b[2][b[1] > 1e-8].T
        self.a, self.t = dict(zip(self.keys, a @ w, strict=True)), t / 432 @ ch @ w
        self.out = float(np.abs(t / 432 @ ch - self.t @ w.T).max())
        self.rank = w.shape[1]

    def point(self, keys, tries=60, seed=0):
        """|v|^2 with one component per multiplet and every U(1) broken, or None."""
        rng, m = np.random.default_rng(seed), {}
        for k in keys:
            m.setdefault(k[0], []).append(k)
        for _ in range(tries if any(len(z) > 1 for z in m.values()) else 1):
            on = [z[rng.integers(len(z))] for z in m.values()]
            a = np.array([self.a[k] for k in on])
            n = len(on)
            o = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a.T, a.T, self.t[:, None]], b_eq=np.zeros(a.shape[1]), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if o.status:
                continue
            x = [i for i in range(n) if o.x[i] > 1e-6]
            if np.linalg.matrix_rank(a[x], 1e-8) == self.rank:
                return [on[i] for i in x]
        return None


class Ceiling(bc.Ceiling):
    """The same with the finder restricted to SU(3)-neutral fields: `even` is already the restricted list."""

    def triplets(self, lab):
        r = self.v.ru
        up = [(k, i) for k, i in r.neutral.items() if tuple(lab[i]) == (1, 0)]
        dn = [(k, i) for k, i in r.neutral.items() if tuple(lab[i]) == (-1, 0)]
        lo = self.low([up, dn], 1)
        n = len(up)
        assert n == len(dn)
        by = {}
        for k in range(1, self.k + 1):
            by[k] = n - ce.rank(np.where(lo <= k, self.fill(lo), 0))
        return {"pairs": n, "without mass, by order": by, "orders": lo.tolist()}


def main(key, out, k=6):
    t0, v, k = time.time(), pr.Vac(key), int(k)
    r = v.ru
    s, rest = su3(r)
    lab = labels(r, s)
    print(key, "hidden SU(3) simple roots", [a.tolist() for a in s], "other neutral hidden roots", len(rest))
    print("anomalies", anomalies(v, [*s, *rest]))
    t, t7 = trace(v)
    print("trace: largest change by the eighth octet state / largest entry", np.abs(t - t7).max() / np.abs(t).max())
    fl = Flat(v, s)
    print("SU(3) singlets", len(fl.keys), "rank", fl.rank, "Tr q outside", fl.out, flush=True)
    cubic = [z for z in v.cubic if all(q[2] != z[2] or q[0] == z[0] or q[1] == z[1] or q == z for q in v.cubic)]
    print("cubic tops", v.cubic)
    keys = sorted(r.top)
    q = np.array([r.q[r.top[a]] for a in keys])
    at = {(a[0], tuple(x)): i for i, (a, x) in enumerate(zip(keys, q, strict=True))}
    perm = []
    for a in rest:
        w = 2 * (q @ r.g @ a) // (a @ r.g @ a)
        perm.append(np.array([at[(b[0], tuple(x - n * a))] for b, x, n in zip(keys, q, w, strict=True)]))
    ch = [z for z in al.characters(v.c, 2) if al.TYPE.get((2, z[1], z[2]))]
    count, orb, rows = Counter(), {}, []
    for chi, _, _ in ch:
        val, even = al.even(v.c, chi, 2)
        x = {a: int(val[i]) for a, i in v.c.top.items()}
        # trivial on the SU(3) roots: equal phase inside every triplet
        tri = {}
        for a, i in r.neutral.items():
            if lab[i].any():
                w = q[keys.index(a)]
                p = 3 * w - lab[i] @ np.array([[2, 1], [1, 2]]) @ np.array(s)
                tri.setdefault((a[0], tuple(p.tolist())), set()).add(x[a])
        if any(len(z) > 1 for z in tri.values()):
            count["breaks SU(3)"] += 1
            continue
        ph = ce.phases(v.c, val, 2)
        tops = [z for z in cubic if (x[z[0]], x[z[1]], x[z[2]]) == (ph["Q"], ph["u"], ph["Hu"])]
        if not tops:
            count["no cubic top"] += 1
            continue
        ev = [a for a, _ in even if a in fl.a]
        on = fl.point(ev)
        if on is None:
            count["no D = 0 with every U(1) broken"] += 1
            continue
        count["kept"] += 1
        a = tuple(x[b] for b in keys)
        if a in orb:
            rows[orb[a]]["characters"] += 1
            continue
        todo, orb[a] = [a], len(rows)
        while todo:
            b = np.array(todo.pop())
            for p in perm:
                z = tuple(b[p].tolist())
                if z not in orb:
                    orb[z] = len(rows)
                    todo.append(z)
        c = Ceiling(v, val, [(b, None) for b in ev], k, 2, {})
        c3 = c.triplets(lab)
        st = c.study(tops)
        w = [len(c.f.terms([], d)) for d in range(3, 7)]
        rows.append({"key": key, "chi": chi.tolist(), "characters": 1, "even SU(3) singlets": len(ev), "W of degree 3 to 6": w, "phases": ph, "tops": tops, "D = 0": [list(b) for b in on], "SU(3) matter": c3, **{a: b for a, b in st.items() if a != "even fields"},
                     "parities": {f"{n}{p}": m for (n, p), m in sorted(Counter((r.name[b], x[b]) for b in keys if r.name[b] != "1").items())}})
        z = rows[-1]
        t = {str(a): (b["pairs"], "mu", b["mu by H_d"], "up", list(b["up rank by order"].values())) for a, b in st["tops"].items()}
        print(len(rows) - 1, "even", len(ev), "W", w, "SU(3)", list(c3["without mass, by order"].values()), "pairs", st["pairs"], st["pairs by order"], "top", t, "yuk", list(st["ranks up, down, lepton with generic Higgs, by order"].values()), "LHN", st["L H_u N by order"], z["parities"], round(time.time() - t0), "s", flush=True)
    print(dict(count), "orbits", len(rows), [z["characters"] for z in rows])
    with open(out, "w", encoding="utf8") as h:
        json.dump(rows, h, separators=(",", ":"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
