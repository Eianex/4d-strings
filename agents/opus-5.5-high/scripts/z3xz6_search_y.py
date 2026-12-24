"""Filter 2 of task z3xz6-search on the classes kept by z3xz6_groups.py: nine (torsion, lift) models
each, spectrum by the index of z3xz6_index.py.

Colour test: some pair (whole A2 of level 2, whole A1 of level 2) with net 3 (3, 2) + 6 (3bar, 1)
and no other net coloured multiplet. Then all hypercharges that vanish on every root and on
Tr q with
k_Y <= 10/3 (complete search of z3xz6_sib_hyper.py) and exact net content.
lift l = 0, 1, 2: h, h + w, h - w; torsion: kappa of z3xz6_index.py (labels differ from those of
z3xz6_check_spectrum.py). Control on every model (relation of the sister thread), counted in `stat`:
left-handed fields = 3 x (charged vectors + 14) + 222.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.npz CASE GROUPS.json
  OUT.jsonl [FROM TO]
"""

import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import z3xz6_check_content as ct
import z3xz6_groups as gr
import z3xz6_index as zx
import z3xz6_sib_hyper as hy

hy.KMAX = 10 / 3 + 1e-5
NODES = 12000  # searches cut here are listed in OUT.open


class Spec(hy.Spec):
    def __init__(self, q, n, v):
        self.q, self.n, self.root = q, np.round(n).astype(int), v
        self.factors = ct.factors(v)
        _, s, t = np.linalg.svd(np.vstack([q, v]), full_matrices=False)
        self.span = t[s > 1e-6 * s[0]]
        _, s, t = np.linalg.svd(v @ self.span.T)
        k = int((s > 1e-6).sum())
        self.u = t[k:] @ self.span
        self.trace = self.n @ self.q @ self.u.T
        self.rank = k

    def entries(self, co):
        """As in the parent; keys away from rounding edges, and the weights with no charge at
        all, which
        the list of charged fields does not have (adjoints), are supplied."""
        lab = self.q @ np.array(co).T
        z = np.round(lab).astype(int)
        assert np.abs(lab - z).max() < 1e-4
        x, by = self.q @ self.u.T, defaultdict(list)
        for t, v, k in zip(z.tolist(), x, self.n.tolist(), strict=True):
            by[tuple(np.floor(v * 1e3 + 0.3123).astype(int))].append((v, tuple(t), k))
        out = defaultdict(dict)
        for key, rows in by.items():
            c = Counter()
            for _, t, k in rows:
                c[t] += k
            if np.abs(rows[0][0]).max(initial=0) < 1e-5:
                c[0, 0, 0] += 10**6
            c = ct.multiplets([(*t, 0) for t in c], list(c.values()))
            for t, k in c.items():
                out[t[:3]][key] = [rows[0][0], k]
        return out


def clean(q, case):
    """(charges without rounding noise, integers 72 q.b_i)."""
    b = zx.basis(case)
    z = np.round(72 * q @ b.T)
    x = z @ np.linalg.pinv(72 * b.T)
    assert np.abs(x - q).max(initial=0) < 1e-5
    return x, z.astype(np.int64)


def fields(m):
    """Left-handed charged fields of the index with equal charges added (entries can be 1/2)."""
    q, n = m.left_handed()
    q, key = clean(q, m.case)
    _, first, inv = np.unique(key @ zx.KEY, return_index=True, return_inverse=True)
    w = np.bincount(inv.ravel(), n)
    assert np.abs(w - np.round(w)).max() < 1e-6, "number of fields not integer"
    return q[first][w > 0.5], w[w > 0.5]


def fingerprint(x):
    """Number of fields for each value of (q^2, q.Tr q, sums over the fields of (q.q')^2, ^3 and ^4,
    sum over the roots of (q.r)^4): does not depend on the basis or on conjugation. Equal values are
    strong evidence for the same spectrum, not a proof."""
    t, g = x.n @ x.q, x.q @ x.q.T
    a = [np.einsum("ni,ni->n", x.q, x.q), x.q @ t / 10]
    a += [g**k @ x.n / 10 ** (k - 1) for k in (2, 3, 4)] + [((x.q @ x.root.T) ** 4).sum(1)]
    c = Counter()
    for k, m in zip(
        map(tuple, np.floor(np.column_stack(a) * 1e3 + 0.2718).astype(int).tolist()),
        x.n.tolist(),
        strict=True,
    ):
        c[k] += m
    return hash(tuple(sorted(c.items())))


def colour(net, co):
    """Cheap necessary test on the net numbers: weights of a, b, w."""
    q, n = net
    lab = np.round(q @ np.array(co).T).astype(int)
    d = Counter()
    for t, k in zip(map(tuple, lab.tolist()), n, strict=True):
        d[t] += k
        d[tuple(-a for a in t)] -= k
    nq = d[1, 0, 1]
    return abs(round(nq)) == 3 and round(d[1, 0, 0]) == -2 * round(nq)


def main(path, case, groups, out, lo=0, hi=10**9):
    d = np.load(path)
    rows, b, t0 = d["rows"], d["basis"], time.time()
    kept = json.load(open(groups, encoding="utf8"))["kept"][int(lo) : int(hi)]
    w, stat, seen = zx.class_vector(case).ravel(), Counter(), {}
    ky, fam = Counter(), Counter()
    for c, (i, name, _, triv) in enumerate(kept):
        if c % 50 == 0:
            zx.free_memory()
        h0, s = gr.shifts(rows[i], b)
        v = None
        for lift in range(3):
            h = h0 + (0, 1, -1)[lift] * w
            for kappa in range(3):
                m = zx.Model(case, h, s, kappa)
                if triv and m.gravitini(m.extra_susy()):
                    stat["N > 1"] += 1
                    continue
                stat["models, N = 1"] += 1
                if v is None:
                    v = clean(m.vectors()[0], case)[0]
                    f = ct.factors(v)
                    dummy = Spec(v, np.ones(len(v)), v)
                    fr = [
                        (k, co)
                        for k, co in dummy.frames()
                        if dummy.level(k[0], "A2") == 2 and dummy.level(k[1], "A1") == 2
                    ]
                    assert f and fr
                net = m.net()
                net = clean(net[0], case)[0], net[1]
                good = [x for x in fr if colour(net, x[1])]
                if c % 100 == 0:
                    assert zx.gs(case, *net) < 1e-6
                if not good:
                    continue
                stat["colour test"] += 1
                q, n = fields(m)
                stat["3 x (vectors + 14) + 222"] += round(n.sum()) == 3 * len(v) + 264
                x = Spec(q, n, v)
                fp = fingerprint(x)
                if fp in seen:
                    stat["repeated spectrum"] += 1
                    seen[fp].append([i, lift, kappa])
                    continue
                seen[fp] = [[i, lift, kappa]]
                stat["different spectra"] += 1
                for k, co in good:
                    e = hy.orient(x.entries(co))
                    if e is None:
                        continue
                    stat["frames searched"] += 1
                    z = hy.Search(e, x.trace, NODES)
                    stat["not complete"] += not z.full
                    if not z.full:
                        a = [case, i, lift, kappa, name, k, len(x.u), z.nodes, bool(z.found)]
                        with open(out + ".open", "a", encoding="utf8") as g:
                            g.write(json.dumps(a) + "\n")
                    if not z.found:
                        continue
                    ys = [
                        {
                            "kY": round(2 * y @ y, 5),
                            "free": len(g),
                            "y": (y @ x.u).tolist(),
                            "dirs": (g @ x.u).tolist(),
                        }
                        for y, g in sorted(z.found, key=lambda t: t[0] @ t[0])
                    ]
                    for y in ys:
                        ky[y["kY"], y["free"]] += 1
                    fam[name] += 1
                    r = {
                        "case": case,
                        "class": i,
                        "lift": lift,
                        "kappa": kappa,
                        "group": name,
                        "frame": k,
                        "co": [a.tolist() for a in co],
                        "fp": fp,
                        "Y": ys,
                        "vectors": len(v),
                        "fields": int(n.sum()),
                        "216 h": np.round(216 * h).astype(int).tolist(),
                        "216 s": np.round(216 * s).astype(int).tolist(),
                    }
                    assert np.abs(216 * h - r["216 h"]).max() < 1e-6
                    with open(out, "a", encoding="utf8") as g:
                        g.write(json.dumps(r) + "\n")
        if c % 100 == 0:
            print(c, len(kept), dict(stat), dict(ky), round(time.time() - t0), "s", flush=True)
    print(
        case, dict(stat), "k_Y, free directions:", dict(ky), dict(fam), round(time.time() - t0), "s"
    )
    with open(out + ".seen", "w", encoding="utf8") as g:
        json.dump(list(seen.items()), g)


if __name__ == "__main__":
    main(*sys.argv[1:])
