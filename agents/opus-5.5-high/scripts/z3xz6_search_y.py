"""Filter 2 of task z3xz6-search on the classes kept by z3xz6_groups.py: nine (torsion, lift) models
each, spectrum by the index of z3xz6_index.py.

Colour test: some pair (whole A2 of level 2, whole A1 of level 2) with net 3 (3, 2) + 6 (3bar, 1) and no
other net coloured multiplet. Then all hypercharges that vanish on every root and on Tr q with
k_Y <= 10/3 (complete search of z3xz6_sib_hyper.py) and exact net content.
lift l = 0, 1, 2: h, h + w, h - w; torsion: kappa of z3xz6_index.py (labels differ from those of
z3xz6_check_spectrum.py). Control on every model: left-handed charged fields = 3 x charged vectors + 222
(relation of the sister thread), counted in `stat`.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.npz CASE GROUPS.json OUT.jsonl [FROM TO]
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_check_content as ct
import z3xz6_groups as gr
import z3xz6_index as zx
import z3xz6_sib_hyper as hy

hy.KMAX = 10 / 3 + 1e-5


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


def fingerprint(x):
    t = x.n @ x.q
    a = np.column_stack([np.einsum("ni,ni->n", x.q, x.q), x.q @ t / 10])
    c = Counter()
    for k, m in zip(map(tuple, np.round(a, 4) + 0.0), x.n.tolist(), strict=True):
        c[k] += m
    return hash(tuple(sorted(c.items())))


def colour(net, co):
    """Cheap necessary test on the net numbers: weights of a, b, w."""
    q, n = net
    lab = np.round(q @ np.array(co).T).astype(int)
    big = np.abs(lab).max(0)
    if big[0] > 1 or big[1] > 1 or big[2] > 1:                 # octets are real, sextets and others not
        pass
    d = Counter()
    for t, k in zip(map(tuple, lab.tolist()), n, strict=True):
        d[t] += k
        d[tuple(-a for a in t)] -= k
    nq = d[1, 0, 1]
    return abs(round(nq)) == 3 and round(d[1, 0, 0]) == -2 * round(nq)


def main(path, case, groups, out, lo=0, hi=10**9):
    d = np.load(path)
    rows, b, t0 = d["rows"], d["basis"], time.time()
    kept = json.load(open(groups, encoding="utf8"))["kept"][int(lo):int(hi)]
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
                    v, _ = m.vectors()
                    f = ct.factors(v)
                    dummy = Spec(v, np.ones(len(v)), v)
                    fr = [(k, co) for k, co in dummy.frames()
                          if dummy.level(k[0], "A2") == 2 and dummy.level(k[1], "A1") == 2]
                    assert f and fr
                net = m.net()
                good = [x for x in fr if colour(net, x[1])]
                if c % 100 == 0:
                    assert zx.gs(case, *net) < 1e-6
                if not good:
                    continue
                stat["colour test"] += 1
                q, n = m.left_handed()
                stat["3 x vectors + 222"] += round(n.sum()) == 3 * len(v) + 222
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
                    z = hy.Search(e, x.trace, 100000)
                    stat["not complete"] += not z.full
                    if not z.found:
                        continue
                    ys = [{"kY": round(2 * y @ y, 5), "free": len(g), "y": (y @ x.u).tolist(),
                           "dirs": (g @ x.u).tolist()}
                          for y, g in sorted(z.found, key=lambda t: t[0] @ t[0])]
                    for y in ys:
                        ky[y["kY"], y["free"]] += 1
                    fam[name] += 1
                    r = {"case": case, "class": i, "lift": lift, "kappa": kappa, "group": name,
                         "frame": k, "co": [a.tolist() for a in co], "fp": fp, "Y": ys,
                         "vectors": len(v), "fields": int(n.sum()),
                         "216 h": np.round(216 * h).astype(int).tolist(),
                         "216 s": np.round(216 * s).astype(int).tolist()}
                    assert np.abs(216 * h - r["216 h"]).max() < 1e-6
                    with open(out, "a", encoding="utf8") as g:
                        g.write(json.dumps(r) + "\n")
        if c % 100 == 0:
            print(c, len(kept), dict(stat), dict(ky), round(time.time() - t0), "s", flush=True)
    print(case, dict(stat), "k_Y, free directions:", dict(ky), dict(fam), round(time.time() - t0), "s")
    with open(out + ".seen", "w", encoding="utf8") as g:
        json.dump(list(seen.items()), g)


if __name__ == "__main__":
    main(*sys.argv[1:])
