# ruff: noqa: E501
"""Is there a vacuum F = D = 0 with every parity-even neutral field on, for an open set of coefficients? A rank, no search (parity-ceiling, second part).

At a general point phi with D = 0 for every hidden generator, F(phi; a) = 0 is linear in the coefficients a of the hidden invariants of W (one random invariant for each set of
multiplets: a restricted family is enough). If it has a solution a with W cut at degree N and there the image of
W'' contains the image of dF/da (the criterion of task generic-count), every small change of these coefficients moves the solution instead of killing it: vacua of the cut W exist for
an open set of coefficients (F = 0 alone for a dense set, the condition being algebraic). If W'' has rank n - dim(orbit) as well, the solution is isolated and also survives small
terms of any higher degree. It says nothing about the actual coefficients of the string, nor about the size of the vevs.
Run: python FILE DEFS.json CLASSES.json DEG [CLASS,...]     (CLASSES of parity_ceiling_close.py classes; the answer is written there)
"""

import json
import sys
import time
from collections import Counter
from math import factorial, prod
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import lean_m11 as lm
import lean_m11_parity as lp
import numpy as np
import parity_ceiling_close as pc
import parity_ceiling_sets as ps  # noqa: F401  (hidden kernels with small memory)
import protected_two_all_on as po


def invariants(m, t, deg, seed):
    """{degree: [(monomials, coefficients)]}: one invariant for each set of multiplets."""
    st, f = t.v.st, m.f
    ten, out, skipped = rt.Tensors(f, seed), {}, 0
    for d in range(3, deg + 1):
        by = {}
        for x in st.monomials((), np.zeros(22, int), d, d):
            ids, cc = [st.v[k][0] for k in x], [st.v[k][1] for k in x]
            o = sorted(range(d), key=lambda k: ids[k])
            if f.rule_n(ids, [st.vq[k] for k in x]):
                by.setdefault(tuple(ids[k] for k in o), []).append((x, tuple(cc[k] for k in o)))
        out[d] = []
        for ids, xs in by.items():
            if any(ten.kernel(k, tuple(f.mult[i]["hid"][k] for i in ids)) is None for k in range(len(f.factors))):
                skipped += 1
                continue
            same = prod(factorial(n) for n in Counter(ids).values())
            z = [(x, ten(ids, cc) * same / prod(factorial(n) for n in Counter(x).values())) for x, cc in xs]
            z = [(x, c) for x, c in z if c]
            if z:
                out[d].append((np.array([x for x, _ in z]), np.array([c for _, c in z])))
    return out, skipped


def derivatives(x, c, v):
    n, d, y = len(v), x.shape[1], v[x]
    g, h = np.zeros(n, complex), np.zeros((n, n), complex)
    for i in range(d):
        np.add.at(g, x[:, i], c * np.delete(y, i, 1).prod(1))
        for j in range(d):
            if i != j:
                np.add.at(h, (x[:, i], x[:, j]), c * np.delete(y, [i, j], 1).prod(1))
    return g, h


def rank(a, tol=1e-9):
    s = np.linalg.svd(a, compute_uv=False)
    k = int((s > tol * s[0]).sum())
    return k, [float(s[k - 1] / s[0]), float(s[k] / s[0]) if k < len(s) else 0.0]


def main(defs, out, deg, which=None):
    _, g, m = lp.start(defs)
    h, p, deg = lm.Hidden(g.f, g), Path(out), int(deg)
    t, b = pc.generators(g, h)
    res = json.loads(p.read_text(encoding="utf8"))
    for c in res["classes"]:
        if which and str(c["class"]) not in which.split(","):
            continue
        t0 = time.time()
        m.symmetry([(np.array(c["chi"], dtype=object), 2)])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        e = po.First(m, min(deg, 4))
        po.deeper(e.v.st, deg)
        inv, skipped = invariants(m, e, deg, 1)
        on = np.array([m.ph[j] == (0,) for j in g.s])
        pos = [g.s.index(i) for i in m.vev]
        r = c["vacuum, rank test"] = {"invariants left out": skipped}
        for seed in range(2):
            rng = np.random.default_rng(seed)
            z = rng.normal(size=(2, len(g.s)))
            v, d = pc.descend(t, b, (z[0] + 1j * z[1]) * on / 8, 200)
            if d > 1e-9:
                r["no D = 0"] = d
                break
            v = v / np.abs(v).max()
            orbit = np.array([x @ v for x in t] + [x[np.ix_(g.s, g.s)] @ v for _, y, x in h.ops if not y] + [x[np.ix_(g.s, g.s)].T @ v for _, y, x in h.ops if not y])[:, pos]
            orbit = orbit[np.abs(orbit).max(1) > 1e-12]
            dim, _ = rank(orbit)
            v = v[pos]
            gs, hs, deg_of = [], [], []
            for n in range(3, deg + 1):
                for x, k in inv[n]:
                    a, w = derivatives(x, k, v)
                    s = np.abs(a).max()
                    gs.append(a / s)
                    hs.append(w / s)
                    deg_of.append(n)
                if not gs:
                    continue
                a = np.array(gs).T
                leak = float(np.abs(orbit @ a).max())
                _, s, vh = np.linalg.svd(a)
                k = int((s > 1e-9 * s[0]).sum())
                null = vh[k:].conj()
                o = {"invariants": len(gs), "rank of dF/da": k, "fields minus gauge directions": len(pos) - dim, "free coefficients left by F = 0": len(null), "gauge invariance": leak}
                if len(null):
                    q = null.T @ (rng.normal(size=len(null)) + 1j * rng.normal(size=len(null)))
                    o["invariants forced to zero"] = int((np.abs(q) < 1e-9 * np.abs(q).max()).sum())
                    w2 = np.einsum("k,kij->ij", q, np.array(hs))
                    kh, gap = rank(w2)
                    both, _ = rank(np.c_[w2 / np.abs(w2).max(), a])
                    o |= {"rank of W''": kh, "gap": gap, "flat directions": len(pos) - dim - kh, "vacuum for an open set of coefficients": both == kh and o["invariants forced to zero"] == 0}
                r[f"seed {seed}, degree {n}"] = o
        print("class", c["class"], len(pos), "fields", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB")
        for k, o in r.items():
            print("   ", k, o, flush=True)
        p.write_text(json.dumps(res) + "\n", encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])
