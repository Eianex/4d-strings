# ruff: noqa: E501
"""Is there a vacuum F = D = 0 with every parity-even neutral field on, for an open set of coefficients? A rank, no search (parity-ceiling, second part).

At a general point phi with D = 0 for every hidden generator, F(phi; a) = 0 is linear in the coefficients a of the hidden invariants of W (one random invariant for each set of
multiplets: a restricted family is enough). If it has a solution a with W cut at degree N and there the image of
W'' contains the image of dF/da (the criterion of task generic-count), every small change of these coefficients moves the solution instead of killing it: vacua of the cut W exist for
an open set of coefficients (F = 0 alone for a dense set, the condition being algebraic). If W'' has rank n - dim(orbit) as well, the solution is isolated and also survives small
terms of any higher degree. It says nothing about the actual coefficients of the string, nor about the size of the vevs.
With SETS.jsonl (parity_ceiling_sets.py) the same on the fields of each found set: phi is a general vev on them, F is asked of ALL even fields, and D = 0
is asked of its orbit (F = 0 and all ranks are the same along the complexified gauge orbit, so the D = 0 point may have more components on).
Run: python FILE DEFS.json CLASSES.json DEG [CLASS,...]     (CLASSES of parity_ceiling_close.py classes; the answer is written there)
     python FILE DEFS.json CLASSES.json DEG CLASS SETS.jsonl OUT.jsonl [ZEROS.json]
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


def invariants(m, t, deg, seed, zeros=None):
    """{degree: [(monomials, coefficients)]}: one invariant for each set of multiplets. zeros: monomials (names) whose coefficient is exactly zero; the invariant is then taken
    among the combinations that respect them, and dropped if there is none."""
    st, f = t.v.st, m.f
    ten, out, skipped = rt.Tensors(f, seed), {}, 0
    more = [rt.Tensors(f, 100 + k) for k in range(8)] if zeros else []
    zeros, seen = {tuple(sorted(z)) for z in zeros or ()}, set()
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
            nil = [k for k, (x, _) in enumerate(z) if tuple(sorted(m.name(m.vev[i]) for i in x)) in zeros]
            if nil:
                seen |= {tuple(sorted(m.name(m.vev[i]) for i in z[k][0])) for k in nil}
                e = np.array([[u(ids, cc) * same / prod(factorial(n) for n in Counter(x).values()) for x, cc in xs] for u in more])
                _, sv, vh = np.linalg.svd(e, full_matrices=False)
                e = vh[: int((sv > 1e-9 * max(sv[0], 1e-30)).sum())]
                _, sv, vh = np.linalg.svd(e[:, nil].T)
                free = vh[int((sv > 1e-9).sum()) :].conj()
                y = np.random.default_rng(seed).normal(size=len(free)) @ free @ e if len(free) else np.zeros(len(xs))
                z = [(x, complex(c) if abs(c) > 1e-9 else 0) for (x, _), c in zip(z, y, strict=True)]
            z = [(x, c) for x, c in z if c]
            if z:
                out[d].append((np.array([x for x, _ in z]), np.array([c for _, c in z])))
    if zeros:
        print("exact zeros given", len(zeros), "found among the monomials", len(seen), "invariants left", {d: len(v) for d, v in out.items()}, flush=True)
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


OPEN = "vacuum for an open set of coefficients"


def solve(gs, hs, use, rng):
    a = np.array(gs).T
    _, s, vh = np.linalg.svd(a)
    k = int((s > 1e-9 * s[0]).sum())
    null = vh[k:].conj()
    o = {"rank of dF/da": k, "free coefficients left by F = 0": len(null)}
    if len(null):
        q = null.T @ (rng.normal(size=len(null)) + 1j * rng.normal(size=len(null)))
        o["invariants forced to zero"] = int((np.abs(q) < 1e-9 * np.abs(q).max()).sum())
        w2 = np.einsum("k,kij->ij", q, np.array(hs))[:, use]
        kh, gap = rank(w2)
        both, _ = rank(np.c_[w2 / np.abs(w2).max(), a])
        o |= {"rank of W''": kh, "gap": gap, "equations too many": both - kh, OPEN: both == kh and o["invariants forced to zero"] == 0}
    return o


def main(defs, out, deg, which=None, sets=None, answer=None, zeros=None):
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
        inv, skipped = invariants(m, e, deg, 1, zeros and json.loads(Path(zeros).read_text(encoding="utf8")))
        on = np.array([m.ph[j] == (0,) for j in g.s])
        pos = [g.s.index(i) for i in m.vev]
        tasks = [("all even fields", None)]
        if sets:
            got = [json.loads(x) for x in Path(sets).read_text(encoding="utf8").splitlines()]
            tasks = [(f"line {i}: {x['asked']} K {x['K']} mode {x['mode']}", set(x["set"])) for i, x in enumerate(got) if x["class"] == c["class"] and "set" in x]
        for label, chosen in [("all even fields", None)] * bool(zeros) + tasks:
            r = {"set": label, "invariants left out": skipped}
            test(g, h, m, t, b, inv, deg, on if chosen is None else np.array([m.name(j) in chosen for j in g.s]), pos, r, chosen is None)
            if answer:
                with open(answer, "a", encoding="utf8") as fo:
                    fo.write(json.dumps({"class": c["class"]} | r) + "\n")
            else:
                c["vacuum, rank test"] = r
            print("class", c["class"], len(pos), "fields", label, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB")
            for k, o in r.items():
                print("   ", k, o, flush=True)
        if not answer:
            p.write_text(json.dumps(res) + "\n", encoding="utf8")


def test(g, h, m, t, b, inv, deg, on, pos, r, everything):
    for seed in range(2):
        rng = np.random.default_rng(seed)
        if everything:
            z = rng.normal(size=(2, len(g.s)))
            v, d = pc.descend(t, b, (z[0] + 1j * z[1]) * on / 8, 200)
        else:
            v = (rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))) * on / 8
            d = pc.descend(t, b, v, 200)[1]
        if d > 1e-9:
            r["no D = 0"] = d
            if everything:
                break
        v = v / np.abs(v).max()
        orbit = np.array([x @ v for x in t] + [x[np.ix_(g.s, g.s)] @ v for _, y, x in h.ops if not y] + [x[np.ix_(g.s, g.s)].T @ v for _, y, x in h.ops if not y])[:, pos]
        orbit = orbit[np.abs(orbit).max(1) > 1e-12]
        use = np.flatnonzero(on[pos])
        r[f"seed {seed}: fields on, smallest, |D|"] = [len(use), float(np.abs(v[pos][use]).min()), d]  # of the orbit
        dim, _ = rank(orbit)
        v = v[pos]
        gs, hs, deg_of = [], [], []
        for n in range(3, deg + 1):
            for x, k in inv[n]:
                a, w = derivatives(x, k, v)
                s = np.abs(a).max()
                if s < 1e-12:  # two or more fields off: nothing in F nor in its derivative along the vevs
                    continue
                gs.append(a / s)
                hs.append(w / s)
                deg_of.append(n)
            if not gs:
                continue
            a = np.array(gs).T
            leak = float(np.abs(orbit @ a).max())
            o = {"invariants": len(gs), "fields on minus gauge directions": len(use) - dim, "gauge invariance": leak} | solve(gs, hs, use, rng)
            if n == deg and o.get(OPEN):  # exact zeros not known: the answer with a random 40 % of the invariants above degree 3 set to zero
                cut = [[k for k, x in enumerate(deg_of) if x == 3 or rng.random() < 0.6] for _ in range(10)]
                o["the same without 40 % of the invariants of degree 4 or more, times of 10"] = sum(bool(solve([gs[k] for k in q], [hs[k] for k in q], use, rng).get(OPEN)) for q in cut)
            r[f"seed {seed}, degree {n}"] = o


if __name__ == "__main__":
    main(*sys.argv[1:])
