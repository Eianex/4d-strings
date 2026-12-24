# ruff: noqa: E501
"""Everything at once in one integer programme over all sets of vevs, D = 0 included (triality-bounds), from a file of triality_bounds_terms.py.

Same requests as triality_bounds_exact.py (any mixture of light Higgses, pairs eaten by broken vectors taken off) plus D = 0 for the Cartan generators with the Fayet-Iliopoulos term, every hidden root and U(1) broken.
Programme, covectors and the F condition (`no F equation has exactly one term on`) are those of a2cubed_51_cone.Programme and protected_two_fzero.single, unchanged. Several components of one hidden multiplet may be on.
MU: 0 allowed | M no H_u L term with fewer than M vevs | every: none at any order, one covector for each L (Farkas' lemma allows different ones).
`impossible` is the answer of HiGHS in floating point, with |v|^2 within a factor BIG. A set found is checked again term by term with integers.
Run: python FILE FILE.json OUT.jsonl TOP KMASS[,L=10] KYUK DEG(0: no F) MU SECONDS SEED WHAT[+WHAT]          BIG and CAP (MB) from the environment
"""

import json
import os
import sys
import time
from types import SimpleNamespace as Ns

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import numpy as np
import protected_two_fzero as fz
import triality_bounds_exact as tb


def model(p):
    r = p.r
    names = [*r["vevs"], *r["charge"]]
    q = np.array([*r["q"], *(v[0] for v in r["charge"].values())], float)
    rb = np.array([*r["r"], *(v[1] for v in r["charge"].values())], float)
    t = np.array(r["t"], float)
    s = np.abs(np.vstack([q, t])).max(0)
    return Ns(vev=list(range(p.n)), qf=q / s, tf=t / s, rf=rb / 6, g=Ns(comp=[(i, 0) for i in range(len(names))]), at={x: p.n + k for k, x in enumerate(r["charge"])})


def build(p, m, top, what, kmass, kyuk, more, deg, mu, seed, big):
    r = p.r
    g = co.Programme(m, big=big)
    if seed:
        g.cost[: p.n] = (np.random.default_rng(abs(seed)).random(p.n) * (-1 if seed < 0 else 1)).tolist()
    for c in r["roots"]:
        g.add([g.s[i] for i in c], 1, 1, np.inf)
    for name, _, cols, e, want in p.need(top, what, kmass, kyuk, more):
        rr, cc, every = {}, {}, []
        for (a, b), z in e.items():
            z = tb.least(z)
            if not z or b not in cols:
                continue
            x, w = g.var(1, 0, 1, 1)[0], g.var(len(z), 0, 1)
            g.add([x, *w], [1, *[-1] * len(w)], -np.inf, 0)
            for v, k in zip(w, z, strict=True):
                for i in range(p.n):
                    if k >> i & 1:
                        g.add([v, g.s[i]], [1, -1], -np.inf, 0)
            every.append(x)
            rr.setdefault(a, []).append(x)
            cc.setdefault(b, []).append(x)
        if len(every) < want or len(rr) < want or len(cc) < want:
            return name
        for v in (*rr.values(), *cc.values()):
            g.add(v, 1, 0, 1)
        if want:
            g.add(every, 1, want, np.inf)
    for v in tb.equations(r["W"], deg):
        fz.single(g, [[i for i in range(p.n) if q >> i & 1] for q in v])
    ls = [b for b in r["types"]["L"] if r["phase"][b] == r["light"]["Hd"]]
    if mu == "every":
        for b in ls:
            g.covector([(m.at[top[2]], m.at[b])])
    else:
        for k in tb.least([[0, x] for b in ls for o, x in p.ent.get((top[2], b), ()) if o < int(mu)]):
            v = [g.s[i] for i in range(p.n) if k >> i & 1]
            g.add(v, 1, -np.inf, len(v) - 1)
    return g


def solve(p, m, g, seconds):
    """Lazy cuts: every U(1) must be broken by a vev that is on."""
    q, end = m.qf[: p.n], time.time() + seconds
    _, sv, vh = np.linalg.svd(q)
    span = vh[: int((sv > 1e-8 * sv[0]).sum())]
    while time.time() < end:
        s, on = g.solve(max(5, end - time.time()), 0.5)
        if on is None:
            return s, None
        _, sv, vh = np.linalg.svd(q[on] @ span.T)
        free = vh[int((sv > 1e-8 * sv[0]).sum()) :] @ span
        if not len(free):
            return "found", on
        for u in free:
            g.add([g.s[j] for j in range(p.n) if abs(q[j] @ u) > 1e-7], 1, 1, np.inf)
    return "time", None


def verify(p, top, what, kmass, kyuk, more, deg, on):
    """The set again, with integers: least order of each matching, lone F equations, first order of mu."""
    mask, out = sum(1 << i for i in on), {}
    for name, rows, cols, e, want in p.need(top, what, kmass, kyuk, more):
        for k in range(max(kmass, kyuk, *more.values(), 0) + 1):
            live = {}
            for (a, b), z in e.items():
                if any(o <= k and x & mask == x for o, x in z):
                    live.setdefault(a, []).append(b)
            if tb.matching(live, rows, set(cols)) >= want:
                break
        else:
            k = None
        out[name] = k
    return {"orders": out, "lone F": tb.lone(tb.equations(p.r["W"], deg), mask), "mu": {b: min(o for o, x in p.ent[top[2], b] if x & mask == x) for b in p.r["types"]["L"] if any(x & mask == x for _, x in p.ent.get((top[2], b), ()))}}


def main(path, out, top, kmass, kyuk, deg, mu, seconds, seed, *groups):
    fz.watch(float(os.environ.get("CAP", 118)))
    p = tb.Problem(path)
    m, big = model(p), float(os.environ.get("BIG", 300))
    more = {a.split("=")[0]: int(a.split("=")[1]) for a in kmass.split(",")[1:]}
    kmass, kyuk, deg = int(kmass.split(",")[0]), int(kyuk), int(deg)
    assert max(kmass, *more.values(), 0) <= p.r["K"][0] and kyuk <= p.r["K"][1] and deg <= p.r["deg"], "terms not in the file"
    for t in p.tops if top == "*" else [p.tops[int(top)]]:
        for w in "+".join(groups).split("+"):
            what, t0 = tb.ALL if w == "all" else tb.ALL[:7] if w == "masses" else () if w == "none" else w.split(","), time.time()
            g = build(p, m, t, what, kmass, kyuk, more, deg, mu, int(seed), big)
            tag = {"key": p.r["key"], "class": p.r["class"], "top": t, "K masses": kmass, **{f"K {a}": b for a, b in more.items()}, "K Yukawas": kyuk, "W degree": deg, "mu": mu, "asked": w, "seed": int(seed), "big": big}
            if isinstance(g, str):
                r = {**tag, "answer": f"impossible, exact: not enough entries of {g} with every field on"}
            else:
                s, on = solve(p, m, g, float(seconds))
                r = {**tag, "answer": s}
                if on is not None:
                    r |= {"set": [p.r["vevs"][i] for i in on], **verify(p, t, what, kmass, kyuk, more, deg, on)}
            r["seconds"] = round(time.time() - t0)
            with open(out, "a", encoding="utf8", newline="\n") as fo:
                fo.write(json.dumps(r, separators=(",", ":")) + "\n")
            print({k: v for k, v in r.items() if k not in ("set", "big", "seed")}, len(r.get("set", [])), "vevs", None if isinstance(g, str) else (len(g.lo), len(g.l)), round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
