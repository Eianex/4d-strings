# ruff: noqa: E501
"""Score of the sets of m1_m4_lists.py, in stages (task m1-m4-lists).

A  excess >= 0 (equations that no product of vevs can feed do not count), at most one light doublet pair by classes, no U(1) left, D = 0 for every hidden generator;
B  first degree from which F = 0 is solvable for generic coefficients and stays so up to TOP (generic_count_rank.test);
C  masses, tops, proton: which extra pairs never get mass, number of vevs of the last mass, H_u with a top, udd, QdL, LLe, QQQL, uude by classes and by positive powers of the vevs.
The hidden invariants carry the exchange sign of two weak doublets of one multiplet (sym_wide.signed; the programs of generic-count did not have it).
Run: python FILE LABELS.pkl LIST.pkl OUT.json TOP EXTRA [SECONDS]       EXTRA: most extra pairs without mass by classes
"""

import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter

import generic_count_rank as gr
import numpy as np
import sym_wide
from e62f_set_rules import Content
from generic_count_lib import Model, reduce
from generic_count_matter import rank
from generic_count_point import Flat, search
from generic_count_protect import safe
from generic_count_sets import Count
from m1_m4_lists import Fast

plain = Content.vector


def vector(self, f, whole=False):
    f = [int(j) for j in f]
    v = plain(self, f) if sym_wide.pair(self, f) is None else sym_wide.signed(self, f)
    return (v, 1) if whole and v is not None else v


Content.vector = vector


def system(t, top, off, low=3):
    """generic_count_rank.system for the fields OFF only (the others have the wrong class)."""
    c, out, seen = t.c, [], {}
    for k in range(low, top + 1):
        for x in off:
            for r in t.rows([x], k - 1):
                fl = [x, *(t.on[i] for i in r)]
                ids = tuple(sorted(c.comp[j][0] for j in fl))
                v = c.vector(fl)
                seen.setdefault(ids, len(v))
                out.append((k, x, np.bincount(r, minlength=t.n), ids, v))
    return out, seen


def feed(ct, m, on, b):
    """(class of W: neutral fields that some product of vevs can reach), positive powers only."""
    t = reduce(b, m.t)
    return [int(j) for j in ct.neu if reduce(b, m.x[j]) == t and ct.vevs(on, m.gauge[j]) is not None]


def solvable(t, off, top, start=3):
    """{degree: conditions too many} for generic coefficients."""
    mons, sizes = system(t, start, off)
    out = {}
    for k in range(start, top + 1):
        if k > start:
            a, s = system(t, k, off, k)
            mons += a
            sizes |= s
        r = gr.test(t, mons, sizes, k, np.random.default_rng(1))
        out[k] = (r[2] - r[1], r[1])
    return out


class Mass:
    """Tensors with free coefficients at a random point of the set, one number per hidden invariant."""

    def __init__(self, t, seed=1):
        self.t, self.rng = t, np.random.default_rng(seed)
        self.x = np.exp(self.rng.normal(0, 0.3, t.n) + 1j * self.rng.uniform(-np.pi, np.pi, t.n))
        self.a = {}

    def coef(self, f):
        v = self.t.c.vector(f)
        if v is None:
            return 0
        ids = tuple(sorted(self.t.c.comp[j][0] for j in f))
        if ids not in self.a:
            self.a[ids] = self.rng.normal(size=len(v)) + 1j * self.rng.normal(size=len(v))
        return self.a[ids] @ v

    def tensor(self, blocks, most, use=None):
        """by number of vevs: array (most + 1, *shape); USE(fields): may it be there by classes."""
        out = np.zeros((most + 1, *map(len, blocks)), complex)
        for i in np.ndindex(out.shape[1:]):
            f = [b[j] for b, j in zip(blocks, i, strict=True)]
            if use is not None and not use(f):
                continue
            for k in range(most + 1):
                for r in self.t.rows(f, k):
                    out[(k, *i)] += self.coef([*f, *(self.t.on[q] for q in r)]) * np.prod(self.x[r.astype(int)])
        return out


def steps(a, f=lambda z: z):
    """{number of vevs: rank} where the rank grows."""
    r = [rank(f(a[: n + 1].sum(0)), np.abs(a).max()) for n in range(len(a))]
    return {n: z for n, z in enumerate(r) if z and (n == 0 or z > r[n - 1])}


def proton(ct, m, on, b, light, hu):
    """Least number of vevs of every dangerous coupling among light classes with H_d = partner class of the light H_u HU (None: never)."""
    red = lambda v: reduce(b, v)  # noqa: E731
    t, memo = red(m.t), {}
    dc = red(m.t - np.array(hu))
    st = {k: [j for j, z in enumerate(m.type) if z == k] for k in "QudeLH"}
    cl = {j: red(m.x[j]) for k in st for j in st[k]}

    def need(f):
        if red(sum(m.x[j] for j in f)) != t:
            return None
        q = tuple(sum(m.gauge[j] for j in f).tolist())
        if q not in memo:
            memo[q] = ct.vevs(on, q)
        return memo[q]

    fl = {k: [j for j in st[k] if cl[j] in light[k]] for k in "Qude"}
    best = None
    for d in [dc] if dc in light["L"] else list(light["L"]):
        lep = [v for v in light["L"] if v != d or light["L"][v] > 1]
        fl["D"], fl["L"], fl["H"] = [j for j in st["L"] if cl[j] == d], [j for j in st["L"] if cl[j] in lep], [j for j in st["H"] if cl[j] == hu]
        o = {}
        for tag, ty in {"QdL": "QdL", "LLe": "LLe", "udd": "udd", "L H_u": "LH", "QQQL": "QQQL", "uude": "uude", "L H_u L H_u": "LLHH", "up": "QuH", "down": "QdD", "leptons": "LeD"}.items():
            seen = set()
            low = None
            for f in itertools.product(*[fl[k] for k in ty]):
                g = tuple(sorted(f))
                if g not in seen:
                    seen.add(g)
                    if (z := need(g)) is not None and (low is None or z < low):
                        low = z
            o[tag] = low
        o["H_d"] = [m.c.name[j] for j in fl["D"]]
        bad = sum(o[k] is not None for k in ("QdL", "LLe", "L H_u")), sum(o[k] is None for k in ("down", "leptons"))
        if best is None or bad < best[0]:
            best = bad, o
    return best[1]


def stage(labels, ct, fast, r, top, extra):
    m, on = ct.m, r["on"]
    b = m.lattice(ct.neu[on])
    t = gr.Terms(labels, 0, [m.c.name[ct.neu[i]] for i in on])
    d = solvable(t, feed(ct, m, on, b), top)
    first = next((k for k in d if not any(d[q][0] for q in d if q >= k)), None)
    out = {"vevs": [m.c.name[ct.neu[i]] for i in on], "too many by degree": {k: v[0] for k, v in d.items()}, "solvable from": first, "flat": t.n - gr.gauge(t, np.random.default_rng(5))[1] - d[top][1], "excess": r["excess"],
           "massless by classes": {k: v for k, v in r["massless"].items() if v}, "unbroken hidden generators": r["unbroken"], "Z2": r["protector"]}
    return out, t, b


def masses(ct, t, b, on, lost, most):
    m = ct.m
    red = lambda v: reduce(b, v)  # noqa: E731
    tt, mt, out, null = red(m.t), Mass(t), {}, {}
    use = lambda f: red(sum(m.x[j] for j in f)) == tt  # noqa: E731
    for k, (a, c) in ct.blocks.items():
        z = mt.tensor((a, c), most, use)
        want = len(a) - (len(ct.gold.get(m.type[a[0]], [])) if k not in ("8", "W") else 0) - lost[k]
        s = steps(z)
        got = max(s.values(), default=0)
        pat = np.array([[mt.rng.normal() if use((i, j)) and ct.vevs(on, m.gauge[i] + m.gauge[j]) is not None else 0 for j in c] for i in a])
        never = max(0, want - rank(pat))
        out[k] = {"wanted": want, "rank by vevs": s, "missing": want - got, "never": never}
        q = z.sum(0)
        null[m.type[a[0]]], null[m.type[c[0]]] = np.linalg.svd(q.T)[2][rank(q) :].conj(), np.linalg.svd(q)[2][rank(q) :].conj()
    return out, mt, null


def flat(ct, on):
    """dflat, with other starts when the least squares breaks down."""
    p = Flat(ct, list(on))
    if not p.g:
        return True
    for s in range(6):
        try:
            if search(p.d, len(on), 1, s)[1]:
                return True
        except np.linalg.LinAlgError:
            continue
    return False


def select(ct, res, extra, log=print, seconds=1e9):
    """Stage A, from the largest excess down; the clock stops it (the last excess looked at is printed)."""
    good, n, t0 = [], Counter(), time.time()
    for r in sorted(res, key=lambda r: -r["excess"]):
        if r["massless"]["L"] > 1 or sum(v for k, v in r["massless"].items() if k != "L") > extra:
            continue
        if time.time() - t0 > seconds:
            log("stopped by the clock at excess", r["excess"], flush=True)
            break
        n["light pairs"] += 1
        if n["light pairs"] % 100 == 0:
            log("   ", r["excess"], dict(n), f"{time.time() - t0:.0f} s", flush=True)
        if "safe" not in r:
            b = ct.m.lattice(ct.neu[r["on"]])
            r["safe"] = safe(ct.m, b, ct.massless(b)[1])
        if r["safe"] is None or min(r["safe"][:2]):
            continue
        n["proton, dimension 4"] += 1
        if r["excess"] < 0:
            k = ct.count(r["on"], ct.m.lattice(ct.neu[r["on"]]), positive=True)
            e = k["D-flat"] - k["F"] + k["relations"]
            if e < 0:
                continue
            r = r | {"excess": e}
        n["excess"] += 1
        if flat(ct, r["on"]):
            n["every D = 0"] += 1
            good.append(r)
    log(dict(n), flush=True)
    return good


def main(labels, sets, out, top, extra, seconds=1e9):
    t0 = time.time()
    ct = Count(Model(labels))
    fast = Fast(ct)
    with open(sets, "rb") as h:
        res = pickle.load(h)
    res = res[0] if isinstance(res, tuple) else res
    if os.path.exists(out + ".sel"):
        good = pickle.load(open(out + ".sel", "rb"))
    else:
        good = select(ct, res, int(extra), seconds=float(seconds))
        pickle.dump(good, open(out + ".sel", "wb"))
    print(len(good), "to score", f"{time.time() - t0:.0f} s", flush=True)
    rows = json.load(open(out)) if os.path.exists(out) else []
    have = {tuple(x["vevs"]) for x in rows}
    t0 = time.time()
    good.sort(key=lambda r: (sum(v for k, v in r["massless"].items() if k != "L"), -r["excess"]))
    for i, r in enumerate(good):
        if tuple(ct.m.c.name[ct.neu[i]] for i in r["on"]) in have:
            continue
        if time.time() - t0 > float(seconds):
            print("stopped by the clock at", i)
            break
        rows.append(stage(labels, ct, fast, r, int(top), extra)[0])
        if len(rows) % 10 == 0:
            print("  ", len(rows), Counter(x["solvable from"] for x in rows), f"{time.time() - t0:.0f} s", flush=True)
            json.dump(rows, open(out, "w"))
    json.dump(rows, open(out, "w"))
    print(Counter((x["solvable from"], str(x["massless by classes"])) for x in rows), f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
