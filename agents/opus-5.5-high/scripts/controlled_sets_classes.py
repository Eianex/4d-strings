# ruff: noqa: E501
r"""R characters of order 3 of a content for which matter, mu and the masses can be right at the few vevs that a controlled series allows (task controlled-sets, part 2, step 1).

On a set of neutral fields of class 0 of an R character (W has class 1): W = 0 at every degree, a term of F exists only for fields of class 1, and by classes a pair of sum 1 weighs in W,
a pair of sum 0 only in K, a pair of sum 2 in neither (k-masses).  Kept: characters with
  no extra pair without mass except one doublet pair, whose H_u is of the class left over and has a cubic (or quartic) coupling to light Q and u, and whose mu has sum 0 with some light L;
  every pair can still weigh when only products of at most K vevs of class 0 are used (matching of the entries, the broken vectors taken off): the vevs are about 0.2 string units, so a pair above 0.01 M_s needs K <= 4;
  D = 0 in the Cartan charges and no U(1) left on the matter.
Run: python FILE LABELS.pkl OUT.pkl K [ORDER of plain characters inside, not used]
"""

import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count, level1
from m1_m4_score import vector  # noqa: F401  (sign of the exchange of two weak doublets)


def _wide():
    """The term search of Content with 16-bit field numbers (some contents have more than 127 neutral components)."""
    import inspect
    import textwrap

    import e62f_set_rules as er

    if not hasattr(er, "int8 replaced"):
        for f in ("table", "terms"):
            exec(textwrap.dedent(inspect.getsource(getattr(er.Content, f))).replace("np.int8", "np.int16"), er.__dict__, d := {})  # noqa: S102
            setattr(er.Content, f, d[f])
        setattr(er, "int8 replaced", True)


_wide()


def every(c, ct):
    """Content that takes all the neutral components as vevs, in the order of ct.neu."""
    c.v = [int(j) for j in ct.neu]
    c.of = {j: k for k, j in enumerate(c.v)}
    c.tab.clear()
    return c


def bits(a):
    z = 0
    for i in a:
        z |= 1 << int(i)
    return z


class Tables:
    """Products by number of vevs, as bit masks of the neutral components that they need."""

    def __init__(self, ct, most, yuk=1):
        self.ct, self.c = ct, every(ct.m.c, ct)
        c = self.c
        self.mass = {}                                            # block -> {(i, j): [(vevs, mask, row)]}
        for k, (a, b) in ct.blocks.items():
            t = {}
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    e = [(n, bits(r), tuple(map(int, r))) for n in range(most + 1) for r in c.terms([x, y], n)]
                    if e:
                        t[i, j] = e
            self.mass[k] = (len(a), len(b), len(ct.gold.get(ct.m.type[a[0]], [])) if k not in "8W" else 0, t)
        st = {t: [j for j, z in enumerate(ct.m.type) if z == t] for t in ("Q", "u", "H", "L", "d", "e")}
        self.st = st
        self.top = [(q, u, h, n, bits(r)) for h in st["H"] for q in st["Q"] for u in st["u"] for n in range(yuk + 1) for r in c.terms([q, u, h], n)]


def match(n, m, edges):
    """Size of the largest matching; edges {i: [j]}."""
    mc = [-1] * m

    def grow(i, seen):
        for j in edges.get(i, ()):
            if j not in seen:
                seen.add(j)
                if mc[j] < 0 or grow(mc[j], seen):
                    mc[j] = i
                    return True
        return False

    return sum(grow(i, set()) for i in range(n))


def ceiling(tb, s, most, skip_h=None):
    """{block: pairs that cannot weigh with at most MOST vevs of the set S (bit mask)}, the light doublet pair not counted."""
    out = {}
    for k, (n, m, eat, t) in tb.mass.items():
        e = {}
        for (i, j), v in t.items():
            if k == "L" and skip_h == i:
                continue
            if any(z <= most and not (q & ~s) for z, q, _ in v):
                e.setdefault(i, []).append(j)
        want = n - eat - (k == "L")
        r = match(n, m, e)
        if r < want:
            out[k] = want - r
    return out


def quick(tb, z, most):
    """Rows of the boolean table z (sets x fields) that pass a necessary part of ceiling(): in every block enough rows and enough columns have an entry."""
    ok = np.ones(len(z), bool)
    off = ~z
    for k, (n, m, eat, t) in sorted(tb.mass.items(), key=lambda q: sum(map(len, q[1][3].values()))):
        want, ix = n - eat - (k == "L"), np.flatnonzero(ok)
        if want <= 0 or not len(ix):
            continue
        o = off[ix]
        r, c = np.zeros((len(ix), n), bool), np.zeros((len(ix), m), bool)
        for (i, j), v in t.items():
            e = np.zeros(len(ix), bool)
            for q in {tuple(sorted(set(x))) for y, _, x in v if y <= most}:
                e |= ~o[:, list(q)].any(1)
            r[:, i] |= e
            c[:, j] |= e
        ok[ix[(r.sum(1) < want) | (c.sum(1) < want)]] = False
    return ok


def main(labels, out, most=4):
    t0, most = time.time(), int(most)
    ct = Count(Model(labels))
    m = ct.m
    print(m.d["key"], "neutral", len(ct.neu), "blocks", {k: (len(a), len(b)) for k, (a, b) in ct.blocks.items()}, "eaten", {k: len(v) for k, v in ct.gold.items()}, "Weyl", len(ct.weyl), flush=True)
    tb = Tables(ct, most)
    c = tb.c
    print("mass products", {k: sum(map(len, v[3].values())) for k, v in tb.mass.items()}, "tops with at most one vev", Counter(z[3] for z in tb.top), f"{time.time() - t0:.0f} s", flush=True)
    every_on = bits(range(len(ct.neu)))
    print("with every neutral field on, pairs without mass by vevs", {k: ceiling(tb, every_on, k) for k in range(1, most + 1)}, flush=True)
    st, kept, seen = Counter(), [], set()
    n = len(ct.neu)
    for pos, on_ in level1(ct, 0, False, None, 3, False, True):
        st["characters with masses by classes"] += len(on_)
        z = np.zeros((len(on_), n), bool)
        z[:, pos] = on_
        ok = quick(tb, z, most)
        st[f"short of masses to {most} vevs"] += int((~ok).sum())
        for r in on_[ok]:
            s = pos[r]
            key = np.packbits(np.isin(np.arange(n), s)).tobytes()
            if key in seen:
                continue
            seen.add(key)
            b = bits(s)
            lost = ceiling(tb, b, most)
            if lost:
                st[f"short of masses to {most} vevs"] += 1
                continue
            st["masses within the vevs"] += 1
            kept.append([int(i) for i in s])
    print(dict(st), "different", len(seen), f"{time.time() - t0:.0f} s", flush=True)
    good, done = [], set()
    for s in kept:
        k = ct.canon(s)
        if k in done:
            continue
        done.add(k)
        if ct.leftover(s)[0]:
            st["U(1) left"] += 1
            continue
        f = ct.cone(s)
        if f is None:
            st["no D = 0"] += 1
            continue
        if ct.leftover(f)[0] or ceiling(tb, bits(f), most):
            st["fails on its flat part"] += 1
            continue
        la = m.lattice(ct.neu[f])
        lost, light = ct.massless(la)
        if lost["L"] != 1 or any(v for q, v in lost.items() if q != "L"):
            st["more pairs without mass on the flat part"] += 1
            continue
        from generic_count_lib import reduce

        zero = reduce(la, 0 * m.t)
        hs = [h for h in light["H"]]
        mu = {("0" if (z := reduce(la, np.array(h) + np.array(q))) == zero else "w" if z == reduce(la, m.t) else "2w" if z == reduce(la, 2 * m.t) else "other") for h in hs for q in light["L"]}
        b = bits(f)
        tops = [(c.name[q], c.name[u], c.name[h], k_) for q, u, h, k_, z in tb.top if not (z & ~b) and reduce(la, m.x[h]) in light["H"] and reduce(la, m.x[q]) in light["Q"] and reduce(la, m.x[u]) in light["u"]]
        st["mu " + "/".join(sorted(mu)) + (", top" if tops else ", no top")] += 1
        if "0" in mu and tops:
            q = ct.count(f, la, positive=True)
            good.append({"on": f, "names": [c.name[ct.neu[i]] for i in f], "tops": tops, "mu": sorted(mu), **q, "excess": q["D-flat"] - q["F"] + q["relations"]})
    good.sort(key=lambda z: -z["excess"])
    print(dict(st), "kept", len(good), "excess", sorted(Counter(z["excess"] for z in good).items(), reverse=True)[:12], f"{time.time() - t0:.0f} s", flush=True)
    with open(out, "wb") as h:
        pickle.dump(good, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
