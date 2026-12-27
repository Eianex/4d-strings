# ruff: noqa: E501
r"""With the exact proton Z3 of a content, W of a class t of order 3 and mu of class 0: which pairs stay out of W when the three Yukawa matrices are full (task z3-contents, step 2).

Every R character of order 3 of the Z3-neutral fields is asked, for any content (broken vectors with Standard Model charge and extra u pairs included; m13_minimal.py was for M13 only):
  masses   at most WORST pairs out of W besides one doublet pair (by classes, Goldstones off);
  D        the largest set with D = 0 in the Cartan charges, and the number of U(1) that it leaves on the matter (0 is wanted); classes are taken again on that set;
  matter   mu, and every pair out of W, of class 0 (mass from K); light Q u H_u, Q d H_d, L e H_d with full matrices, with the Z3 phases of the content;
  F        every largest part of the set with D = 0 on which no cubic F_j (j any Z3-neutral field) has exactly one product; matter is asked again on each part.
Any vacuum of this kind lies in one of the sets listed: its fields lie in the kernel of an R character of order 3, and more vevs only join classes, so its light pairs can only be fewer there.
By classes: a term is said to be allowed if its charges add up to t up to charges of the vevs, which can only allow more.  Counts are sets, not vacua.
Run: python FILE LABELS.pkl OUT.json WORST [noD]      noD: the same without D and without F, to see which condition fails
"""

import itertools
import json
import sys
import time
from collections import Counter

import m13_classes as mc
import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count, level1
from m13_nogo import cubics, feeds
from z3_contents_exact import charges


def spare(red, zero, t, x, y):
    """The members of Y left when those of X that have no partner in W or K are paired; None if one of X is left alone."""
    rem = list(y)
    for v in x:
        k = next((i for i, w in enumerate(rem) if red(v + w) == zero), None)
        if k is None:
            return None
        rem.pop(k)
    return rem


def choices(ct, on):
    """[(K pairs, ranks, operators, Z3 phase of the d pair)] for every light Higgs pair with mu in K and all pairs in W or K."""
    m = ct.m
    b = m.lattice(ct.neu[on])
    red = lambda v: reduce(b, v)  # noqa: E731
    lost, light = ct.massless(b)
    zero, t = red(0 * m.t), red(m.t)
    fl = {k: [np.array(z) for z, n in v.items() for _ in range(n)] for k, v in light.items()}
    if t == zero or not lost["L"]:
        return []
    for z in ("T0,0,2,0", "T1,1,0,0"):
        if any(red(2 * x) != zero for x in fl.get(z, [])):
            return []
    fam = {}
    for x, y in (("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e")):
        fam[y] = spare(red, zero, t, fl.get(x, []), fl[y])
        if fam[y] is None or len(fam[y]) != 3:
            return []
    if any(v and k not in ("Q", "u", "d", "e", "L", "8", "W") for k, v in lost.items()):
        return []
    ph = lambda v: mc.z3(ct, v, on)  # noqa: E731
    own = {red(m.x[j]): int(m.c.phase[j]) for j in range(len(m.type))}
    pq = m.c.char["phases"]["Q"]                                            # phases quoted after the turn by hypercharge that puts Q at 0, and with the sign that puts d at 1
    pd = (m.c.char["phases"]["d"] - 2 * pq) % 3
    w = lambda *z: red(sum(z)) == t  # noqa: E731
    out = []
    for hu in {tuple(red(h)): h for h in fl["H"]}.values():
        hs = list(fl["H"])
        hs.pop(next(i for i, z in enumerate(hs) if red(z) == red(hu)))
        for hd in {tuple(red(x)): x for x in fl["L"]}.values():
            if red(hu + hd) != zero or ph(hu + hd):
                continue
            ls = list(fl["L"])
            ls.pop(next(i for i, z in enumerate(ls) if red(z) == red(hd)))
            lp = spare(red, zero, t, hs, ls)
            if lp is None or len(lp) != 3:
                continue
            q, u, d, e = (fam[k] for k in "Qude")
            if any(ph(a + x + hu) for a in q for x in u) or any(ph(a + x + hd) for a in q for x in d) or any(ph(a + x + hd) for a in lp for x in e):
                continue
            rank = [mc.term_rank([[w(a, x, h) for x in y] for a in z]) for z, y, h in ((q, u, hu), (q, d, hd), (lp, e, hd))]
            kp = {k: v - (k == "L") for k, v in lost.items() if v - (k == "L") > 0}
            op = {"QQQL": sum(w(a, x, y, z) for a, x, y in itertools.combinations_with_replacement(q, 3) for z in lp), "uude": sum(w(a, x, y, z) for a, x in itertools.combinations(u, 2) for y in d for z in e)}
            g = {}
            if kp.get("d") == 1:                                              # the light d pair: xb goes with QQ and ue, its partner xc with QL, ud and (as a fourth d) Q H_d
                xb = fl["db"][0]
                xc = [x for x in fl["d"] if red(x + xb) == zero]
                g["d pair"] = {"phase of xc": sorted({(own[red(x)] - 2 * pq) * pd % 3 for x in xc}), "candidates": len(xc), "QQxb": sum(w(a, x, xb) for a, x in itertools.combinations_with_replacement(q, 2)), "uexb": sum(w(a, x, xb) for a in u for x in e),
                               "QLxc": sum(w(a, x, y) for a in q for x in lp for y in xc), "udxc": sum(w(a, x, y) for a in u for x in d for y in xc), "QxcHd": sum(w(a, y, hd) for a in q for y in xc)}
            out.append({"K pairs": kp, "ranks": rank, "operators": op, **g})
    return out


def parts(ct, f, fs):
    """Largest subsets of F with D = 0 (Cartan, every field on) on which no equation of FS (sets of products) has exactly one product."""
    best, seen, todo = [], set(), [frozenset(f)]
    while todo:
        s = todo.pop()
        if s in seen or any(s <= b for b in best):
            continue
        seen.add(s)
        g = ct.cone(sorted(s))
        if g is None:
            continue
        if len(g) < len(s):
            todo.append(frozenset(g))
            continue
        bad = [next(t for t in v if set(t) <= s) for v in fs if sum(set(t) <= s for t in v) == 1]
        if not bad:
            best = [b for b in best if not b < s] + [s]
            continue
        todo += [s - {i} for i in min(bad, key=len)]
    return [sorted(s) for s in best]


def main(labels, out, worst, free=None):
    t0 = time.time()
    base = Count(Model(labels, 0))
    ch, sets, res = base.m.d["chars"], {}, []
    for k, z in enumerate(base.m.d["classes"]):
        if z["order"] == 3 and z["symmetry"] in ("B+L-2Y", "baryon triality") and (z["symmetry"] != "B+L-2Y" or z["net N"] == 3) and z["flat"]:
            ph = ch[z["first"]]["field"]
            inv = tuple(i for i, j in enumerate(base.neu) if ph[j] == 0)
            sets.setdefault(base.canon(inv), (inv, []))[1].append(k)          # one of each orbit of the hidden Weyl group, a gauge symmetry; the first class of the list is that of INV
    for inv, ks in sets.values():
        ct = Count(Model(labels, base.m.d["classes"][ks[0]]["first"]))
        q, d = charges(ct)
        st, seen, pool, tab, keep = Counter(), set(), np.zeros((0, len(inv)), bool), {}, []
        iv = np.array(inv)
        fs = list(feeds(cubics(ct, list(inv))).values())
        qf, df = q[iv].astype(float), d.astype(float)
        for pos, on in level1(ct, int(worst), False, iv, bulk=True):
            assert (pos == iv).all()
            st["characters"] += len(on)
            on = np.unique(on, axis=0)
            if len(pool):
                on = on[(on.astype(np.uint8) @ pool.T.astype(np.uint8) > 0).all(1)] if len(pool) < 256 else on[np.array([(r & pool).any(1).all() for r in on], bool)]
            for r in on if free else ():
                f = [int(i) for i in iv[r]]
                for x in {json.dumps([sorted(c["K pairs"].items()), c["ranks"]]) for c in choices(ct, f)}:
                    tab[x] = tab.get(x, 0) + 1
            for r in () if free else on:
                if len(pool) and not (r & pool).any(1).all():
                    continue
                y = mc.certificate(qf[r], df)
                if y is not None:
                    pool = np.vstack([pool, qf @ y < -1e-6 * np.abs(qf @ y).max()])
                    continue
                f = ct.cone([int(i) for i in iv[r]])
                if f is None or tuple(f) in seen:
                    continue
                seen.add(tuple(f))
                st["flat sets"] += 1
                u1 = ct.leftover(f)[0]
                st["U(1) left on the matter"] += u1 > 0
                got = [c for c in choices(ct, f)]
                if not got:
                    continue
                if any(min(c["ranks"]) == 3 for c in got):
                    after = [(ct.leftover(x)[0], z) for x in parts(ct, f, fs) for z in choices(ct, x) or [None]]
                    cub = Counter(json.dumps([u, z and [z["K pairs"], z["ranks"]]]) for u, z in after)
                for c in got:
                    key = json.dumps([sorted(c["K pairs"].items()), c["ranks"], u1])
                    tab[key] = tab.get(key, 0) + 1
                    if min(c["ranks"]) == 3:
                        keep.append({"on": [ct.m.c.name[ct.neu[i]] for i in f], "U(1) left": u1, **c, "parts with cubic F = 0: U(1) left, matter": [[*json.loads(k), v] for k, v in cub.items()]})
        res.append({"classes": ks, "symmetry": ct.m.c.char["symmetry"], "net N": ct.m.c.char.get("net N"), "invariant": len(inv), **st, "table": [[*json.loads(k), v] for k, v in tab.items()], "full": keep})
        full = Counter(json.dumps([z["K pairs"], "U1", z["U(1) left"], z["operators"], z.get("d pair"), "cubic F:", z["parts with cubic F = 0: U(1) left, matter"]]) for z in keep)
        print(ct.m.d["key"], "classes", ks, ct.m.c.char["symmetry"], len(inv), dict(st), "full", dict(full), f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"key": base.m.d["key"], "WORST": int(worst), "rows": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
