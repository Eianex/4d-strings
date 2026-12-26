# ruff: noqa: E501
"""One R-symmetric set in detail: masses and Yukawa ranks by number of vevs, with the exact zeros of the coefficients taken out (task generic-count).

H:L is the doublet pair made light by tuning (none: the light pair of the classes).  Down Higgs = the L class of the pair; the other three light L are the leptons.
Run: python FILE LABELS.pkl SETS.json KEY VEVS_MASS VEVS_YUKAWA [H:L|-] [FIELDS.pkl CACHE.json]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_matter import rank
from generic_count_score import Free
from generic_count_sets import Count


def main(labels, sets, key, nm, ny, pair="-", fields=None, cache=None):
    names = json.load(open(sets))[key]
    nm, ny = int(nm), int(ny)
    ct = Count(Model(labels))
    m, c = ct.m, ct.m.c
    rule = None
    if fields:
        from generic_count_zeros import Rule

        rule = Rule(fields, cache)
    mt = Free(labels, names, nm + 2)
    t, stat = mt.t, Counter()
    ch = [tuple(q.tolist()) for q in c.q]

    def tensor(blocks, most):
        out = np.zeros((most + 1, *map(len, blocks)), complex)
        for i in np.ndindex(out.shape[1:]):
            f = [b[j] for b, j in zip(blocks, i, strict=True)]
            for k in range(most + 1):
                for r in t.rows(f, k):
                    fl = [*f, *(t.on[j] for j in r)]
                    if rule:
                        z = rule([ch[j] for j in fl])
                        stat[z] += 1
                        if z == "zero":
                            continue
                    out[(k, *i)] += mt.coef(fl) * np.prod(mt.x[r.astype(int)])
        return out

    def steps(a, f=lambda z: z):
        r = [rank(f(a[: n + 1].sum(0)), np.abs(a).max()) for n in range(len(a))]
        return {n: z for n, z in enumerate(r) if z and (n == 0 or z > r[n - 1])}

    b = m.lattice([c.name.index(n) for n in names])
    red = lambda v: reduce(b, v)  # noqa: E731
    st = {}
    for j, ty in enumerate(c.type):
        st.setdefault(ty, []).append(j)
    h, lh = (None, None) if pair == "-" else (c.name.index(z) for z in pair.split(":"))
    null = {}
    for k, (r, q) in ct.blocks.items():
        a = tensor((r, q), nm)
        if h is not None and k == "L":
            a[:, r.index(h), :] = 0
        eaten = len(ct.gold.get(c.type[r[0]], [])) if k not in ("8", "W") else 0
        print("  mass", k, (len(r), len(q)), "eaten", eaten, "| rank by number of vevs", steps(a), flush=True)
        z = a.sum(0)
        null[c.type[r[0]]], null[c.type[q[0]]] = np.linalg.svd(z.T)[2][rank(z) :].conj(), np.linalg.svd(z)[2][rank(z) :].conj()
        if rule:
            rule.save()
    for k in "Qude":
        null.setdefault(k, np.eye(len(st[k])))
    lost, light = ct.massless(b)
    if h is None:
        hc = list(light["H"])[0]
    else:
        hc = red(m.x[h])
    dc = red(m.t - np.array(hc))
    lq, lu, ld, le, ll = (null[k] for k in ("Q", "u", "d", "e", "L"))
    hx, lx = [i for i, j in enumerate(st["H"]) if red(m.x[j]) == hc], [i for i, j in enumerate(st["L"]) if red(m.x[j]) == dc]
    print("  light", {k: len(v) for k, v in null.items()}, "| H_u", [c.name[st["H"][i]] for i in hx], "H_d in the class of", [c.name[st["L"][i]] for i in lx])
    w = np.zeros(len(st["H"]), complex)
    w[hx] = mt.rng.normal(size=len(hx))
    # H_d = the light direction in its class; leptons = the light directions of the other classes, or the rest of that class
    hd = np.zeros(len(st["L"]), complex)
    hd[lx] = mt.rng.normal(size=len(lx))
    hd = ll.T @ (ll.conj() @ hd)
    print("  up", steps(tensor((st["Q"], st["u"], st["H"]), ny), lambda y: np.einsum("abc,ia,jb,c->ij", y, lq, lu, w)), flush=True)
    print("  down", steps(tensor((st["Q"], st["d"], st["L"]), ny), lambda y: np.einsum("abc,ia,jb,c->ij", y, lq, ld, hd)), flush=True)
    print("  leptons", steps(tensor((st["L"], st["e"], st["L"]), ny), lambda y: np.einsum("abc,ia,jb,c->ij", y, ll, le, hd)), "| monomials by the rule of zeros", dict(stat), flush=True)
    if rule:
        rule.save()
    ok = lambda *v: red(m.t - sum(np.array(z) for z in v)) == red([0] * len(m.t))  # noqa: E731
    cl = {k: list(light[k]) for k in "QudeL"}
    lep = [v for v in cl["L"] if v != dc or light["L"][v] > (h is None)]
    print("  classes: QdL", sum(ok(*v) for v in itertools.product(cl["Q"], cl["d"], lep)), "LLe", sum(ok(*v) for v in itertools.product(lep, lep, cl["e"])), "udd", sum(ok(*v) for v in itertools.product(cl["u"], cl["d"], cl["d"])), "L H_u", sum(ok(v, hc) for v in lep),
          "| QQQL", sum(ok(*v) for v in itertools.product(cl["Q"], cl["Q"], cl["Q"], lep)), "uude", sum(ok(*v) for v in itertools.product(cl["u"], cl["u"], cl["d"], cl["e"])), "| L H_u L H_u", sum(ok(v, hc, z, hc) for v in lep for z in lep), "| light lepton classes", {str(i): light["L"][v] for i, v in enumerate(lep)})
    # first number of vevs of the couplings of dimension 5 that make the proton decay, light fields only up to mixing (every field of a light class counted)
    for tag, ty in (("QQQL", "QQQL"), ("uude", "uude")):
        low = {}
        for v in itertools.product(*[cl[k] if k != "L" else lep for k in ty]):
            if ok(*v) and tuple(sorted(v)) not in low:
                fs = [[j for j in st[k] if red(m.x[j]) == z] for k, z in zip(ty, v, strict=True)]
                low[tuple(sorted(v))] = next((k for k in range(ny + 3) if any(len(t.rows(f, k)) for f in {tuple(sorted(f)) for f in itertools.product(*fs)})), None)
        print("  first number of vevs of", tag, sorted(low.values(), key=str))
    zero, cn = red([0] * len(m.t)), {j: red(m.x[j]) for j in ct.neu}
    for v in lep:
        n1 = red(m.t - np.array(v) - np.array(hc))
        n2 = red(m.t - np.array(n1))
        a, q = [j for j in ct.neu if cn[j] == n1], [j for j in ct.neu if cn[j] == n2]
        g = [sum(red(r["row"]) == z for r in m.roots if not any(r["sm"]) and not r["y"]) for z in (n1, n2)]
        print("  N fields that give L H_u N:", len(a), "partners for their mass:", len(q), "same class" if n1 == n2 else "", "broken roots in these classes", g, "| class of the vevs" if n1 == zero else "",
              flush=True)
        if n1 not in (zero, n2) and a:
            # Dirac masses of the neutrinos with the N that stay light (broken gauge directions of the class are eaten and drop out of L H_u N only if the rank test sees it)
            mn = tensor((a, q), nm).sum(0) if q else np.zeros((len(a), 1))
            ln = np.linalg.svd(mn.T)[2][rank(mn) :].conj()
            y = tensor((st["L"], [j for j in st["H"] if red(m.x[j]) == hc], a), ny)
            print("    mass rank of these N", rank(mn), "| neutrino masses, all N", steps(y, lambda z: np.einsum("abc,ia,b->ic", z, ll, w[hx])), "| only light N", steps(y, lambda z, ln=ln: np.einsum("abc,ia,b,jc->ij", z, ll, w[hx], ln)), flush=True)
    neu = Counter(red(m.x[j]) for j in ct.neu)
    print("  neutral fields that couple to L H_u:", {str(i): sum(n for z, n in neu.items() if ok(v, hc, z)) for i, v in enumerate(lep)}, "| vevs", len(names))


if __name__ == "__main__":
    main(*sys.argv[1:])
