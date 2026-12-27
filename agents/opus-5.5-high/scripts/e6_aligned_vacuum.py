"""The aligned three-frame flat direction of the E6 transposition witness (R6014).

Three theta^3 singlets s_a and the nine family antitriplets, with three neutral invariants
s_a eps(X_i, X_j, X_k). Each triple is an orthogonal frame, |s_a| = |X_i| = |X_j| = |X_k|, so all
D-terms vanish. The family directions are chosen so that no monomial of W (degree <= 6) has fewer
than two components switched off: every F-term is zero monomial by monomial, whatever the
coefficients. Neutral singlets, moduli and adjoints stay at zero. A pair of plane-2 singlets can be
added in the same way (`add_pair`) with |vev|^2 equal to 1 or 2; it breaks the last U(1) but one.
`first_degree` gives the lowest degree, to all orders, at which charge, family Cartan weight, point
group and H-momentum would allow a term with at most one component switched off.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_aligned_vacuum.py [--all-shifts]
"""

import itertools
import sys
from collections import Counter

import e6_degree6_vacuum as dv
import e6_flat_degree6 as d6
import e6_flat_directions as fd
import exotics as ex
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from strings4d import e6_three_three_one as m


def frames(model, cats):
    """Sets of three (singlet, triple) with zero charge that use the nine antitriplets once."""
    q = {f.name: f.q for f in model.fs}
    fam = [f"X{model.f}_{i}" for i in range(9)]
    inv = [(s, c) for s in cats["S3q"] for c in itertools.combinations(fam, 3)
           if not any(sum(x) for x in zip(q[s], *(q[n] for n in c), strict=True))]
    return inv, [f for f in itertools.combinations(inv, 3)
                 if len({n for _, c in f for n in c}) == 9 and len({s for s, _ in f}) == 3]


def alignments(neu, frame):
    """Direction assignments for which every monomial has at least two components off."""
    mo = neu.model
    idx = {d: [Counter(k) for k in map(tuple, w[0])] for d, w in neu.w.items()}
    out = []
    for perms in itertools.product(itertools.permutations(range(3)), repeat=2):
        dirs = {}
        for (_, c), p in zip(frame, (tuple(range(3)), *perms), strict=True):
            dirs.update(zip(c, p, strict=True))
        on = {int(mo.off[mo.name[n]]) + k for n, k in dirs.items()}
        on |= {int(mo.off[mo.name[s]]) for s, _ in frame}
        if all(sum(v for i, v in k.items() if i not in on) >= 2 for ks in idx.values()
               for k in ks):
            out.append(dirs)
    return out


def components(neu, sq, dirs):
    """{component index: |vev|^2}"""
    mo = neu.model
    return {int(mo.off[mo.name[n]]) + dirs.get(n, 0): x for n, x in sq.items()}


def f_flat(neu, on):
    """No monomial of W has fewer than two components off."""
    return all(sum(i not in on for i in k) >= 2 for w in neu.w.values() for k in w[0])


def add_pair(neu, cats, frame, dirs):
    """Exact {field: |vev|^2} with two more charged singlets on, or None."""
    mo = neu.model
    base = [s for s, _ in frame] + list(dirs)
    for pair in itertools.combinations([n for n in cats["S3q"] + cats["U1s"] + cats["U2s"]
                                        if n not in base], 2):
        fields = [*base, *pair]
        if not f_flat(neu, components(neu, dict.fromkeys(fields, 1), dirs)):
            continue
        w = np.array([weight(mo.fs[mo.name[n]], (dirs[n],) if n in dirs else (), mo.f)
                      for n in fields]).round().astype(int).T
        res = milp(np.ones(len(fields)), constraints=LinearConstraint(w, 0, 0),
                   integrality=np.ones(len(fields)), bounds=Bounds(1, 12))
        if res.status == 0:
            sq = {n: int(round(x)) for n, x in zip(fields, res.x, strict=True)}
            assert not (w @ np.array(list(sq.values()))).any()        # exact integers
            return sq
    return None


def point(neu, frame, dirs, scale):
    z, seen = np.zeros(neu.size, complex), Counter()
    val = {}
    for (s, c), a in zip(frame, scale, strict=True):
        val[s] = (0, a)
        val.update({n: (dirs[n], a) for n in c})
    for a, i in enumerate(neu.gen):
        n = neu.model.fs[i].name
        if n in val and val[n][0] == seen[n]:
            z[a] = val[n][1]
        seen[n] += 1
    return z


def weight(field, k, fam_axis):
    """Charges and family Cartan weight of component ``k`` (tuple of indices)."""
    e = [0, 0, 0]
    if field.rep[fam_axis] == -3:
        e[k[0]] -= 1
    elif field.rep[fam_axis] == 8 and k:        # k = () for a diagonal adjoint
        e[k[0]] += 1
        e[k[1]] -= 1
    return [float(3 * x) for x in field.q] + [e[0] - e[1], e[1] - e[2]]


def first_degree(neu, frame, dirs, extra, cap=60, start=3):
    """Smallest degree of a monomial (switched-on fields)^k times the components in ``extra``."""
    mo = neu.model
    on = [(mo.fs[mo.name[s]], ()) for s, _ in frame]
    on += [(mo.fs[mo.name[n]], (k,)) for n, k in dirs.items()]
    nv = len(on)                                    # variables: exponents, t, p+-, q
    rows, rhs = [], []
    w = np.array([weight(f, k, mo.f) for f, k in on]).T
    we = np.sum([weight(f, k, mo.f) for f, k in extra], axis=0) if extra else np.zeros(len(w))
    for r, b in zip(w, we, strict=True):
        rows.append([*r, *[0] * 8])
        rhs.append(-b)
    rows.append([*[f.tw for f, _ in on], -6, *[0] * 7])
    rhs.append(-sum(f.tw for f, _ in extra))
    for i in range(3):
        p = [0] * 6
        p[2 * i], p[2 * i + 1] = -6, 6
        rows.append([*[float(6 * f.r[i]) for f, _ in on], 0, *p, 0])
        rhs.append(-6 - sum(float(6 * f.r[i]) for f, _ in extra))
    rows.append([*[1] * nv, 0, *[-1] * 6, -2])
    rhs.append(3 - len(extra))
    rows.append([*[1] * nv, *[0] * 8])
    c = np.r_[np.ones(nv), np.zeros(8)]
    lo, hi = np.array([*rhs, start - len(extra)]), np.array([*rhs, cap])
    res = milp(c, constraints=LinearConstraint(np.array(rows, float), lo, hi),
               integrality=np.ones(nv + 8), bounds=Bounds(0, cap))
    return None if res.status else round(res.fun) + len(extra)


def analyse(key, sym, tab, scale=(1., .8, 1.3)):
    model = fd.build(key)
    cats = model.vev_categories()
    names = [x for k, v in cats.items() if k != "W3" for x in v]
    six = d6.degree6(model, m.right_classes(sym, tab[key], sym["shifts"][key]["h"]), names)
    model.terms[6] = [t for t, _ in six]
    neu = dv.Neutral(model, names)
    neu.expand(1)
    inv, frs = frames(model, cats)
    print("\n==", key, "neutral invariants s.eps(XXX):", len(inv), "triples of frames:", len(frs))
    for fr in frs:
        al = alignments(neu, fr)
        print(" ", fr, "alignments:", len(al))
        if not al:
            continue
        # the first alignment that also takes the plane-2 pair
        dirs = next((a for a in al if add_pair(neu, cats, fr, a)), al[0])
        print("   directions", [[n for n, k in dirs.items() if k == a] for a in range(3)])
        sq = add_pair(neu, cats, fr, dirs)
        print("   with one more pair, |vev|^2 =", sq)
        z2 = np.zeros(neu.size, complex)
        comp = components(neu, sq, dirs)
        for a, col in enumerate(neu.emb.T):
            nz = np.nonzero(col)[0]
            if len(nz) == 1 and nz[0] in comp:
                z2[a] = comp[nz[0]] ** .5
        z = point(neu, fr, dirs, scale)
        for lab, zz in (("three frames", z), ("with the pair", z2)):
            g, h = neu.f_terms(zz)
            dd = ((neu.dgen @ zz) @ zz.conj()).real
            br, mass = neu.broken(zz), int((np.linalg.svd(h, compute_uv=False) > 1e-9).sum())
            print(f"   {lab}: max F {abs(g).max():.0e} max D {abs(dd).max():.0e} broken {br} of "
                  f"{np.linalg.matrix_rank(neu.dgen.reshape(len(neu.dgen), -1))} massive {mass}"
                  f" flat {neu.size - br - mass}")
        deg = Counter()
        for a, i in enumerate(neu.gen):
            f = model.fs[i]
            if f.rep[model.w] == 8:
                continue                            # one T8 component: linear terms are traceless
            col = neu.emb[:, a][int(model.off[i]):int(model.off[i]) + f.dim].reshape(f.shape)
            k = tuple(int(x[0]) for x in np.nonzero(col)) if f.shape else ()
            deg[(f.name[:2], first_degree(neu, fr, dirs, [(f, k)]))] += 1
        print("   first degree allowed, pure:", first_degree(neu, fr, dirs, []),
              "with one component off:", dict(deg), flush=True)
        for lab, terms in (("all", six), ("covered", [x for x in six if x[1]])):
            model.terms[6] = [t for t, _ in terms]
            for degs in ((3, 4, 5), (3, 4, 5, 6)):
                hh = dv.hessian(neu, z2, degs)
                rk = {b: (int((np.linalg.svd(hh[np.ix_(r, c)], compute_uv=False) > 1e-9).sum()),
                          min(len(r), len(c))) for b, (r, c) in model.blocks().items()}
                print(f"   masses, {lab}, degree <= {degs[-1]}:", rk, flush=True)
        model.terms[6] = [t for t, _ in six]


def main(all_shifts=False):
    sym, tab = m.load_symmetry(), m.load()
    for key in (tab if all_shifts else [ex.CANON]):
        analyse(key, sym, tab)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
