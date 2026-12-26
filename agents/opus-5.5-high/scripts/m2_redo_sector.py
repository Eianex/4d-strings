# ruff: noqa: E501
"""The two sectors where the two older codes of 0D0A9B9832EE differ: the odd e block and the neutral odd fields (task m2-redo, section 4).

Goldstone directions = (root generators of the amplitude, real_w_map.gens) x vevs, with their signs; the first code took x_partner without the signs of the generator
(real_w_point.blocks, allorders_point.recount) and none among the neutral fields.
gold(p, ex, x)            {class: list of directions on the fields of the class}; also 'unsigned' as in the first code
e LABELS TERMS FIELDS MAP LINE       odd e block with the exact terms (total degree 3 and 4), with the three treatments, against the numbers of both codes
"""

import json
import sys

import numpy as np


def generators(fields):
    import higher_couplings_run as hr  # noqa: F401
    import real_w as rw
    import real_w_map as rm

    amp, d, *_ = rw.load(fields)
    return rm.gens(amp, d)


def gold(p, ex, x, gs, fields):
    """Directions G phi on the list FIELDS (positions of the labels), phi = vevs x (array over p.c.v); one row for each root of either sign that gives something."""
    c = p.c
    n = len(gs[0][0])
    phi = np.zeros(n, complex)
    for i in np.flatnonzero(np.abs(x) > 0):
        for k, z in ex.vec[c.v[i]].items():
            phi[k] += z * x[i]
    out = []
    for g, _ in gs:
        w = g @ phi
        v = np.array([sum(np.conj(z) * w[k] for k, z in ex.vec[j].items()) for j in fields])
        if np.abs(v).max() > 1e-12:
            out.append(v)
    return np.array(out).reshape(-1, len(fields))


def basis(g, least=1e-9):
    if not len(g):
        return np.zeros((0, g.shape[1]), complex)
    _, s, vt = np.linalg.svd(g, full_matrices=False)
    return vt[s > least * s[0]]


def cut(a, g, wrong=False):
    """a restricted to the complement of the directions g (orthonormal rows; a gauge direction has a @ g = 0): a (1 - g g^+). WRONG: with the conjugate direction,
    a (1 - g* g^T), as allorders_point.recount and real_w_point.blocks do."""
    if wrong:
        g = g.conj()
    return a - (a @ g.T) @ g.conj() if len(g) else a


def e(labels, terms, fields, mapp, line):
    import m2_redo_w as mw
    from allorders_point import small

    p, ex = mw.setup(labels, terms, mapp)
    c = p.c
    r = json.loads(open("data/real_w_0D0A9B9832EE_carry.jsonl").read().splitlines()[int(line)])["zeros"][0]["x"]
    x = np.zeros(p.n, complex)
    for k, (a, b) in r.items():
        x[c.of[c.name.index(k)]] = complex(float(a), float(b))
    on = [c.v[i] for i in np.flatnonzero(np.abs(x) > 0)]
    z = small(c, on)
    xs = np.array([x[c.of[j]] for j in on])
    gs, _ = generators(fields)
    for ph in (0, 1):
        ro, co = ([j for j, t in enumerate(c.type) if t == ty and c.phase[j] == ph] for ty in ("eb", "e"))
        a = np.zeros((len(ro), len(co)), complex)
        for i, u in enumerate(ro):
            for k, v in enumerate(co):
                for n in (1, 2):
                    for y in z.terms((u, v), n):
                        a[i, k] += ex.value([u, v, *(on[q] for q in y)]) * np.prod(xs[y])
        print("parity", ph, "eb", [c.name[j] for j in ro], "e", [c.name[j] for j in co])
        print(" the block\n", np.array2string(np.abs(a), precision=4, suppress_small=True))
        sv = lambda m: np.round(np.linalg.svd(m, compute_uv=False), 5).tolist()  # noqa: E731
        gc, gr = basis(gold(p, ex, x, gs, co)), basis(gold(p, ex, x, gs, ro))
        old = []
        for prs in p.eat.get(("e", ph), {}).values():
            w = np.zeros(len(co), complex)
            for i, j in prs:
                w[co.index(i)] += x[j]
            old.append(w)
        oldr = []
        for prs in p.eat.get(("eb", ph), {}).values():
            w = np.zeros(len(ro), complex)
            for i, j in prs:
                w[ro.index(i)] += x[j]
            oldr.append(w)
        print(" nothing taken out", sv(a))
        print(" Goldstones with signs: columns", len(gc), "rows", len(gr), "|M g|", np.abs(a @ gc.T).max(initial=0), np.abs(gr @ a).max(initial=0), sv(cut(cut(a, gc).T, gr)))
        b1 = basis(np.array(old).reshape(-1, len(co)))
        b2 = basis(np.array(oldr).reshape(-1, len(ro)))
        print(" first code's directions:", len(b1), len(b2), "|M g|", np.abs(a @ b1.T).max(initial=0), np.abs(b2 @ a).max(initial=0), sv(cut(cut(a, b1).T, b2)))
        print(" with the conjugate directions, as in the first code:", sv(cut(cut(a, b1, True).T, b2, True)), "| directions with signs, conjugate:", sv(cut(cut(a, gc, True).T, gr, True)))


if __name__ == "__main__":
    {"e": e}[sys.argv[1]](*sys.argv[2:])
