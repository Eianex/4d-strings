# ruff: noqa: E501, E741, E731
r"""Which vacua have a plane that can grow without touching the Standard Model? (task origin-6, part 3)

T1, T2: same lattice engine as T3 (origin6_limit.py) on N(A3^8); c = number of commuting pairs (p, -p); null planes found explicitly; spectrum of the four
        fixed points summed against the spectrum of the model.
M1 = 551D40AD725A: c = dim V - generic orbit for every class of fields with one right part, with the stored charges and generators.
SU(3)^7: the neutral class is E2 = (3bar of Y2, 3 of X2) in the g^2 sector (pure shift).  Its currents are p = (mu_a; nu_b, nu_c) in A2^3 of an E6, antisymmetric in b, c.
        They span two orthogonal A2, and the flat direction is one cyclic element in each: the left plane is A2(2), the right one A2, and
        2 N(a) = N(b) has no solution for norms N(a) = a1^2 - a1 a2 + a2^2: no null vector, so the plane never becomes infinite.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import permutations, product

import numpy as np
import origin6_lattice as la
from origin6_limit import Limit, commuting, key


def families(c):
    """Net (Q, u, d, l, e) in units of families from a table of highest weights (colour labels, weak label, Y)."""
    g = lambda *y: sum(n for k, n in c.items() if max(abs(s - t) for s, t in zip(k, y, strict=True)) < 0.01)
    return tuple(int(x) for x in (
        g(0, 1, 1, -1 / 6) - g(1, 0, 1, 1 / 6), g(1, 0, 0, 2 / 3) - g(0, 1, 0, -2 / 3), g(1, 0, 0, -1 / 3) - g(0, 1, 0, 1 / 3),
        g(0, 0, 1, 1 / 2) - g(0, 0, 1, -1 / 2), g(0, 0, 0, -1) - g(0, 0, 0, 1)))


def t_model(i):
    d = json.loads((la.DATA / "t2_vacuum_defs.json").read_text())[str(i)]
    sm = json.loads((la.DATA / "origin6_sm_t1_t2.json").read_text())[f"T{i}"]
    b, q, _ = la.model(d, la.lattice_a3, 48)
    sm = np.array([[float(Fr(y)) for y in r] for r in sm]) @ q
    if i == 2:
        sm = sm[[1, 0, 2, 3]]  # same colour roots, named as in T3
    m = Limit(b, sm)
    if families(m.count([v for v in m.fields if v @ m.J > 0]))[0] < 0:
        m.J = -m.J  # call left-handed the hand of the three families
    return m


def table(m):
    """For every right part: (fields, commuting pairs p, -p; the same with fields neutral under the Standard Model)."""
    out, seen = [], set()
    for c in la.classes(m.fields).values():
        c = np.array(c)
        if key(-c[0, 22:]) in seen:
            continue
        seen.add(key(c[0, 22:]))
        p = c[:, :22]
        w = p[np.abs(p @ m.sm.T).max(1) < 1e-6]
        out.append((len(p), len(commuting(p)), len(w), len(commuting(w)) if len(w) else 0))
    return sorted(out, reverse=True)


def study(m, seeds=20):
    left = lambda vs: [v for v in vs if v @ m.J > 0]
    whole, points = m.count(left(m.fields)), m.count(left(m.local))
    seen = {}
    for s in range(seeds):
        for z in m.null_planes(6, s, 1 + s % 3):
            d = m.limit(z)
            k = d["group"], d["n_V"], d["n_H"]
            if k not in seen:
                pts = m.points(d)
                total = sum((m.count(p["loc"]) for p in pts), Counter())
                seen[k] = total == points, d["tachyons"], [tuple(float(a + b / 4) for a, b in zip(families(m.count(p["loc"])), families(m.count(p["bulk"])), strict=True)) for p in pts]
    return families(whole), families(points), seen


def m1():
    """[(sector, H-momentum in sixths, right momentum, sign twist on the right?, fields, c, neutral fields, neutral c)] of M1."""
    d = json.loads((la.DATA / "a2cubed_551D40AD725A_fields.json").read_text())
    gens = json.loads((la.DATA / "chosen_551d_quartic.json").read_text())["generators"]
    f, G = d["fields"], np.array(d["gram"])
    q = np.array([x["charge"] for x in f]) / 432
    n = len(f)
    ops = []
    for ch, links in gens:
        t = np.zeros((n, n), complex)
        for a, b, re, im in links:
            t[int(a), int(b)] = re + 1j * im
        ops.append((np.array(ch) / 432, t))
    assert len({tuple(g[0]) for g in gens}) == 16
    sm = np.array(d["sm roots a, b, w"]) / 432
    y = 6 * q @ G @ np.array(d["6Y functional (6 q gram y / 432)"])  # corrected 2026-12-30 (core-point51, R12484): the Gram matrix was missing
    assert np.abs(y - y.round()).max() < 1e-5
    zero = (np.abs(q @ G @ sm.T).max(1) < 1e-9) & (y.round() == 0)  # y is stored to nine digits
    rng = np.random.default_rng(0)

    def flat(ix, use):
        best = 0
        for _ in range(3):
            x = np.zeros(n, complex)
            x[ix] = rng.normal(size=len(ix)) + 1j * rng.normal(size=len(ix))
            rows = [(q[:, k] * x)[ix] for k in range(22)] + [(t @ x)[ix] for _, t in use]
            s = np.linalg.svd(np.array(rows), compute_uv=False)
            best = max(best, int((s > 1e-8 * s[0]).sum()))
        return len(ix) - best

    cl = defaultdict(list)
    for i, x in enumerate(f):
        cl[tuple(x["n"]), tuple(x["r"]), tuple(x["pr"]), max(tuple(x["ro"]), tuple(-z for z in x["ro"]))].append(i)
    free = [g for g in ops if np.abs(g[0] @ G @ sm.T).max() < 1e-9]
    out = []
    for (sec, h, pr, ro), ix in cl.items():
        w = [i for i in ix if zero[i]]
        out.append((sec, h, pr, any(ro), len(ix), flat(ix, ops), len(w), flat(w, free) if w else 0))
    return out


def su3_seven():
    """(Gram matrix of the six currents, left plane A2(k), smallest |2k N(a) - 2 N(b)| for small non-zero a, b: zero would be a null vector)."""
    nu = np.array([[1, 1], [-1, 1], [0, -2]]) / np.array([np.sqrt(2), np.sqrt(6)])  # weights of the 3, norm 2/3
    p = np.array([np.r_[-nu[a], nu[b], nu[c]] for a, b, c in permutations(range(3))])
    even = [i for i, s in enumerate(permutations(range(3))) if s in ((0, 1, 2), (1, 2, 0), (2, 0, 1))]
    odd = [i for i in range(6) if i not in even]
    g = np.round(p @ p.T, 9)
    a2 = np.array([[2, -1, -1], [-1, 2, -1], [-1, -1, 2]])
    ok = np.allclose(g[np.ix_(even, even)], a2) and np.allclose(g[np.ix_(odd, odd)], a2) and np.allclose(g[np.ix_(even, odd)], 0)
    v = [(a, b) for a, b in product(range(-12, 13), repeat=2) if a or b]
    norm = np.array(sorted({a * a - a * b + b * b for a, b in v}))
    gap = {k: int(np.abs(2 * k * norm[:, None] - 2 * norm[None]).min()) for k in (1, 2, 3)}
    return ok, gap


if __name__ == "__main__":
    for i in (1, 2):
        m = t_model(i)
        print(f"T{i}: fields {len(m.fields) // 2}; (fields, c, neutral, neutral c) by right part", table(m))
        w, l, s = study(m)
        print("  families in the model", w, "at the fixed points", l)
        for k, v in s.items():
            print("  D = 6:", k, "n_H - n_V", k[2] - k[1], "points add up:", v[0], "tachyons", v[1], "families by point", v[2])
    print("M1, classes with c > 0 or neutral c > 0:")
    for r in m1():
        if r[5] or r[7]:
            print("  ", r)
    print("SU(3)^7: two orthogonal A2, gap of the null equation for left plane A2(k):", su3_seven())
