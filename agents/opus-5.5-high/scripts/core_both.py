# ruff: noqa: E501
"""The third step on both sides of one string (task core-both, R10800-R10819).

  vacua     vacuum and first excitation of g, g^2, g^3 on each side, exact fractions
  sector    the massless states of sector 1 of the unshifted A2^11 string: oscillator or momentum
  shifted   the same for the shifted (order 18) strings, and where their equal copies sit
  parts     the strings divided by g^3 only and by g^2 only (engine of R1120)
  tower     states of sector 1 at the first levels alpha' M^2 / 4 = 0, 1/6, 1/3
  e8        E8 + Y against the cycles 2, 3, 6 of E8, and the sector-1 count of the E8 x E8 x E6 string
  blocks    chirality of the E8 x E8 x E6 string with all 22 charges, sector by sector
  hidden    matter and one-loop coefficient of SU(3)_2 in the unshifted and the order-18 strings
  e6        exchange of three A2 in E6 against the shift w4 / 3
Stored inputs: /tmp/a2-11-build/*.pkl (made by a2_11_build.py model 2 Z6I-swap and a2_11_shifts.py run).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_both.py WHAT
"""

import itertools
import math
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2_11_build as ab
import a2_11_spectrum as sx
import numpy as np

from strings4d import front_a3 as fa

HALF = Fr(1, 2)
TURN = (Fr(0), Fr(1, 6), Fr(1, 6), Fr(1, 3))


def fold(t):
    t %= 1
    return min(t, 1 - t)


def vacua():
    for k in (6, 3, 2, 1):
        cyc = Counter()
        for c in (1, 2, 3, 6):
            n = math.gcd(c, k)
            cyc[c // n] += 2 * n
        left = -sum(Fr(n, 24 * c) for c, n in cyc.items())
        ang = [fold(k * t) for t in TURN]
        right = sum(-Fr(1, 8) + t / 2 for t in ang)
        ferm = [HALF - t for t in ang if t < HALF]
        bos = [t if t else Fr(1) for t in ang]
        print(f"g^{k}: cycles {dict(sorted(cyc.items()))} left vacuum {left}, first mode {Fr(1, max(cyc))}, fixed strands {cyc[1]}, "
              f"collective motions {sum(cyc.values())} | right angles {[str(a) for a in ang]} vacuum {right}, first fermion "
              f"{min(ferm)} boson {min(bos)}, still directions {2 * ang.count(0)}")


def orbit_table(res, sectors, period=6):
    """{sector: Counter((helicity, pL^2/2, neutral?))} of the massless states."""
    for a in sectors:
        c = Counter()
        for (ch, r, pl2), n in res["spec"][a].items():
            c[str(r[0]), str(pl2), "neutral" if not any(ch) else "charged"] += n
        print("sector", a, "(helicity, pL^2/2, charge): number", dict(sorted(c.items())))


def sector():
    res = pickle.loads((ab.TMP / "model_2_Z6I-swap.pkl").read_bytes())
    lab = sx.labels(res)
    print("det of the charge lattice", res["lats"][1][1], "= det'(1 - g) left x right =", (2 * 3 * 6) ** 2 * 3, "-> fixed points 1")
    orbit_table(res, range(6))
    by = defaultdict(dict)
    for (ch, r, pl2), n in res["spec"][5].items():
        if r[0] == HALF:
            w = tuple(int(sum(x * c for x, c in zip(row, ch, strict=True))) for row in lab)
            by[pl2][w] = n
    for pl2, ws in by.items():
        print("  sector 5, left-handed, pL^2/2 =", pl2, "left oscillator pays", Fr(1, 6) - pl2, ":", sum(ws.values()), "states, largest multiplicity of a charge", max(ws.values()))
    print("  neutral charge multiplicity:", {str(p): ws.get((0,) * 6, 0) for p, ws in by.items()})
    print("  norms of w: SU(3)_2 triplet", Fr(2, 3) / 2 / 2, "| (3, 3b) at 3 and 6", Fr(2, 3) / 3 / 2 + Fr(2, 3) / 6 / 2, "| octet root at 6", Fr(2, 6) / 2)


def shifted():
    from a2_11_read import Reader

    for name in ("shift_Z6I-swap_18_311_0", "shift_Z6II-swap_18_311_0"):
        res = pickle.loads((ab.TMP / f"{name}.pkl").read_bytes())
        print("==", name)
        orbit_table(res, [1])
        rd = Reader(res)
        print(rd.name())
        copies = defaultdict(dict)
        for a, st in sorted(rd.left.items()):
            by = defaultdict(Counter)
            for (ch, r), k in st.items():
                by[r][ch] += k
            for c in by.values():
                try:
                    dec = rd.decompose(c)
                except AssertionError:
                    print("   sector", a, "not a full representation by itself:", sum(c.values()))
                    continue
                for (w, _), k in dec.items():
                    copies[w][a] = copies[w].get(a, 0) + k
        for w, d in sorted(copies.items(), reverse=True):
            print("  labels (cycles, order of the reader)", w, "{sector: copies}", d)
        print("  levels", [str(x) for _, x in rd.factors])


def sub(orb, k):
    """The orbifold by g^k alone (N = 6 / k)."""
    n = 6 // k
    pl = [k * p % 1 for p in orb.phiL if (k * p) % 1]
    pr = [k * p % 1 for p in orb.phiR if (k * p) % 1]
    return fa.Orbifold(n, orb.gram_l, orb.gram_r, orb.A**k, [Fr(0)] * 28, pl, pr, [k * x for x in orb.v])


def parts():
    from strings4d import front_a29 as f29

    orb = ab.orbifold(ab.all_codes()[2], "Z6I-swap")
    for k, what in ((3, "order-2 part, g^3"), (2, "order-3 part, g^2")):
        m = sub(orb, k)
        ob = f29.lift_obstruction(m)[0]
        ch = f29.lift_characters(m)
        print("==", what, "obstruction", any(ob), "characters", {d: any(x) for d, x in ch.items()},
              "lattices", {d: (x.r, x.det, x.signature) for d, x in m.lats.items()}, flush=True)
        if any(any(x) for x in ch.values()):
            m.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in ch.items() if any(vals)}
        print("closure", m.closure_defect(), flush=True)
        spec = {a: m.sector(a) for a in range(m.N)}
        grav = Counter()
        for (c, r, _), n in spec[0].items():
            if r[0] == 1:
                grav["vectors", "neutral" if not any(c) else "charged"] += n
        print("vectors by sector", {a: sum(x.values()) for a, x in fa.gauge_bosons(spec).items()}, dict(grav))
        lat = m.lats[1]
        gi = np.linalg.inv(np.array(lat.G, float))
        nr = Counter()
        for (c, r, pl2), n in spec[0].items():
            if r[0] == 1 and any(c):
                x = np.array([float(y) for y in c])
                nr[round(float(x @ gi @ x), 6), str(pl2)] += n
        print("charged vectors by norm on the still lattice (level = 2 / norm)", dict(nr))
        print("supersymmetries", fa.supersymmetries(m, spec))
        ferm = Counter()
        for st in spec.values():
            for (c, r, _), n in st.items():
                if r[0] == HALF:
                    ferm[c] += n
        net = sum(max(0, n - ferm.get(tuple(-x for x in c), 0)) for c, n in ferm.items())
        print("Weyl fermions", sum(ferm.values()), "net chiral", net, "below zero", {a: sum(x.values()) for a, x in sx.below(m).items()}, flush=True)


def tower():
    orb = ab.orbifold(ab.all_codes()[2], "Z6I-swap")
    for lev in (Fr(0), Fr(1, 6), Fr(1, 3)):
        acc = defaultdict(complex)
        for b in range(6):
            for (_, _, r), c in orb.expand(1, b, level=Fr(1, 12) + lev).items():
                acc[r[0]] += c / 6 * (-1 if r[0].denominator == 2 else 1)
        print("sector 1, level", lev, {str(k): round(v.real, 6) for k, v in sorted(acc.items())}, flush=True)


# ------------------------------------------------------------------ E8 x E8 x E6
def e8_vectors(shift, cut):
    """Counter of (p + shift)^2 / 2 <= cut over p in E8 (orthonormal frame)."""
    out = Counter()
    vecs = defaultdict(list)
    for off in (Fr(0), HALF):
        axes = []
        for s in shift:
            axes.append([(n + off, (n + off + s) ** 2 / 2) for n in range(-4, 5) if (n + off + s) ** 2 / 2 <= cut])
        part = {(0, Fr(0)): [()]}
        for ax in axes:
            new = defaultdict(list)
            for (par, e), vs in part.items():
                for x, d in ax:
                    if e + d <= cut:
                        new[(par + x) % 2, e + d] += [v + (x,) for v in vs]
            part = new
        for (par, e), vs in part.items():
            if par == 0:
                out[e] += len(vs)
                vecs[e] += [tuple(a + b for a, b in zip(v, shift, strict=True)) for v in vs]
    return out, vecs


def series(cycles, cut):
    """Coefficients of prod over (length d, power n) of 1 / prod(1 - q^(m/d))^n in steps of 1/6."""
    top = int(cut * 6)
    c = [1] + [0] * top
    for d, n in cycles:
        step = 6 // d
        for _ in range(abs(n)):
            for m in range(step, top + 1, step):
                if n > 0:
                    for i in range(m, top + 1):
                        c[i] += c[i - m]
                else:
                    for i in range(top, m - 1, -1):
                        c[i] -= c[i - m]
    return c


def e8():
    # hypercharge of SU(5) in E8: SO(16) frame, first five coordinates; Y^2 = 5/6
    y = tuple([Fr(-1, 3)] * 3 + [HALF] * 2 + [Fr(0)] * 3)
    cut = Fr(5, 12) + 2
    cnt, vecs = e8_vectors(y, cut)
    print("Y^2 =", sum(x * x for x in y))
    # divide by eta^8: multiply by the 8 free bosons, against 6 x (cycles 2, 3, 6 without three collective motions)
    lhs = [cnt.get(Fr(5, 12) + Fr(k, 6), 0) for k in range(13)]
    free = series([(1, 8)], 2)
    left = [sum(lhs[i] * free[k - i] for i in range(k + 1)) for k in range(13)]
    right = [6 * x for x in series([(2, 1), (3, 1), (6, 1), (1, -3)], 2)]
    print("E8 + Y with 8 bosons:", left)
    print("6 x cycles 2, 3, 6  :", right, "equal:", left == right)
    # sector 1 of E8 x E8 x E6: left energy zero means 1/6 above the vacuum of the two shifted blocks
    n0, n1 = left[0], left[1]
    print("fixed points", n0 * n0, "| massless states of sector 1: oscillator 1/6 on either 6-cycle:", 2 * n0 * n1 // 1, "= (3,2;6) + (6;3,2) =", 2 * 36)
    for e in (Fr(5, 12), Fr(7, 12)):
        ys = Counter(str(sum(a * b for a, b in zip(v, y, strict=True))) for v in vecs[e])
        cc = Counter()
        for v in vecs[e]:
            cc[tuple(sorted(str(x) for x in v[:3])), tuple(sorted(str(x) for x in v[3:5]))] += 1
        print("  p^2/2 =", e, "number", len(vecs[e]), "charge Y.p:", dict(ys))
        for v in vecs[e]:
            print("     ", " ".join(str(x) for x in v))


def blocks():
    import core_bridge as cb

    v = cb.L8.W[int(np.argmax((cb.L8.W * cb.L8.W).sum(1)))] / 6
    st = cb.String("susy6", np.array([v, v, np.zeros(8)]))
    n = Counter()
    sec = Counter()
    for a in range(6):
        for p, _, r, b, _ in st.sector(a):
            h = (r + cb.FLOW)[1:]
            if not b and r[0] > 0 and not (a == 0 and h.sum() > 2.9):
                q = tuple(np.round(6 * p).astype(int).tolist())
                n[q] += 1
                sec[a, round(float(p @ p), 4)] += 1
    net = sum(max(0, k - n.get(tuple(-x for x in q), 0)) for q, k in n.items())
    print("chiral fields", sum(n.values()), "by (sector, p^2):", dict(sec), "| net chiral over the 22 charges:", net)
    e6part = Counter()
    for q, k in n.items():
        e6part[any(q[16:])] += k
    print("fields charged under the still lattice E6 (False: none):", dict(e6part))


def hidden():
    from a2_11_read import Reader

    res = pickle.loads((ab.TMP / "model_2_Z6I-swap.pkl").read_bytes())
    lab = sx.labels(res)
    tot = Counter()
    for st in res["spec"].values():
        for (c, r, _), n in st.items():
            if r[0] == HALF:
                w = tuple(int(sum(x * y for x, y in zip(row, c, strict=True))) for row in lab)
                tot[w] += n
    show_b("unshifted", tot, (0, 2, 4))
    for name in ("shift_Z6I-swap_18_311_0", "shift_Z6II-swap_18_311_0"):
        rd = Reader(pickle.loads((ab.TMP / f"{name}.pkl").read_bytes()))
        tot = Counter()
        for st in rd.left.values():
            for (c, _), n in st.items():
                tot[rd.weight(c)[0]] += n
        show_b(name, tot, (0, 2, 4))


def show_b(name, tot, at):
    """b = 3 T(adj) - sum T, with the gauginos inside tot: T = sum of (first Dynkin label)^2 / 4."""
    for i, lev in zip(at, (2, 3, 6), strict=True):
        t = sum(Fr(w[i] ** 2, 2) * n for w, n in tot.items()) / 2
        alone = sum(n for w, n in tot.items() if (w[i] or w[i + 1]) and any(w[j] for j in range(6) if j not in (i, i + 1)))
        print(f"{name}: SU(3)_{lev}: sum of indices without gauginos {t - 3}, b = {9 - (t - 3)}, fermions charged also under another SU(3): {alone}")


def e6():
    """Order-3 elements of E6 (adjoint): dimension of the unbroken algebra by Kac labels."""
    import a2cubed_lattices as al

    cart = np.array(al.cartan("6"))
    inv = np.linalg.inv(cart)
    roots = {tuple(r) for r in np.eye(6, dtype=int)}
    todo = list(roots)
    while todo:
        r = np.array(todo.pop())
        for i in range(6):
            s = r.copy()
            s[i] -= int(r @ cart[:, i])
            if tuple(s) not in roots:
                roots.add(tuple(s))
                todo.append(tuple(s))
    assert len(roots) == 72
    dims = Counter()
    for c in itertools.product(range(3), repeat=6):
        if any(c):
            dims[6 + sum(int(np.dot(r, c)) % 3 == 0 for r in roots)] += 1
    print("dimension of the algebra kept by exp(2 pi i c.w / 3): number of classes c", dict(sorted(dims.items())))
    w4 = [int(np.dot(r, (np.arange(6) == 3).astype(int))) % 3 == 0 for r in roots]
    print("shift w4 / 3 keeps", 6 + sum(w4), "directions; mark of node 4:", max(r[3] for r in roots), "norm", inv[3, 3])
    for name, ph in (("exchange, phase 1", 1), ("exchange with phase w on (3,3,3)", -HALF)):
        # trace on 3 x (8): cyclic permutation has trace 8 on 8 x 3 -> 8 invariant; on (3,3,3): 3 x phase
        print(name, "keeps", 8 + 2 * (27 + 2 * 3 * ph) / 3)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
