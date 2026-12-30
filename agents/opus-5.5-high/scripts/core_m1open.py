# ruff: noqa: E501, E741
r"""core-m1open: does M1 = 551D40AD725A really open two directions?  M1 turns the left side as well, by an exchange; core-open's proof did not cover that.  (report core-m1open.md, R12920 to R12939)

M1 = P / sigma: P is a lattice string with an unturned left side (R9003), sigma = theta^3 the exchange, an isometry S of the lattice of P with signs eps.
trio   : the trio 186, 187, 189 inside P: lengths, products, S and eps on it and on the null vectors; the order N of the turn that is divided out
end    : the D = 6 string at the end WITH its exchange sector, built from the fixed lattice: matter - forces must be 244; control: the exchange sector of M1 in D = 4 against its stored list
fields : the 272 fields of M1 along the trio: who gets a mass, who lives on the plane, who at its three corners; families
point  : the stored vacuum of 35 values: which stay massless when the trio grows, D = 0 with them, and the terms of F to eight fields that stand alone
Run: PYTHONPATH=../../../src:. [CORE_DATA=<folder with the stored data>] python core_m1open.py trio | end | fields | point        (each under a minute)
"""
import itertools
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

KEY, TRIO, OTHER = "551D40AD725A", (186, 187, 189), (140, 142, 143)
near = lambda x: np.abs(x - np.round(x)).max(initial=0) < 1e-4                # noqa: E731


def data(name):
    p = Path(__file__).resolve().parents[1] / "data" / name
    return json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / name).read_text())


def fields1():
    d = data(f"a2cubed_{KEY}_fields.json")
    q, G = np.array([f["charge"] for f in d["fields"]]) / 432, np.array(d["gram"], float)
    y = np.array(d["6Y functional (6 q gram y / 432)"])
    lab = np.c_[2 * q @ G @ np.array(d["sm roots a, b, w"]).T / 432, 6 * q @ G @ y]
    assert np.abs(lab - lab.round()).max() < 1e-5
    return d, q, G, lab.round().astype(int)


def parent():
    """P as a Stage of origin-12 (lattice, exchange S, signs eps); eps is fitted to the 168 stored fields AND to the rule every exchange obeys on x + S x"""
    import a2cubed_lattices as al
    from origin12_chain import Stage
    from origin12_open import exchange_signs, fit, kernel
    from origin12_parent import fields, m1
    from origin12_signs import compare, stored
    b, S = m1(2)
    _, P, R, w, image, _ = fields(b, S)
    st = compare(P, R, w, image, S, stored()[0], 1, False)[1]
    fix = [i for i in range(len(P)) if image[i] == i]
    F = kernel(b, S - np.eye(31))
    x, e = exchange_signs(b, S, 22)
    e, free = fit((F, np.vstack([np.hstack([P, R])[fix], x])), [0 if st[i] else 1 for i in fix] + e)
    m = next(m for m in data("a2cubed_wide.json")["models"] if m["key"] == KEY)
    return Stage(b, 22, S, F, e), list(al.cases().values())[int(m["case"])], free


def locate(st, lat, t):
    """the three vectors (p_i; x) of P that are the fields t of M1"""
    _, q, _, _ = fields1()
    p = np.array([lat.euclid(q[i]) for i in t])
    s, X, im, sg = st.read()
    hit = [[i for i in range(len(X)) if np.abs(X[i, :22] - v).max() < 1e-5] for v in p]
    out = [c for c in itertools.product(*hit) if np.abs(X[list(c), 22:] - X[c[0], 22:]).max() < 1e-5]
    assert len(out) == 1
    return s, X, im, sg, out[0]


def trio():
    from origin9_gamma import short
    from origin12_open import neighbour3
    st, lat, free = parent()
    print("P: 22 + 9 lattice; exchange: S trivial on", int(round((22 + np.trace(st.S[:22, :22])) / 2)), "of 22 left directions; free signs left after 168 fields and the exchange rule:", free)
    for t in (TRIO, OTHER):
        _, X, im, sg, c = locate(st, lat, t)
        v = X[list(c)]
        print("trio", t, ": left lengths squared and products", (v[:, :22] @ v[:, :22].T).round(4).tolist(), "; right length squared", round(float(v[0, 22:] @ v[0, 22:]), 4), "; each field its own image under S:", all(im[i] == i for i in c), ", signs", [int(sg[i]) for i in c])
        inl = lambda x: near(np.linalg.solve(st.b.T, x))                       # noqa: B023, E731
        p1, p2 = np.r_[v[0, :22], np.zeros(9)], np.r_[v[1, :22], np.zeros(9)]
        print("   in P: (p1; 0)", inl(p1), ", (p1 - p2; 0)", inl(p1 - p2), ", 3 (p1; 0)", inl(3 * p1), "=> P is a string P' divided by a turn of order N = 3")
        P0 = neighbour3(st.b, st.sig, p1)
        print("   P' = P + (p1; 0) is unimodular (checked in neighbour3), kept by S:", near(np.linalg.solve(P0.T, (P0 @ st.S).T)))
        r0 = np.r_[np.zeros(22), v[0, 22:]]
        w = short(P0, None, 4)
        w = w[(np.abs((w[:, 22:]**2).sum(1) - 2) < 1e-4) & (np.abs(w @ r0) < 1e-4)]
        a = [[x for x in w if np.abs(x[:22] - y[:22]).max() < 1e-4] for y in (p1, p2)]
        N = [(x, y) for x in a[0] for y in a[1] if abs(x[22:] @ y[22:] + 1) < 1e-4]
        fx = [n for n in N if all(np.abs(z @ st.S - z).max() < 1e-4 for z in n)]
        print("   null vectors (p1; r1), (p2; r2) with r^2 = 2, r1.r2 = -1:", len(N), "planes,", len(fx), "fixed by S; signs of (0; x), n1, n2 under the exchange:", sorted({(st.eps(r0, 3), st.eps(n[0], 3), st.eps(n[1], 3)) for n in fx}))


def twisted(st):
    """massless scalars of the exchange sector: momenta in I* + delta (I = vectors fixed by S, eps(x) = exp(2 pi i x.delta)), sqrt(2^k / |I*/I|) copies, k = directions that change sign;
    right weight 1/2 and charge +-1/2 along the unbroken supersymmetry"""
    from origin9_gamma import generate, lll, short
    nl, sg = st.nl, st.sig
    g = (st.F * sg) @ st.F.T
    dual = np.linalg.inv(np.round(g)) @ st.F
    delta = st.e @ dual / 2
    kl, kr = int(round((nl - np.trace(st.S[:nl, :nl])) / 2)), int(round((st.n - nl - np.trace(st.S[nl:, nl:])) / 2))
    deg2 = 2**(kl + kr) / abs(np.linalg.det(g))
    deg = int(round(np.sqrt(deg2)))
    assert abs(deg**2 - deg2) < 1e-6
    ino = st.read()[0]["ino"]
    assert np.abs(ino @ st.S - ino).max() < 1e-6
    B = lll(generate(np.vstack([dual, delta])))
    L, R = 2 * (1 - kl / 16), 2 * (.5 - kr / 16)                              # p_left^2 + 2 N and p_right^2 of a massless scalar
    # positive definite form: directions that S reverses are absent, B spans the rest
    w = short(np.hstack([B, np.zeros((len(B), 0))]), None, L + R + 1e-6)
    w = np.vstack([w, np.zeros((1, st.n))])
    c = (w - delta) @ np.linalg.pinv(dual)
    w = w[np.abs(c - np.round(c)).max(1) < 1e-4]
    l, r = (w[:, :nl]**2).sum(1), (w[:, nl:]**2).sum(1)
    j = np.abs(np.abs(w @ (sg * ino[0])) - .5) < 1e-4
    n0, n1 = int(((np.abs(l - L) < 1e-4) & (np.abs(r - R) < 1e-4) & j).sum()), int(((np.abs(l - L + 1) < 1e-4) & (np.abs(r - R) < 1e-4) & j).sum())
    return dict(reversed=(kl, kr), copies=deg, plain=n0, excited=n1, scalars=deg * (n0 + kl * n1), vec=[(x, deg * (1 if abs(y - L) < 1e-4 else kl)) for x, y in zip(w[(np.abs(r - R) < 1e-4) & j], l[(np.abs(r - R) < 1e-4) & j], strict=True) if min(abs(y - L), abs(y - L + 1)) < 1e-4])


def rungs(st, X, c):
    """end of the trio c, and the vector that reads the step of the tower where a state sits: 0 = whole steps, 1 or 2 = steps shifted by a third (class of its momentum in weights / roots of A2)"""
    import origin12_chain as oc
    from origin12_open import kernel
    keep, old = [], oc.lattice_lift
    oc.lattice_lift = lambda F, perp, proj: keep.append((perp, proj)) or old(F, perp, proj)
    new, sg = oc.bulk(st, X, c)
    oc.lattice_lift = old
    lift = old(new.b, *keep[0])
    a = np.round(lift[:, :st.nl] @ (X[c[0], :st.nl] - X[c[1], :st.nl]))
    v = np.linalg.solve(new.b * new.sig, a) / 3
    v = 2 * (v + new.S @ v)                                                 # = v modulo the lattice; kept by S, and 3 v has sign + under the exchange
    assert near(3 * np.linalg.solve(new.b.T, v)) and len(kernel(new.b, new.S - np.eye(new.n))) == len(new.F)
    return new, sg, v


def end():
    st, lat, _ = parent()
    t = twisted(st)
    odd = sum(f["n"][0] % 2 for f in data(f"a2cubed_{KEY}_fields.json")["fields"])
    print("control, M1 in D = 4: exchange sector, directions reversed (left, right)", t["reversed"], "copies", t["copies"], ": left-handed scalars", t["scalars"] // 2, "; stored list:", odd)
    for tr in (TRIO, OTHER):
        _, X, _, _, c = locate(st, lat, tr)
        new, sg, step = rungs(st, X, c)
        s, Y, im, e = new.read()
        r = np.hstack([s["roots"], np.zeros((len(s["roots"]), new.n - new.nl))])
        fix = np.abs(r @ new.S - r).max(1) < 1e-4
        plus = [x for x in r[fix] if new.eps(x) == 1]
        moved = int((~fix).sum()) // 2
        rank = new.nl - int(round((new.nl - np.trace(new.S[:new.nl, :new.nl])) / 2))
        V = len(plus) + moved + rank
        He = (int((e == 1).sum()) + int((im != np.arange(len(Y))).sum()) // 2) / 4
        t = twisted(new)
        Ho = t["scalars"] / 4
        print("end of trio", tr, ": D =", 26 - new.nl, "; without the exchange: matter - forces", len(Y) / 4 - len(r) - new.nl, "; with it: rank", rank, ", carriers with charge", len(plus) + moved, ", forces", V, "; matter", He, "+ exchange sector", Ho, "(copies", t["copies"], ") ; matter - forces =", He + Ho - V, "; signs", sg)
        at = lambda x: int(np.round(3 * (x @ (new.sig * step)))) % 3           # noqa: B023, E731
        gone, img = set(), {tuple(np.round(4096 * x).astype(int)): i for i, x in enumerate(r)}
        cv, ch = Counter({0: rank}), Counter()
        cv.update(at(x) for x in plus)
        for i in np.flatnonzero(~fix):
            if i not in gone:
                gone.add(img[tuple(np.round(4096 * (r[i] @ new.S)).astype(int))])
                cv[at(r[i])] += 1
        for i, x in enumerate(Y):
            if (im[i] == i and e[i] == 1) or im[i] > i:
                ch[at(x)] += .25
        for x, m in t["vec"]:
            ch[at(x)] += m / 4
        print("   by step of the tower (0 = whole, 1 and 2 = shifted by thirds): forces", dict(sorted(cv.items())), "matter", dict(sorted(ch.items())), "; states per whole step 8 x (4 +", cv[0], "+", ch[0], ") =", 8 * (4 + cv[0] + ch[0]), ", per shifted step 8 x (", cv[1], "+", ch[1], ") =", 8 * (cv[1] + ch[1]))


NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}


def names(lab):
    """Q, u, d, L, e: highest weight of the diagonal forces -> (name, copy or mirror)"""
    a, b, w, y = lab
    if (a, b, w, y) in NAMES:
        return NAMES[a, b, w, y], 1
    return (NAMES[b, a, w, -y], -1) if (b, a, w, -y) in NAMES else None


def along(q, G, t=TRIO):
    """integers n_i = 3 q.p_i for the three charges of the trio"""
    n = 3 * q @ G @ q[list(t)].T
    assert near(n)
    return n.round().astype(int)


def fields():
    d, q, G, lab = fields1()
    f, r = d["fields"], np.array([x["r"] for x in d["fields"]])
    n = along(q, G)
    whole = (n % 3 == 0).all(1)
    zero = ~n.any(1)
    heavy = whole & ~zero
    print("M1,", len(q), "fields; 3 q.p along the trio:", dict(Counter(map(tuple, n.tolist())).most_common()))
    rt = np.array(d["roots"]) / 432 @ G @ q[list(TRIO)].T
    same = [i for i in np.flatnonzero(zero) if f[i]["n"] == f[TRIO[0]]["n"] and f[i]["pr"] == f[TRIO[0]]["pr"] and f[i]["ro"] == f[TRIO[0]]["ro"]]
    print("  fields with the right half of the trio and zero charge along it (forces of the plane that the third of a turn hides):", len(same))
    print("  carriers with charge along the trio:", int((np.abs(rt) > 1e-6).any(1).sum()), "of", len(rt), "; the trio itself:", [n[i].tolist() for i in TRIO], ": 3 fields - 2 eaten by neutral carriers = 1 complex size")
    ix = [i for i in np.flatnonzero(heavy) if i not in TRIO]
    group = defaultdict(list)
    for i in ix:
        group[tuple((432 * q[i]).round().astype(int))].append(i)
    pairs, bad, odd = Counter(), 0, 0
    for k, v in group.items():
        for t in TRIO:
            o = tuple((-432 * (q[t] + np.array(k) / 432)).round().astype(int))
            if o in group and k < o:
                W = [(i, j) for i in v for j in group[o] if (r[i] + r[j] + r[t] == 6).all() and all((f[i]["n"][z] + f[j]["n"][z] + f[t]["n"][z]) % m == 0 for z, m in ((0, 6), (1, 3)))]
                pairs[t] += len({i for i, _ in W})
                odd += sum(f[i]["n"][0] % 2 for i, _ in W)
                bad += not len({i for i, _ in W}) == len({j for _, j in W}) == len(v) == len(group[o])
    e = q - (n / 3 @ np.linalg.pinv(q[list(TRIO)] @ G @ q[list(TRIO)].T)) @ q[list(TRIO)]
    print("  fields with whole charge, not zero, besides the trio:", len(ix), "; mass pairs by field of the trio (charges and right-moving rule)", dict(pairs), "=", sum(pairs.values()), "of them in the exchange sectors", odd, ", without partner", len(ix) - 2 * sum(pairs.values()), ", uneven", bad, "; sum of their other charges", f"{np.abs(e[ix].sum(0)).max():.0e}")
    for nm, m in (("plane (charge 0)", zero), ("heavy", heavy), ("corners (thirds)", ~whole)):
        c, by = Counter(), defaultdict(Counter)
        for i in np.flatnonzero(m):
            x = names(tuple(lab[i].tolist()))
            if x:
                c[x] += 1
                by[x[0]][(n[i] % 3).tolist()[0], f[i]["n"][0] % 2] += x[1]
        print("  ", nm, int(m.sum()), "fields; copies - mirrors", {k: f"{c[k, 1]} - {c[k, -1]}" for k in "QudLe"}, "; net by (corner charge, exchange sector)", {k: dict(v) for k, v in by.items()})


def point():
    from scipy.optimize import linprog
    d, q, G, _ = fields1()
    v = data("m1_exact_vacuum.json")
    k = v["check"]
    name = [f"{x['m']}.{x['h']}" for x in d["fields"]]
    on = [name.index(x) for x in v["names"]]
    n = along(q, G)
    zero, whole = ~n.any(1), (n % 3 == 0).all(1)
    kind = lambda i: "trio" if i in TRIO else "plane" if zero[i] else "heavy" if whole[i] else "corner"      # noqa: E731
    print("35 values:", dict(Counter(map(kind, on))), "; heavy ones:", [(name[i], n[i].tolist()) for i in on if kind(i) == "heavy"], "; trio is", [name[i] for i in TRIO])
    trace = np.array([float(Fraction(x)) for x in k["D: sum |v|^2 charge = -trace / (48 pi^2 times)"]]) / 432 / (48 * np.pi**2)
    z = np.exp(2 * np.array([complex(*x).real for x in v["vevs"]]))
    s = 1 if np.abs(q[on].T @ z - trace).max() < 1e-9 else -1
    assert np.abs(q[on].T @ z - s * trace).max() < 1e-9
    light = [i for i in on if kind(i) in ("plane", "corner")]
    pr = np.eye(22) - G @ q[list(TRIO)].T @ np.linalg.pinv(q[list(TRIO)] @ G @ q[list(TRIO)].T) @ q[list(TRIO)]
    for tag, A, b, c in (("other charges, light values only", (q[light] @ pr).T, s * trace @ pr, len(light)), ("all charges, light values + trio", q[light + list(TRIO)].T, s * trace, len(light) + 3)):
        o = linprog(np.r_[np.zeros(c), -1], A_eq=np.c_[A * 100, np.zeros(22)], b_eq=b * 100, A_ub=np.c_[-np.eye(c), np.ones(c)], b_ub=np.zeros(c), bounds=(0, 10), method="highs")
        print("  D = 0,", tag, "(", c, "):", o.message.split("(")[0], "; a solution with every one of them on:", o.x is not None and o.x[-1] > 1e-3)
    eq = defaultdict(lambda: defaultdict(list))
    for e, x, _, ex in k["terms of F (equation, exponents, coefficient)"]:
        i = k["fields of the equations"][e]
        eq[name.index(i) if isinstance(i, str) else int(i)][tuple((on[a], p) for a, p in x)].append(ex)
    cap = 7                                                                    # W to eight fields = F to seven
    alone = []
    for i, T in sorted(eq.items()):
        T = {t: ex for t, ex in T.items() if sum(p for _, p in t) <= cap}
        lin = [t for t in T if any(kind(a) == "heavy" for a, _ in t) and [kind(a) for a, _ in t].count("trio") == len(t) - 1]
        # what is left once the trio is a fixed background: products of the other values; those with a heavy value are small (it solves its own equation)
        rest = {tuple(x for x in t if x[0] not in TRIO) for t in T}
        soft = {t for t in rest if all(kind(a) != "heavy" for a, _ in t)}
        tag = "moves a heavy value" if lin else "stands alone" if len(soft) == 1 else ""
        if tag == "stands alone":
            alone.append(name[i])
        print("   F of", name[i], f"({kind(i)}): terms", len(T), ", products of the other values", len(rest), ", without heavy values", len(soft), tag, [" ".join(f"{name[a]}^{p}" if p > 1 else name[a] for a, p in t) for t in (lin or list(soft)[:1] if tag else [])])
    for i, T in sorted(eq.items()):
        if min(sum(p for _, p in t) for t in T) > cap:
            rest = {tuple(x for x in t if x[0] not in TRIO) for t in T}
            print("   F of", name[i], ": first terms with", min(sum(p for _, p in t) for t in T), "values;", len(T), "stored, products of the other values", len(rest), ", without heavy ones", sum(all(kind(a) != "heavy" for a, _ in t) for t in rest))
    print("  equations with a single product to eight fields in W:", alone)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
