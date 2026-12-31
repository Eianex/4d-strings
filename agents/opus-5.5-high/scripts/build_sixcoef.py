# ruff: noqa: E501, E731, E741, N803, N806
r"""build-sixcoef: products of six fields of M65 computed from the string (report build-sixcoef.md)

All vertices are plane waves (turns traded for shifts, build_m65coef).  N fields: two fermions at oo and 1, one boson at 0 in picture -1, N - 3 bosons in picture 0 integrated over the plane.
Coefficient in W: g^(N-2) alpha'^((N-3)/2) I / (2 pi)^(N-3), as in higher_couplings_mc.py, whose sampler is used.
control : four fields of M30 against the closed formulas of m30_quartic
pick    : the products of six fields in F of a stored vacuum, by size, and the ones with a convergent arrangement
six     : one product, several arrangements;  gauge : products joined by one force
Needs the programs of branch build-planefam in PYTHONPATH (python -P).
"""
import collections
import itertools
import json
import pathlib
import sys
import time

import higher_couplings_mc as H
import numpy as np
from m30_values import integer_basis

C = collections.Counter


class Waves:
    """fields (P, q, h) with the right-moving picture change given as [(plane, root, coefficient)]"""

    def __init__(s, P, q, h, roots, pics):
        s.NP, n = P.shape[1], len(P)
        z = np.zeros
        row = lambda P=None, q=None, sp=(0, 0), h=(0, 0, 0), g=0.: np.r_[z(s.NP) if P is None else P, z(6) if q is None else q, sp, h, g]
        s.h = h
        s.fp = np.array([row(P[i], q[i], (.5, .5), h[i] - .5, -.5) for i in range(n)])
        s.fm = np.array([row(P[i], q[i], (-.5, -.5), h[i] - .5, -.5) for i in range(n)])
        s.b1 = np.array([row(P[i], q[i], h=h[i], g=-1) for i in range(n)])
        s.u = np.array([row(q=r, h=-np.eye(3)[a], g=1) for a, r, _ in pics])
        s.pl, s.cu = np.array([p[0] for p in pics]), np.array([p[2] for p in pics])
        s.d = np.r_[np.ones(s.NP), -np.ones(11), 1.]
        rt = np.hstack([roots, z((len(roots), 12))])
        co, b = integer_basis(np.vstack([s.fp, s.fm, s.b1, s.u, rt]))
        G = (b * s.d) @ b.T
        s.off = float(np.abs(G - G.round()).max())
        assert s.off < 1e-5, "vertices not mutually local"
        G = G.round().astype(np.int64)
        o = np.diag(G)
        s.B = np.tril(G + np.outer(o, o), -1) % 2 + np.diag((o * (o + 1) // 2) % 2)
        s.cfp, s.cfm, s.cb, s.cuu, s.cr = np.split(co, np.cumsum([n, n, n, len(pics)]))

    def eps(s, a, b):
        return 1 - 2 * int(a @ s.B @ b % 2)

    def moves(s, i):
        """picture 0 of field i: [(plane, coordinates, vector, weight)]"""
        out = []
        for k, u in enumerate(s.u):
            e = -float((u * s.d) @ s.b1[i])                                   # power of the distance when the picture change meets the field
            if abs(e) < 1e-6:
                out.append((s.pl[k], s.cuu[k] + s.cb[i], u + s.b1[i], s.cu[k] * s.eps(s.cuu[k], s.cb[i])))
            assert e > -1e-6
        return out

    def pieces(s, ids):
        """{exponents: weight}; positions oo, 1, z..., 0"""
        a, b, *mid, c = ids
        need = np.round(s.h[list(ids)].sum(0) - 1).astype(int)
        acc = C()
        L = [s.moves(i) for i in mid]
        ends = s.fp[a] + s.fm[b] + s.b1[c]
        name = s.eps(s.cfp[a] - s.cb[a], s.cb[a]) * s.eps(s.cfm[b] - s.cb[b], s.cb[b])   # the fermion is the supercharge acting on the boson, so both carry one name
        for t in itertools.product(*L):
            if (np.bincount([x[0] for x in t], minlength=3) != need).any():
                continue
            tot = ends + sum(x[2] for x in t)
            if np.abs(tot[:-1]).max() > 1e-6:
                continue
            V = [s.fp[a], s.fm[b], *(x[2] for x in t), s.b1[c]]
            K = [s.cfp[a], s.cfm[b], *(x[1] for x in t), s.cb[c]]
            w = name * np.prod([x[3] for x in t])
            for i, j in itertools.combinations(range(len(V)), 2):
                w = w * s.eps(K[i], K[j])
            key = tuple(((i - 1, j - 1, "-"), round(float(V[i][:s.NP] @ V[j][:s.NP]), 9), round(-float((V[i][s.NP:] * s.d[s.NP:]) @ V[j][s.NP:]), 9)) for i, j in itertools.combinations(range(1, len(V)), 2))
            acc[key] += w
        return {k: w for k, w in acc.items() if abs(w) > 1e-12}


def integral(acc, n, m=400000, seed=1, blocks=20):
    """(I, error) / (2 pi)^n; n integrated points"""
    s, vals = H.Sampler(n, (0, 1), False, np.random.default_rng(seed)), []
    for _ in range(blocks):
        z, dens = s.draw(m // blocks)
        p = [np.ones(len(dens), complex), *z, np.zeros(len(dens), complex)]
        tot, base = np.zeros(len(dens), complex), {}
        for k, w in acc.items():
            x = np.full(len(dens), w, complex)
            for (i, j, _), a, b in k:
                if (i, j, a, b) not in base:
                    base[i, j, a, b] = H.power(p[i] - p[j], a, b)
                x *= base[i, j, a, b]
            tot += x
        vals.append((np.where(np.isfinite(tot), tot, 0) / dens).mean())
    v = np.array(vals) / (2 * np.pi)**n
    return complex(v.mean()), float(np.hypot(v.real.std(), v.imag.std()) / np.sqrt(blocks - 1))


def orders(W, ids):
    """arrangements (oo, 1, middle, 0) by their convergence margin, largest first"""
    out = []
    for a, b, c in itertools.permutations(ids, 3):
        mid = [i for i in ids if i not in (a, b, c)]
        o = (a, b, *mid, c)
        acc = W.pieces(o)
        out.append((round(H.margin(acc, len(mid), False), 3) if acc else None, len(acc), o))
    return sorted(out, key=lambda x: -(9 if x[0] is None else x[0]))


def m30():
    import m30_quartic as Q
    from m30_values import Values
    s = Values()
    q = Q.Quartic(s)
    return s, q, Waves(s.P, s.q, s.H, s.gauge, [(a, q.R[r], c) for (a, r), c in ((k, q.C[k]) for k in q.C)])


def closed(s, q, t):
    """m30_quartic.lam with the correction of build_steps: exactly zero when the picture change vanishes"""
    a, need = int(np.argmax(s.H[list(t)].sum(0))), -s.q[list(t)].sum(0)
    if max([abs(c) for (x, r), c in q.C.items() if x == a and np.abs(q.R[r] - need).max() < 1e-6], default=0) < 1e-9:
        return 0., True
    return q.lam(*t)


def control(most="10"):
    s, q, W = m30()
    print("M30: vertices local, farthest from an integer", f"{W.off:.0e}")
    key = collections.defaultdict(list)
    for i, x in enumerate(np.round(s.P * 1000).astype(int).tolist()):
        key[tuple(x)].append(i)
    rng, seen, got = np.random.default_rng(3), set(), C()
    while len(seen) < int(most):
        i, j = (int(x) for x in rng.integers(0, len(s.P), 2))
        for k in range(len(s.P)):
            for m in key.get(tuple(np.round(-(s.P[i] + s.P[j] + s.P[k]) * 1000).astype(int).tolist()), ()):
                t = tuple(sorted((i, j, k, m)))
                if len(set(t)) < 4 or t in seen or np.abs(np.sort(s.H[list(t)].sum(0)) - (1, 1, 2)).max() > 1e-6 or len(seen) >= int(most):
                    continue
                v, p = closed(s, q, t)
                n = round(abs(v) / 2 / np.pi, 3)
                L = [x for x in orders(W, t) if x[0] and x[0] > .1]
                if p or n < 1e-6 or got[n] > 1 or not L:
                    continue
                got[n] += 1
                seen.add(t)
                r = [integral(W.pieces(x[2]), 1, 200000) for x in (L[0], L[len(L) // 2])]
                print("   fields", t, "closed", f"{abs(v) / 2 / np.pi:.4f} ({abs(v) / np.pi:.3f} pi)", "| this program, two arrangements", [f"{abs(a):.4f} +- {e:.4f}" for a, e in r], "margins", L[0][0], L[len(L) // 2][0], flush=True)


def m65():
    """M65: in plane i the picture change is the sum of three roots, -sqrt 3 times the corners of the triangle, each with 1/sqrt 3"""

    sys.path.append(str(pathlib.Path(__file__).resolve().parent))
    import build_m65coef as K
    v, E = K.M.ready("18")
    p = K.momenta(v)
    e = np.array([[2**.5 * np.cos(x), 2**.5 * np.sin(x)] for x in 2 * np.pi * np.arange(3) / 3]) / 3**.5
    pics = [(i, np.eye(3)[i][:, None] @ -e[f][None] * 3**.5, 3**-.5) for i in range(3) for f in range(3)]
    return v, E, K, Waves(p[:, :22], p[:, 22:28], p[:, 28:31], v.f.roots, [(i, r.reshape(-1), c) for i, r, c in pics])


def pick(point="18 0 11", show="8"):
    """products of six fields that are on, by the size they give to F with coefficient one, for the fields where the three-field part is largest"""
    v, E, K, W = m65()
    print("M65: vertices local, farthest from an integer", f"{W.off:.0e}")
    q = json.loads(K.M.STORE.read_text())[point]
    z = dict(zip(E, np.array(q["re"]) + 1j * np.array(q["im"]), strict=True))
    s = K.M.M.Six(v, E, int(point.split()[1]))
    p = np.r_[np.array(list(z.values())), 1]
    names = sorted(set(E))
    f3 = np.zeros(s.nF, complex)
    np.add.at(f3, s.Ti[:s.n3], s.Tc[:s.n3] * p[s.Ty[:s.n3]].prod(1))
    M6 = K.M.Q.U.monomials(v, v.even, 6, 2e8)[6]
    print("products of six even fields", len(M6), "| used by build-m65two", len(s.six), "| fields on", len(names))
    # the F equation of each six-field product: largest contribution over its fields, relative to the largest cubic part of that equation
    cub = C()
    for a, b, c, g in ((*t, 1) for t in K.cubics(v, v.even)):
        for x, y, w in ((a, b, c), (b, a, c), (c, a, b)):
            cub[x] = max(cub[x], abs(z.get(y, 0) * z.get(w, 0)) * g)
    R = []
    for m in M6.tolist():
        if len(set(m)) == 6:
            for x in m:
                if cub[x] > .05:
                    R.append((float(np.prod([abs(z.get(y, 0)) for y in m if y != x])), x, tuple(m)))
    R.sort(reverse=True)
    seen = set()
    for a, x, m in R:
        if m in seen:
            continue
        seen.add(m)
        L = orders(W, m)
        good = [o for o in L if o[0] is not None and o[0] > 0]
        zero = all(o[1] == 0 for o in L)
        print("  ", [v.lab(i) for i in m], "drawn coefficient", round(s.six.get(tuple(sorted(m)), 0), 2), "| in F of", x, "with coefficient one", round(a, 3), "largest cubic there", round(cub[x], 3), "| convergent arrangements", len(good), "best margin", L[0][0], "ZERO in all" if zero else "", "pieces", sorted({o[1] for o in L}), flush=True)
        if len(seen) >= int(show):
            break


def six(ids="90,125,154,205,208,250", samples="1000000", many="4"):
    """one product with several arrangements: roles (oo, 1 | integrated | 0)"""
    v, _, _, W = m65()
    ids = tuple(map(int, ids.split(",")))
    L = [o for o in orders(W, ids) if o[0] is not None and o[0] > 0]
    take, kinds = [], set()
    kind = lambda i: v.lab(i).split(":")[1][:2]
    for o in L:                                                              # one per distribution of kinds over the roles
        k = kind(o[2][0]), kind(o[2][1]), kind(o[2][-1])
        if k not in kinds:
            kinds.add(k)
            take.append(o)
    print("product", [v.lab(i) for i in ids], "turn momentum", W.h[list(ids)].sum(0).round(6).tolist(), "| convergent", len(L), "kinds of arrangement", len(kinds))
    for m, n, o in take[:int(many)]:
        a, e = integral(W.pieces(o), 3, int(samples))
        print("   oo, 1:", kind(o[0]), kind(o[1]), "| 0:", kind(o[-1]), "| margin", m, "pieces", n, "| nu", f"{a.real:+.4f} {a.imag:+.4f}i +- {e:.4f}", flush=True)


def canon(acc, n):
    """the same integral for renamed integration points: (key, sign)"""
    best = None
    for p in itertools.permutations(range(1, n + 1)):
        q = [0, *p, n + 1]
        d = []
        for k, w in acc.items():
            x, s = {}, 1
            for (i, j, _), a, b in k:
                u, v = q[i], q[j]
                if u > v:
                    u, v = v, u
                    s *= (-1) ** round(a - b)
                x[u, v] = a, b
            d.append((tuple(sorted(x.items())), round(w.real * s, 9), round(w.imag * s, 9)))
        d.sort()
        s = 1 if d[0][1] > 0 else -1
        d = tuple((k, a * s, b * s) for k, a, b in d)
        if best is None or d < best[0]:
            best = d, s
    return best


def ways(ids):
    """arrangements (oo, 1, ..., 0), also with a field twice"""
    for a, b, c in itertools.permutations(range(len(ids)), 3):
        yield (ids[a], ids[b], *(x for i, x in enumerate(ids) if i not in (a, b, c)), ids[c])


def kinds(v, K, m):
    lab = lambda i: v.lab(i).split(":")[1][:2] if K.kind(v, i) == "U" else K.kind(v, i)
    return "".join(sorted(map(lab, m)))


def survey(out="survey.json", least="0.3"):
    """every product of six even fields: the integrals it needs, two arrangements that differ, or the proof that it vanishes"""
    v, _, K, W = m65()
    M6 = [tuple(m) for m in K.M.Q.U.monomials(v, v.even, 6, 2e8)[6].tolist()]
    cl, rows = {}, []
    for m in M6:
        good, empty, bad = [], 0, 0
        seen = set()
        for o in ways(m):
            if o in seen:
                continue
            seen.add(o)
            acc = W.pieces(o)
            if not acc:
                empty += 1
                continue
            if H.margin(acc, 3, False) < float(least):
                bad += 1
                continue
            k, s = canon(acc, 3)
            good.append((len(k), cl.setdefault(k, len(cl)), s, o))
            if len({g[1] for g in good}) > 2 or len(good) > 12:
                break
        two = {}
        for n, k, s, o in sorted(good):
            two.setdefault(k, (n, s, o))
        rows.append(dict(m=m, kind=kinds(v, K, m), empty=empty, bad=bad, good=[(k, *x) for k, x in two.items()][:2]))
    st = lambda r: "integral" if r["good"] and not r["empty"] else "both" if r["good"] else "zero" if r["empty"] else "no convergent arrangement"
    print("products", len(rows), dict(C(map(st, rows))), "| different integrals", len(cl), "used", len({g[0] for r in rows for g in r["good"]}))
    for (k, s, n), c in sorted(C((r["kind"], st(r), max(C(r["m"]).values())) for r in rows).items()):
        print("    ", k, s, "| most times one field", n, "| products", c, "| arrangements left out, not empty", max(r["bad"] for r in rows if r["kind"] == k))
    json.dump(dict(rows=rows, integrals=[[i, k] for k, i in cl.items()]), open(out, "w"))


def numbers(path="survey.json", out="numbers.json", samples="1200000"):
    """the integrals of the survey"""
    d = json.load(open(path))
    use = {g[0] for r in d["rows"] for g in r["good"]}
    res = json.load(open(out)) if pathlib.Path(out).exists() else {}
    for i, k in d["integrals"]:
        if i in use and str(i) not in res:
            acc = {tuple(((a - 0, b_, "-"), *e) for (a, b_), e in ks): complex(x, y) for ks, x, y in k}
            z, e = integral(acc, 3, int(samples), seed=11 + i)
            res[str(i)] = [z.real, z.imag, e]
            json.dump(res, open(out, "w"))
    print("integrals", len(res), "| largest imaginary part over its error", round(max(abs(z[1]) / z[2] for z in res.values()), 1), "| relative errors, median and largest", np.round([np.median([z[2] / abs(z[0]) for z in res.values()]), max(z[2] / abs(z[0]) for z in res.values())], 3).tolist())


def zeros(path="survey.json"):
    """why the products vanish: are there single terms that cancel, or none at all?"""
    v, _, K, W = m65()
    c = C()
    for r in json.load(open(path))["rows"]:
        if not r["good"]:
            m = r["m"]
            need = np.round(W.h[m].sum(0) - 1).astype(int)
            n = 0
            for o in itertools.islice(ways(m), 0, 120, 17):
                for t in itertools.product(*[W.moves(i) for i in o[2:-1]]):
                    n += (np.bincount([x[0] for x in t], minlength=3) == need).all() and np.abs((W.fp[o[0]] + W.fm[o[1]] + W.b1[o[-1]] + sum(x[2] for x in t))[:-1]).max() < 1e-6
            c[r["kind"], "terms that cancel" if n else "no term at all"] += 1
    print("zeros:", dict(c))


LAM = 2.2352612                                                             # Gamma(1/3)^3 / (2 sqrt 3 Gamma(2/3)^3), the size of the four-field ones in higher-couplings


def write(path="survey.json", num="numbers.json"):
    """the table: size 0, 1 or 2 times Lambda^3 / 6 for every product, two arrangements compared, signs in the names of build_sixthree.Group, gauge identities"""
    v, _, K, W = m65()
    d, N = json.load(open(path)), {int(k): x for k, x in json.load(open(num)).items()}
    one = LAM**3 / 6
    unit = {k: round(x[0] / one) for k, x in N.items()}
    for n in sorted({abs(x) for x in unit.values()}):
        x = np.array([(abs(N[k][0]), N[k][2]) for k in N if abs(unit[k]) == n])
        w = 1 / x[:, 1]**2
        print("integrals of size", n, ":", len(x), "| weighted mean of |nu|", round(float((w * x[:, 0]).sum() / w.sum()), 4), "+-", round(float(w.sum()**-.5), 4), "against", round(n * one, 4), "| farthest in its own errors", round(float(max(abs(x[:, 0] - n * one) / x[:, 1])), 1))
    coef, pairs = {}, C()
    for r in d["rows"]:
        g = [unit[k] * s for k, _, s, _ in r["good"]]
        if len(g) == 2:
            pairs["equal" if g[0] == g[1] else "opposite" if g[0] == -g[1] else "different", r["kind"]] += 1
        coef[tuple(r["m"])] = g[0] if g else 0
    print("two arrangements of the same product:", dict(pairs))
    print("products by kind and size", dict(sorted(C((r["kind"], abs(coef[tuple(r["m"])])) for r in d["rows"]).items())))
    g = v.g
    at = {tuple(np.round(r, 3) + 0.): i for i, r in enumerate(v.f.roots)}
    act = {}
    for i in range(len(v.f.roots)):
        act[i] = {}
        for a in range(v.n):
            if u := g.up(a, v.f.roots[i]):
                act[i][a] = u[0], W.eps(W.cr[i], W.cb[a]), u[1]
    sg, loops = {}, C()
    edges = collections.defaultdict(list)
    for r in g.S:
        for a, (b_, x, y) in act[at[tuple(np.round(r, 3) + 0.)]].items():
            edges[a].append((b_, x * y))
            edges[b_].append((a, x * y))
    for a in range(v.n):
        if a not in sg:
            sg[a], todo = 1, [a]
            while todo:
                x = todo.pop()
                for y, z in edges[x]:
                    if y not in sg:
                        sg[y] = sg[x] * z
                        todo.append(y)
                    else:
                        loops[sg[y] == sg[x] * z] += 1
    cub = {t: round(W.pieces(t)[(((0, 1, "-"), *W_key(W, t)),)].real) for t in K.cubics(v)}
    print("loops of names closed / open", loops[True], loops[False])
    ev = set(v.even)
    for nm, w3 in (("three", {t: x for t, x in cub.items()}), ("six", {t: x for t, x in coef.items() if x})):
        n = bad = 0
        for mv in act.values():
            if nm == "six" and any((a in ev) != (b_ in ev) for a, (b_, _, _) in mv.items()):
                continue
            back = {b_: (a, x) for a, (b_, x, _) in mv.items()}
            tot = C()
            for t, z in w3.items():
                for b_ in set(t):
                    if b_ in back:
                        a, x = back[b_]
                        y = list(t)
                        y.remove(b_)
                        s = tuple(sorted((*y, a)))
                        tot[s] += z * x * s.count(a)
            n += len(tot)
            bad += sum(x != 0 for x in tot.values())
        print("gauge identities,", nm, "fields:", n, "failures", bad)
        if nm == "six" and w3 is not False:
            for tag, new in (("one sign changed", lambda z: -z), ("one size 1 put to 2", lambda z: 2 * z), ("one product removed", lambda z: 0)):
                key = next(x for x, z in w3.items() if abs(z) == 1)
                n = sum(x != 0 for x in variation({**w3, key: new(w3[key])}, act, ev).values())
                print("   control,", tag, ": failures", n)
    T3 = [[*map(int, t), int(z * sg[t[0]] * sg[t[1]] * sg[t[2]])] for t, z in sorted(cub.items())]
    T6 = [[*map(int, t), int(z * np.prod([sg[a] for a in t]))] for t, z in sorted(coef.items()) if z]
    store = K.HERE.parent / "data" / "build_sixcoef.json"
    json.dump(dict(what="W = g * sum(s3 * a b c) + g * k6 * sum(s6 * a b c d e f), values in units of U = 5.27e17 GeV * g (the unit of build_m65two); set 18, even neutral fields only for six fields; signs in the names of build_sixthree.Group(v, v.f.roots); products of six even fields not listed are zero",
                   k6="0.0811 * g**3 * 1.8614, g = sqrt(8 pi / x), x = 1/alpha of our forces at the string", nu_unit=one, three=T3, six=T6), open(store, "w"))
    print("written", store.name, "three", len(T3), "six", len(T6))


def variation(w, act, ev):
    out = C()
    for i, mv in act.items():
        if any((a in ev) != (b_ in ev) for a, (b_, _, _) in mv.items()):
            continue
        back = {b_: (a, x) for a, (b_, x, _) in mv.items()}
        for t, z in w.items():
            for b_ in set(t) & set(back):
                a, x = back[b_]
                y = list(t)
                y.remove(b_)
                s = tuple(sorted((*y, a)))
                out[(i, *s)] += z * x * s.count(a)
    return out


def W_key(W, t):
    (k,) = W.pieces(t)
    return k[0][1:]


def compare():
    """the drawn numbers of build-m65two against the computed ones, product by product and in F of its stored vacua"""
    v, E, K, _ = m65()
    D = json.loads((K.HERE.parent / "data" / "build_sixcoef.json").read_text())
    old = json.loads(K.STORE.read_text())
    A3, B3 = ({tuple(x[:3]): x[3] for x in y} for y in (D["three"], old["terms"]))
    print("three-field signs of this table against build_m65coef.json: equal", sum(A3[t] == B3[t] for t in A3), "of", len(A3), "| the same up to names", K.renaming(A3, B3, v.n))
    ex = {tuple(x[:6]): x[6] for x in D["six"]}
    P = json.loads(K.M.STORE.read_text())
    M6 = [tuple(m) for m in K.M.Q.U.monomials(v, v.even, 6, 2e8)[6].tolist()]
    pos = {a: i for i, a in enumerate(E)}
    for x in (14.5, 20.):
        g = np.sqrt(8 * np.pi / x)
        print("1/alpha", x, "g", round(g, 3), "| computed coefficient of a product of size 1, 2, 3, 6 in the unit of build-m65two", np.round(5.27**3 / 12.175**3 * g**3 * D["nu_unit"] * np.array([1, 2, 3, 6]), 3).tolist())
    k6 = 5.27**3 / 12.175**3 * (8 * np.pi / 14.5)**1.5 * D["nu_unit"]
    for seed in range(3):
        s = K.M.M.Six(v, E, seed)
        dr = {m: s.six.get(m, 0.) for m in M6}
        a = np.array([abs(dr[m]) for m in M6])
        z = np.array([m not in ex for m in M6])
        r = []
        for k, q in P.items():
            if k.startswith(f"18 {seed} ") and len(k.split()) == 3:
                p = np.array(q["re"]) + 1j * np.array(q["im"])
                f = np.zeros((3, len(E)), complex)
                for m in M6:
                    if all(y in pos for y in m):
                        for y in set(m):
                            w = list(m)
                            w.remove(y)
                            u = m.count(y) * np.prod(p[[pos[t] for t in w]])
                            f[0, pos[y]] += dr[m] * u
                            f[1, pos[y]] += dr[m] * u * (m not in ex)
                            f[2, pos[y]] += k6 * ex.get(m, 0) * u
                r.append([np.linalg.norm(y) for y in f])
        r = np.array(r)
        print("draw", seed, "| drawn sizes: median, rms", round(float(np.median(a)), 2), round(float(np.sqrt((a**2).mean())), 2), "| drawn but exactly zero", int((z & (a > 1e-9)).sum()), "of", len(M6), "| computed rms at 14.5", round(float(k6 * np.sqrt(sum(x**2 for x in ex.values()) / len(M6))), 2),
              "| stored vacua", len(r), ": share of the six-field F from products that vanish, median", round(float(np.median(r[:, 1] / r[:, 0])), 2), "| computed over drawn six-field F, least median most", np.round(np.quantile(r[:, 2] / r[:, 0], [0, .5, 1]), 2).tolist(), flush=True)


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print("   seconds", round(time.time() - t0))
